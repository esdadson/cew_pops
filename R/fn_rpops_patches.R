# Workarounds for rpops (PoPS R package) 3.0.0 issues found while testing.
#
# 1. calibrate() ignores its ABC proposals. Its internal param_func() sets the
#    proposed parameters on the config and then calls draw_parameters(), which
#    overwrites them with a draw from config$parameter_means and
#    config$parameter_cov_matrix (the prior means file and, before the first
#    generation ends, a zero covariance). So every first-generation run uses
#    the prior means, and later generations sample around the kept means
#    instead of running the proposals.
#    Fix: during calibration only, draw_parameters() returns the config
#    unchanged when config$keep_proposed_parameters is TRUE. pops_simulate()
#    runs on parallel workers that load an unpatched PoPS, and its configs do
#    not carry the flag, so validation still draws from the posterior.
#
# 2. calibrate()'s param_func() stores the proposed long-distance kappa as
#    config$anthropogenic_kapp (typo), so config$anthropogenic_kappa never gets
#    the proposal. The patched draw_parameters() copies it across.
#
# Report upstream (ncsu-landscape-dynamics/rpops) and remove once fixed.

patch_rpops_calibration <- function() {
  ns <- asNamespace("PoPS")
  if (isTRUE(attr(get("draw_parameters", envir = ns), "cew_patched"))) return(invisible(TRUE))
  orig <- get("draw_parameters", envir = ns)
  patched <- function(config) {
    if (!isTRUE(config$keep_proposed_parameters)) return(orig(config))
    if (!is.null(config$anthropogenic_kapp)) config$anthropogenic_kappa <- config$anthropogenic_kapp
    config
  }
  attr(patched, "cew_patched") <- TRUE
  utils::assignInNamespace("draw_parameters", patched, ns = "PoPS")
  invisible(TRUE)
}

# 3. calibrate()'s ABC draws generation-1 proposals from ranges hard-coded in
#    rpops (for grids coarser than 1 km: long-distance scale 3-80 km, percent
#    natural dispersal 0.87-1), and later generations reject percent natural
#    dispersal <= 0.85. Corn earworm migrates hundreds of km, so these ranges
#    never let calibration try the dispersal that reaches northern traps.
#    patch_rpops_calibration_ranges() rewrites those expressions in calibrate()
#    so they read config$cew_ranges:
#      reproductive_rate            = c(lo, hi)  drawn log-uniform (rpops: 0.055-8)
#      anthropogenic_distance_scale = c(lo, hi)  m, drawn log-uniform
#      natural_distance_scale       = c(lo, hi)  m, drawn log-uniform
#      percent_natural_dispersal    = c(lo, hi)  drawn uniform; lo is also the
#                                                later-generation lower bound
#    A range left NULL (or a config without cew_ranges) keeps rpops' default.
#    Only the ABC branch is changed, not MCMC. Call PoPS:::calibrate() or
#    calibrate() after patching (both are updated).

.cew_replace_calls <- function(e, map, hits) {
  for (k in seq_along(map)) if (identical(e, map[[k]]$from)) {
    hits[[names(map)[k]]] <- hits[[names(map)[k]]] + 1L
    return(map[[k]]$to)
  }
  if (is.call(e)) {
    for (i in seq_along(e)) {
      if (identical(e[[i]], quote(expr = ))) next      # empty argument, e.g. x[, 1]
      if (is.call(e[[i]])) e[[i]] <- .cew_replace_calls(e[[i]], map, hits)
    }
  }
  e
}

patch_rpops_calibration_ranges <- function() {
  ns <- asNamespace("PoPS")
  cal <- get("calibrate", envir = ns)
  if (isTRUE(attr(cal, "cew_ranges_patched"))) return(invisible(TRUE))
  logu <- function(name, orig) bquote(
    if (is.null(config$cew_ranges[[.(name)]])) .(orig) else
      round(exp(runif(1, log(config$cew_ranges[[.(name)]][1]),
                      log(config$cew_ranges[[.(name)]][2])))))
  logu2 <- function(name, orig) bquote(            # log-uniform, 2 decimals
    if (is.null(config$cew_ranges[[.(name)]])) .(orig) else
      round(exp(runif(1, log(config$cew_ranges[[.(name)]][1]),
                      log(config$cew_ranges[[.(name)]][2]))), 2))
  unif <- function(name, orig) bquote(
    if (is.null(config$cew_ranges[[.(name)]])) .(orig) else
      round(runif(1, config$cew_ranges[[.(name)]][1], config$cew_ranges[[.(name)]][2]), 3))
  o <- list(
    repro       = quote(round(runif(1, 0.055, 8), digits = 2)),
    anth_coarse = quote(round(runif(1, 30, 800), digits = 0) * 100),
    anth_fine   = quote(round(runif(1, 30, 80), digits = 0) * 100),
    nat_coarse  = quote(round(runif(1, 0.5, 500), digits = 1) * 10),
    nat_fine    = quote(round(runif(1, 0.5, 500), digits = 1)),
    pnat        = quote(round(runif(1, 0.87, 1), digits = 3)),
    pnat_bound  = quote(proposed_parameters[3] <= 0.85))
  map <- list(
    repro       = list(from = o$repro,       to = logu2("reproductive_rate", o$repro)),
    anth_coarse = list(from = o$anth_coarse, to = logu("anthropogenic_distance_scale", o$anth_coarse)),
    anth_fine   = list(from = o$anth_fine,   to = logu("anthropogenic_distance_scale", o$anth_fine)),
    nat_coarse  = list(from = o$nat_coarse,  to = logu("natural_distance_scale", o$nat_coarse)),
    nat_fine    = list(from = o$nat_fine,    to = logu("natural_distance_scale", o$nat_fine)),
    pnat        = list(from = o$pnat,        to = unif("percent_natural_dispersal", o$pnat)),
    pnat_bound  = list(from = o$pnat_bound,  to = quote(proposed_parameters[3] <=
      (if (is.null(config$cew_ranges$percent_natural_dispersal)) 0.85 else
         config$cew_ranges$percent_natural_dispersal[1]))))
  # every pattern must be replaced (in the ABC branch), or rpops changed and the
  # patch is unsafe
  hits <- new.env(); for (nm in names(map)) hits[[nm]] <- 0L
  new_body <- .cew_replace_calls(body(cal), map, hits)
  n <- unlist(mget(names(map), envir = hits))
  if (any(n < 1)) stop("patch_rpops_calibration_ranges: not found in PoPS::calibrate(): ",
                       paste(names(n)[n < 1], collapse = ", "), " (rpops version changed?)")
  body(cal) <- new_body
  attr(cal, "cew_ranges_patched") <- TRUE
  utils::assignInNamespace("calibrate", cal, ns = "PoPS")
  if ("package:PoPS" %in% search() &&
      !isTRUE(attr(get("calibrate", pos = "package:PoPS"), "cew_ranges_patched"))) {
    pe <- as.environment("package:PoPS")
    unlockBinding("calibrate", pe); assign("calibrate", cal, envir = pe); lockBinding("calibrate", pe)
  }
  invisible(TRUE)
}

# 4. rpops' configuration() stores host_pools[[i]]$total_hosts as an integer
#    matrix. Rcpp passes integer matrices to pops-core without copying, so
#    pops-core edits the config's starting total hosts in place. Without
#    mortality nothing changes total hosts, but with mortality every run
#    removes dead hosts from the starting data that the next ABC proposal (or
#    the next validation run on the same worker) reuses. The next run then
#    has fewer hosts than infected units and pops-core stops with "Mortality[i]
#    is higher than current number of total hosts". Other host-pool matrices
#    are doubles, which Rcpp copies. Converting the integer ones to double
#    makes every run start from the original state. Apply to every config
#    from configuration() before saveRDS().
copy_safe_host_pools <- function(config) {
  to_dbl <- function(x) {
    if (is.list(x)) return(lapply(x, to_dbl))
    if (is.matrix(x) && is.integer(x)) storage.mode(x) <- "double"
    x
  }
  config$host_pools <- lapply(config$host_pools, function(hp) lapply(hp, to_dbl))
  config
}

# 5. quantity_allocation_disagreement() computes RMSE only over cells where the
#    reference + simulated value is > 0 and the reference is not NA. In a week
#    with no scored trap cells (here weeks 14-17 and 41, all NA) or with no
#    infested units at any trap cell, that set is empty and Metrics::rmse()
#    returns NaN. calibrate() sums the weekly statistics, so one NaN week makes
#    the RMSE NaN and its threshold test `rmse <= rmse_threshold` stops with
#    "missing value where TRUE/FALSE needed" whenever the success metric uses
#    RMSE ("rmse", "mcc and RMSE", ...). Fix: a week with no cells to compare
#    contributes 0. calibrate() divides by the number of outputs (28 here), so
#    every proposal's RMSE is scaled the same way. Only the calibrating process
#    is patched; pops_simulate()/validate() workers load an unpatched PoPS,
#    where a NaN only appears in the validation tables.
patch_rpops_rmse <- function() {
  ns <- asNamespace("PoPS")
  orig <- get("quantity_allocation_disagreement", envir = ns)
  if (isTRUE(attr(orig, "cew_patched"))) return(invisible(TRUE))
  patched <- function(...) {
    out <- orig(...)
    if (!is.finite(out$rmse)) out$rmse <- 0
    out
  }
  attr(patched, "cew_patched") <- TRUE
  utils::assignInNamespace("quantity_allocation_disagreement", patched, ns = "PoPS")
  invisible(TRUE)
}

# 6. Priors given as files are never read.
#    With a config file, rpops 3.0.0 calibrate() keeps prior_means_file and
#    prior_cov_matrix_file as path strings and never loads them. After the ABC
#    finishes it combines prior and posterior in bayesian_mnn_checks() using
#    config$prior_means / config$prior_cov_matrix, which partially match the
#    *_file entries, so it gets the path strings. nrow() of a string is NULL and
#    the check stops with "missing value where TRUE/FALSE needed" - after the
#    whole ABC has run. Year 1 (prior weight 0) is unaffected; every chained
#    year (prior = previous posterior) fails. Fix: read the files here.
#    Paths are relative to config$input_path (as rpops resolves its other
#    inputs), which is read from calibrate()'s frame; the working directory is
#    the repo, not the run folder. Year 1 (prior weight 0) passes through
#    untouched, as rpops never uses the prior there.
patch_rpops_prior_files <- function() {
  ns <- asNamespace("PoPS")
  orig <- get("bayesian_mnn_checks", envir = ns)
  if (isTRUE(attr(orig, "cew_patched"))) return(invisible(TRUE))
  patched <- function(prior_means, prior_cov_matrix, calibrated_means,
                      calibrated_cov_matrix, prior_weight, weight) {
    if (prior_weight > 0 && (is.character(prior_means) || is.character(prior_cov_matrix))) {
      cfg <- get0("config", envir = parent.frame(), inherits = FALSE)
      root <- if (is.list(cfg) && !is.null(cfg$input_path)) cfg$input_path else "."
      path <- function(x) if (file.exists(x)) x else file.path(root, x)
      if (is.character(prior_means))
        prior_means <- as.numeric(utils::read.csv(path(prior_means))[[1]])
      if (is.character(prior_cov_matrix)) {
        m <- as.matrix(utils::read.csv(path(prior_cov_matrix))); dimnames(m) <- NULL
        prior_cov_matrix <- m
      }
    }
    orig(prior_means, prior_cov_matrix, calibrated_means, calibrated_cov_matrix,
         prior_weight, weight)
  }
  attr(patched, "cew_patched") <- TRUE
  utils::assignInNamespace("bayesian_mnn_checks", patched, ns = "PoPS")
  invisible(TRUE)
}
