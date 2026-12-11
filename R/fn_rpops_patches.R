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
