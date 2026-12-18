# Spring-start seeding scenarios on the 5 km eastern test grid (east_5km inputs).
#
# Each simulated year starts in PoPS week 14 (1-7 April) and runs to week 41, with
# latency 2 weeks and mortality_time_lag = 3: an infested unit disperses for at least
# 3 weeks, then dies at mortality_rate (default 0.5) per week, so its first offspring
# become infectious 3 weeks after it does. PoPS has no spread in development time,
# so with mortality_rate 1 the infectious period must be at least latency + 1 weeks
# or generations stop overlapping and every other pair of weeks has no infested
# units at all (seen with latency 3, lag 1: infested only in weeks 17-18, 21-22, ...).
# Dead units leave the host pool for the rest of the year, so a high rate empties
# source cells by late summer (single-run tests, Dec 2026: rate 1 cut Mississippi
# presence to ~50 % against 90 % observed; rate 0 left every host cell occupied by
# week 41).
#
# Temperature coefficient: the stored one is daily DD / (t_high - t_low) = DD / 20.7,
# so even a hot week scores ~0.4-0.7 and May in the Corn Belt ~0.1. PoPS multiplies
# both the dispersers leaving a cell and establishment where they land by it, which
# held arrival in the north back 4-6 weeks. temp_ref_dd rescales it to
# DD / temp_ref_dd per day, capped at 1 (default 10; 20.7 keeps the stored values).
# Calibration success metric: "mcc and RMSE" by default (RMSE of infested units at
# trap cells, so the catch level counts, not only presence; R/fn_rpops_patches.R #5).
#
# Calibration scores only transitional + northern trap cells (Lawton et al. 2022
# zone_30y 0-1) in weeks
# 18-40; forecasts are scored in weeks 18-40 at every trap cell and reported by
# zone and by state (Mississippi, North Carolina, Virginia).
#
# Scenarios differ only in the starting infestation (week 14):
#   fltx        every host cell in peninsular Florida (< 30 N) and south Texas
#               (< 29.5 N) starts with fltx_fraction of its host infested. Fixed
#               density: Florida has no traps before 2012 to set it from.
#   spring      southern-zone trap cells with catches in weeks 9-13 of the same year
#   fallspring  southern-zone trap cells with catches in weeks 36-52 of the
#               previous year or weeks 9-13 of this year (the larger value)
# Trap starts use the same rule as the January start: the largest weekly number
# of infested units in the window, capped at this year's host. With
# CEW_SPRING_COMBINE=sum the weeks are added up instead (still capped at host).
#
# Calibration is rolling: calibrate t, forecast t + 1; the prior for t is the
# posterior of the latest earlier year of the same scenario (Jones et al. 2021).
#
# Needs the inputs written by scripts/test_small_area.R (preset east5km, and
# east5km_2011 with "inputs" for years after 2009). Writes to
#   <east_5km>/pops_inputs/seeding/      trimmed weekly inputs, start rasters
#   <east_5km>/pops_outputs/seeding/[<label>/]<scenario>/
#
# Usage: Rscript scripts/test_seeding.R <fltx|spring|fallspring> [first_cal_year] [last_cal_year]
#        default 2008 2008 (calibrate 2008, forecast 2009)
# Environment overrides (e.g. on the HPC): CEW_TEST_DIR, CEW_RUN_LABEL (output
# sub-folder), CEW_GENERATION_SIZE, CEW_GENERATIONS, CEW_VALIDATION_RUNS,
# CEW_CORES, CEW_FLTX_FRACTION, CEW_LATENCY, CEW_MORTALITY_LAG, CEW_MORTALITY_RATE,
# CEW_TEMP_REF_DD, CEW_SUCCESS_METRIC, CEW_START_WEEK (default 14), CEW_SCORE_WEEKS
# (default 18:40), CEW_SPRING_WEEKS (default 9:13) and CEW_SPRING_COMBINE (max|sum).
# The spring window must end before the start week, or the start would use catches
# made after the simulation begins. Mid-May start, seed from all catches since 1 Jan:
#   CEW_START_WEEK=20 CEW_SPRING_WEEKS=1:19 CEW_SPRING_COMBINE=sum CEW_SCORE_WEEKS=20:40
# On Hazel it runs only inside a Slurm job (scripts/hpc/README.md).

suppressPackageStartupMessages({ library(terra); library(data.table); library(sf) })
source("config/paths.R"); source("config/pops_settings.R")
source("R/fn_grid.R"); source("R/fn_pops_inputs.R"); source("R/fn_pops_config.R")
source("R/fn_pops_outputs.R"); source("R/fn_temperature_coefficient.R")
terraOptions(progress = 0)

env_num <- function(name, default) { v <- Sys.getenv(name, ""); if (nzchar(v)) as.numeric(v) else default }
# weeks as "20:40", "20-40" or "1,2,3"
env_weeks <- function(name, default) {
  v <- Sys.getenv(name, ""); if (!nzchar(v)) return(default)
  if (grepl("[:-]", v)) { r <- as.integer(strsplit(v, "[:-]")[[1]]); return(r[1]:r[2]) }
  as.integer(strsplit(v, ",")[[1]])
}
seed <- list(
  start_week = env_num("CEW_START_WEEK", 14), end_week = 41,
  score_weeks = env_weeks("CEW_SCORE_WEEKS", 18:40), cal_zones = 0:1,
  latency_period = env_num("CEW_LATENCY", 2), mortality_rate = env_num("CEW_MORTALITY_RATE", 0.5),
  mortality_time_lag = env_num("CEW_MORTALITY_LAG", 3),
  temp_ref_dd = env_num("CEW_TEMP_REF_DD", 10),
  success_metric = Sys.getenv("CEW_SUCCESS_METRIC", "mcc and RMSE"),
  spring_weeks = env_weeks("CEW_SPRING_WEEKS", 9:13), fall_weeks = 36:52,
  # how a trap start combines its weeks per cell: "max" (largest week) or "sum"
  # (added up); either way capped at this year's host
  spring_combine = Sys.getenv("CEW_SPRING_COMBINE", "max"),
  fltx_fraction = env_num("CEW_FLTX_FRACTION", 0.10), fl_max_lat = 30, tx_max_lat = 29.5,
  generation_size = env_num("CEW_GENERATION_SIZE", 20),
  number_of_generations = env_num("CEW_GENERATIONS", 3),
  validation_iterations = env_num("CEW_VALIDATION_RUNS", 20),
  number_of_cores = env_num("CEW_CORES", 2))

args <- commandArgs(trailingOnly = TRUE)
inputs_only <- "inputs" %in% args; args <- setdiff(args, "inputs")
scenario <- if (length(args)) args[1] else "spring"
stopifnot(scenario %in% c("fltx", "spring", "fallspring"))
first_cal <- if (length(args) > 1) as.integer(args[2]) else 2008L
last_cal  <- if (length(args) > 2) as.integer(args[3]) else first_cal
cal_years <- first_cal:last_cal
# Hazel AUP: no analysis on login nodes. On Linux, refuse to run outside a Slurm job.
if (Sys.info()[["sysname"]] == "Linux" && !nzchar(Sys.getenv("SLURM_JOB_ID")))
  stop("Run this through sbatch (bash scripts/hpc/submit_seeding.sh), never on a Hazel login node.")
run_label <- Sys.getenv("CEW_RUN_LABEL", "")

s <- pops_settings
s$natural_dir <- "N"; s$anthropogenic_dir <- "N"
s$params_to_estimate[5:6] <- TRUE                       # calibrate both kappas
s[c("latency_period", "mortality_rate", "mortality_time_lag", "generation_size",
    "number_of_generations", "validation_iterations", "number_of_cores")] <-
  seed[c("latency_period", "mortality_rate", "mortality_time_lag", "generation_size",
         "number_of_generations", "validation_iterations", "number_of_cores")]
s$start_week <- seed$start_week
s$success_metric <- seed$success_metric
# pops-core counts the end date as one more step when the run starts mid-year
# (from 1 Jan its year-end rule keeps 52): end = start + 7 * 27 gives 28 outputs,
# weeks 14-41, so every weekly input has 28 layers. Checked with rpops 3.0.0.
s$n_weeks <- seed$end_week - seed$start_week
wk_run <- seed$start_week:seed$end_week                  # calendar weeks simulated
score_j <- which(wk_run %in% seed$score_weeks)           # their positions in the run
stopifnot(all(seed$score_weeks %in% wk_run), seed$spring_combine %in% c("max", "sum"))
# a trap start may only use catches made before the simulation begins
if (max(seed$spring_weeks) >= seed$start_week)
  stop("spring weeks (", paste(range(seed$spring_weeks), collapse = "-"),
       ") must end before the start week (", seed$start_week, ")")
# file-name tags for non-default score weeks and spring windows, so cached inputs
# built for other settings are never reused
score_tag <- if (identical(as.integer(seed$score_weeks), 18:40)) "" else
  sprintf("_s%02d-%02d", min(seed$score_weeks), max(seed$score_weeks))
spring_tag <- if (identical(as.integer(seed$spring_weeks), 9:13) && seed$spring_combine == "max") "" else
  sprintf("_sp%02d-%02d%s", min(seed$spring_weeks), max(seed$spring_weeks), seed$spring_combine)

root <- normalizePath(Sys.getenv("CEW_TEST_DIR", file.path(paths$out, "pops_test", "east_5km")),
                      winslash = "/", mustWork = FALSE)
d_in <- file.path(root, "pops_inputs")
d <- list(inf = file.path(d_in, "infected"), host = file.path(d_in, "host"),
          coef = file.path(d_in, "coefficient"), occ = file.path(d_in, "occurrence"),
          seed = file.path(d_in, "seeding"),
          out = do.call(file.path, as.list(c(root, "pops_outputs", "seeding",
                                             if (nzchar(run_label)) run_label, scenario))))
invisible(lapply(d[c("seed", "out")], dir.create, recursive = TRUE, showWarnings = FALSE))
tmpl <- rast(file.path(d_in, "template.tif"))
f_tmpl <- file.path(d_in, "template.tif")
f_tp <- file.path(d$host, "total_populations.tif")
host_file <- function(yr) file.path(d$host, sprintf("all_hosts_%d.tif", yr))
need <- unlist(lapply(c(cal_years, max(cal_years) + 1), function(yr) c(
  host_file(yr), file.path(d$coef, sprintf("temp_coef_%d.tif", yr)),
  file.path(d$inf, sprintf("infected_%d.tif", c(yr - 1, yr))),
  file.path(d$occ, sprintf("cew_%d.tif", yr)))))
if (any(!file.exists(need)))
  stop("missing inputs (run scripts/test_small_area.R east5km / east5km_2011 inputs):\n  ",
       paste(unique(need[!file.exists(need)]), collapse = "\n  "))

t0 <- Sys.time()
elapsed <- function() sprintf("[%5.1f min]", as.numeric(difftime(Sys.time(), t0, units = "mins")))
message("seeding scenario ", scenario, ": calibrate ", paste(range(cal_years), collapse = "-"),
        ", weeks ", seed$start_week, "-", seed$end_week, ", score weeks ",
        min(seed$score_weeks), "-", max(seed$score_weeks), ", latency ", s$latency_period,
        ", mortality rate ", s$mortality_rate, " after ", s$mortality_time_lag,
        " weeks, temperature reference ", seed$temp_ref_dd, " DD/day, metric '",
        s$success_metric, "', ABC ", s$generation_size, " x ",
        s$number_of_generations, if (nzchar(run_label)) paste0(", label ", run_label))
if (scenario != "fltx")
  message("trap start: southern catches in weeks ", paste(range(seed$spring_weeks), collapse = "-"),
          if (scenario == "fallspring") " (and last year's weeks 36-52)",
          ", combined by ", seed$spring_combine, ", capped at host")
yaml::write_yaml(seed, file.path(d$out, "seeding_settings.yaml"))

# ---- states and zones of trap cells -----------------------------------------------
us <- st_transform(spData::us_states, crs(tmpl)); us$id <- seq_len(nrow(us))
state_r <- rasterize(vect(us), tmpl, field = "id", touches = TRUE)
state_of <- function(cl) us$NAME[state_r[cl][[1]]]
zone_cells <- function(yr) {
  z2 <- zone_source_cells(paths$traps, tmpl, 2, years = yr)
  z1 <- setdiff(zone_source_cells(paths$traps, tmpl, 1, years = yr), z2)
  z0 <- setdiff(zone_source_cells(paths$traps, tmpl, 0, years = yr), c(z1, z2))
  list(southern = z2, transitional = z1, northern = z0)
}

# ---- weekly inputs trimmed to the run weeks ----------------------------------------
coef_file <- function(yr) {
  scale <- (CEW_T_HIGH - CEW_T_LOW) / seed$temp_ref_dd       # 1 keeps the stored coefficient
  f <- file.path(d$seed, sprintf("temp_coef_%d_w%02d_%02d%s.tif", yr, seed$start_week, seed$end_week,
                                 if (abs(scale - 1) < 1e-9) "" else sprintf("_ref%g", seed$temp_ref_dd)))
  if (!file.exists(f)) {
    r <- rast(file.path(d$coef, sprintf("temp_coef_%d.tif", yr)))[[wk_run]]
    if (abs(scale - 1) >= 1e-9) r <- clamp(r * scale, upper = 1, values = TRUE)   # per layer
    writeRaster(r, f, datatype = "FLT4S", gdal = "COMPRESS=DEFLATE")
  }
  f
}
# reference infected raster: run weeks only, NA outside the score weeks and, for
# calibration, at every trap cell outside cal_zones (rpops skips NA cells)
reference_file <- function(yr, role) {
  f <- file.path(d$seed, sprintf("infected_%d_w%02d_%02d%s_%s.tif", yr, seed$start_week,
                                 seed$end_week, score_tag, role))
  if (file.exists(f)) return(f)
  inf <- rast(file.path(d$inf, sprintf("infected_%d.tif", yr)))[[wk_run]]
  keep <- NULL
  if (role == "calibrate") {
    z <- zone_cells(yr)
    keep <- rast(tmpl); values(keep) <- NA
    keep[unlist(z[c("transitional", "northern")[c(1, 0) %in% seed$cal_zones]])] <- 1
  }
  write_weekly_stack(function(j) {
    x <- inf[[j]]
    if (!(wk_run[j] %in% seed$score_weeks)) x <- init(x, NA)
    if (!is.null(keep)) x <- mask(x, keep)
    x
  }, length(wk_run), sprintf("week_%02d", wk_run), f)
}

# ---- starting infestation (week 14) -------------------------------------------------
trap_start <- function(obs_year, weeks, sim_year, combine = "max") {
  src <- zone_source_cells(paths$traps, tmpl, 2, years = obs_year)
  starting_infection(rast(file.path(d$inf, sprintf("infected_%d.tif", obs_year))), weeks,
                     tmpl, NULL, src, host = rast(host_file(sim_year)), combine = combine)
}
fltx_region <- local({
  r <- NULL
  function() {
    if (!is.null(r)) return(r)
    cl <- cells(tmpl)
    lat <- project(xyFromCell(tmpl, cl), crs(tmpl), "EPSG:4326")[, 2]
    st <- state_of(cl)
    inside <- (st %in% "Florida" & lat < seed$fl_max_lat) | (st %in% "Texas" & lat < seed$tx_max_lat)
    r <<- rast(tmpl); values(r) <- 0; r[cl[inside]] <- 1
    r <<- mask(r, tmpl)
    r
  }
})
start_file <- function(yr) {
  f <- file.path(d$seed, sprintf("start_%s_%d_w%02d%s.tif", scenario, yr, seed$start_week,
                                   if (scenario == "fltx") "" else spring_tag))
  if (file.exists(f)) return(f)
  host <- rast(host_file(yr))
  st <- switch(scenario,
    spring = trap_start(yr, seed$spring_weeks, yr, seed$spring_combine),
    fallspring = max(trap_start(yr - 1, seed$fall_weeks, yr),
                     trap_start(yr, seed$spring_weeks, yr, seed$spring_combine)),
    fltx = {
      h <- ifel(is.na(host), 0, host)
      mask(ifel(fltx_region() == 1 & h > 0, clamp(round(h * seed$fltx_fraction), lower = 1), 0),
           tmpl)
    })
  writeRaster(st, f, datatype = "INT1U", NAflag = 255, gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
  f
}
start_summary <- function(f) {
  st <- rast(f); cl <- cells(st, 1:255)[[1]]
  list(cells = length(cl), units = if (length(cl)) sum(st[cl][[1]]) else 0,
       states = if (length(cl)) paste(names(tb <- sort(table(state_of(cl)), decreasing = TRUE)),
                                     tb, sep = " ", collapse = ", ") else "")
}

tables <- { dt <- file.path(d$out, "tables"); dir.create(dt, showWarnings = FALSE)
            write_host_tables(dt, s$mortality_rate, s$mortality_time_lag) }
input_files <- function(yr, role) list(
  start = start_file(yr), host = host_file(yr), total_pop = f_tp, temp_coef = coef_file(yr),
  mask = f_tmpl, infected = reference_file(yr, role),
  pest_host = tables[["pest_host"]], competency = tables[["competency"]])

if (inputs_only) {
  for (yr in c(cal_years, max(cal_years) + 1)) {
    ss <- start_summary(start_file(yr))
    n_cal <- n_observations(rast(reference_file(yr, "calibrate")))
    n_val <- n_observations(rast(reference_file(yr, "validate")))
    coef_file(yr)
    message(elapsed(), " ", yr, ": start ", ss$cells, " cells, ", ss$units, " units (", ss$states,
            "); scored cell-weeks: calibration ", n_cal, ", validation ", n_val)
  }
  quit(save = "no")
}

suppressPackageStartupMessages(library(PoPS))
source("R/fn_rpops_patches.R"); patch_rpops_calibration(); patch_rpops_calibration_ranges()
patch_rpops_rmse(); patch_rpops_prior_files()

mcc <- function(tp, tn, fp, fn) {
  tp <- as.numeric(tp); tn <- as.numeric(tn); fp <- as.numeric(fp); fn <- as.numeric(fn)
  den <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  if (den == 0) NA_real_ else (tp * tn - fp * fn) / den
}
start_log <- list()

for (yr in cal_years) {
  # ---- calibrate yr --------------------------------------------------------------
  dc <- file.path(d$out, "calibration", yr); dir.create(dc, recursive = TRUE, showWarnings = FALSE)
  res_file <- file.path(dc, "calibration_result.rds")
  ss <- start_summary(start_file(yr))
  start_log[[length(start_log) + 1]] <- data.table(year = yr, role = "calibrate", ss)
  message(elapsed(), " start ", yr, ": ", ss$cells, " cells, ", ss$units, " units (", ss$states, ")")
  if (!file.exists(res_file)) {
    if (ss$cells == 0) { message("  no starting infestation in ", yr, "; skipping"); next }
    prev <- rev(Filter(file.exists, file.path(d$out, "calibration", cal_years[cal_years < yr],
                                              "calibration_result.rds")))
    if (length(prev)) {
      prev_res <- readRDS(prev[1])
      prior <- write_param_files(prev_res$posterior_means, as.matrix(prev_res$posterior_cov_matrix),
                                 dc, "prior")
      prior_n <- prev_res$total_number_of_observations
    } else {
      prior <- write_param_files(s$initial_means, NULL, dc, "prior"); prior_n <- 0
    }
    f <- input_files(yr, "calibrate")
    f$prior_means <- prior[["means"]]; f$prior_cov <- prior[["cov"]]
    n_obs <- n_observations(rast(f$infected))
    cfg <- pops_config(yr, "calibrate", f, dc, root, s, n_obs = n_obs, prior_n = prior_n)
    config <- configuration(write_pops_yaml(cfg, file.path(dc, "config_calibrate.yaml")))
    if (!is.null(config$failure)) stop("calibration config: ", config$failure)
    config <- copy_safe_host_pools(config)
    config$keep_proposed_parameters <- TRUE
    config$cew_ranges <- s$calibration_ranges
    rds <- file.path(dc, "config.rds"); saveRDS(config, rds)
    message(elapsed(), " calibrating ", yr, " on ", n_obs, " cell-weeks (prior ",
            if (length(prev)) basename(dirname(prev[1])) else "initial guess", ")")
    res <- calibrate(rds)
    if (is.character(res)) stop("calibration: ", res)
    names(res$posterior_means) <- PARAM_NAMES
    saveRDS(res, res_file)
    unlink(rds); unlink(file.path(dc, "calibration_not_complete.rds"))
  }
  res <- readRDS(res_file)
  message(elapsed(), " posterior means ", yr, ":")
  print(round(res$posterior_means, 4))

  # ---- forecast yr + 1 -------------------------------------------------------------
  vy <- yr + 1
  dv <- file.path(d$out, "validation", sprintf("%d_to_%d", yr, vy))
  dir.create(dv, recursive = TRUE, showWarnings = FALSE)
  ss <- start_summary(start_file(vy))
  start_log[[length(start_log) + 1]] <- data.table(year = vy, role = "forecast", ss)
  message(elapsed(), " start ", vy, ": ", ss$cells, " cells, ", ss$units, " units (", ss$states, ")")
  if (file.exists(file.path(dv, "validation_by_group.csv"))) next
  if (ss$cells == 0) { message("  no starting infestation in ", vy, "; no forecast"); next }
  pf <- write_param_files(res$posterior_means, as.matrix(res$posterior_cov_matrix), dv,
                          sprintf("params_from_%d", yr))
  f <- input_files(vy, "validate")
  f$param_means <- pf[["means"]]; f$param_cov <- pf[["cov"]]
  cfg <- pops_config(vy, "validate", f, dv, root, s)
  config <- configuration(write_pops_yaml(cfg, file.path(dv, "config_validate.yaml")))
  if (!is.null(config$failure)) stop("validation config: ", config$failure)
  config <- copy_safe_host_pools(config)
  rds <- file.path(dv, "config.rds"); saveRDS(config, rds)
  message(elapsed(), " forecasting ", vy, " (", s$validation_iterations, " runs)")
  pops_simulate(rds)
  fc <- summarise_weekly_runs(config$output_path, dv, vy, rast(f$host), tmpl,
                              levels = s$forecast_levels, keep_raw = FALSE)
  m <- validate(rds)
  cleanup_ensembles(config$output_path); unlink(rds)
  m$week <- wk_run[seq_len(nrow(m))]
  write.csv(m, file.path(dv, "validation_by_week.csv"), row.names = FALSE)

  # ---- skill by zone and state (score weeks, every trap cell) ------------------------
  # observed presence = moths caught (trap occurrence > 0); predicted = % of runs
  # with >= 1 infested unit. Threshold = occurrence 100 (>= 70 moths/week).
  occ  <- rast(file.path(d$occ, sprintf("cew_%d.tif", vy)))[[wk_run]]
  prob <- rast(fc[["prob"]]); p100 <- rast(fc[["prob_occ100"]]); mocc <- rast(fc[["mean_occ"]])
  z <- zone_cells(vy)
  all_traps <- unlist(z)
  st <- state_of(all_traps)
  groups <- c(z, list(non_southern = c(z$transitional, z$northern),
                      Mississippi = all_traps[st %in% "Mississippi"],
                      `North Carolina` = all_traps[st %in% "North Carolina"],
                      Virginia = all_traps[st %in% "Virginia"]))
  rows <- rbindlist(lapply(score_j, function(j) {
    o <- values(occ[[j]])[, 1]; p <- values(prob[[j]])[, 1] / 100
    q <- values(p100[[j]])[, 1] / 100; mo <- values(mocc[[j]])[, 1]
    rbindlist(lapply(groups, function(cl) {
      cl <- cl[!is.na(o[cl])]
      if (!length(cl)) return(NULL)
      y <- o[cl] > 0; pr <- p[cl]; yhat <- pr >= 0.5; y100 <- o[cl] >= 100
      data.table(week = wk_run[j], n = length(cl), observed = sum(y), mean_prob = mean(pr),
                 brier = mean((pr - y)^2), tp = sum(y & yhat), tn = sum(!y & !yhat),
                 fp = sum(!y & yhat), fn = sum(y & !yhat),
                 obs_occ = mean(o[cl]), pred_occ = mean(mo[cl]),
                 obs100 = sum(y100), brier100 = mean((q[cl] - y100)^2))
    }), idcol = "group")
  }))
  fwrite(rows, file.path(dv, "validation_by_group_week.csv"))
  gs <- rows[, .(cell_weeks = sum(n), observed_present = round(sum(observed) / sum(n), 2),
                 mean_prob = round(weighted.mean(mean_prob, n), 3),
                 brier = round(weighted.mean(brier, n), 3),
                 brier_climatology = round({ q <- sum(observed) / sum(n); q * (1 - q) }, 3),
                 mcc = round(mcc(sum(tp), sum(tn), sum(fp), sum(fn)), 2),
                 obs_occ = round(weighted.mean(obs_occ, n), 1),
                 pred_occ = round(weighted.mean(pred_occ, n), 1),
                 share_over_threshold = round(sum(obs100) / sum(n), 2),
                 brier_threshold = round(weighted.mean(brier100, n), 3)), by = group]
  gs[, `:=`(scenario = scenario, cal_year = yr, val_year = vy)]
  fwrite(gs, file.path(dv, "validation_by_group.csv"))
  message(elapsed(), " forecast skill ", vy, " (weeks ", min(seed$score_weeks), "-",
          max(seed$score_weeks), "):")
  print(gs[, !c("scenario", "cal_year", "val_year")])

  # ---- maps: start + five forecast weeks --------------------------------------------
  png(file.path(dv, sprintf("forecast_maps_%d.png", vy)), width = 1500, height = 1000, res = 130)
  op <- par(mfrow = c(2, 3), mar = c(1, 1, 2.5, 4))
  sr <- rast(f$start); sr[sr == 0] <- NA
  plot(tmpl * 0, col = "grey92", legend = FALSE, axes = FALSE,
       main = sprintf("%s start, week %d: infested units", scenario, seed$start_week))
  plot(sr, add = TRUE, col = hcl.colors(20, "YlOrRd", rev = TRUE))
  lines(vect(us), col = "grey60", lwd = 0.5)
  xy <- xyFromCell(tmpl, all_traps); south <- all_traps %in% z$southern
  for (w in c(20, 24, 28, 32, 36)) {
    j <- match(w, wk_run)
    plot(prob[[j]], type = "continuous", range = c(0, 100), axes = FALSE,
         col = hcl.colors(50, "YlOrRd", rev = TRUE),
         main = sprintf("%d week %d: %% of runs infested", vy, w))
    lines(vect(us), col = "grey60", lwd = 0.5)
    o <- values(occ[[j]])[all_traps, 1]; k <- !is.na(o)
    points(xy[k, , drop = FALSE], pch = ifelse(south[k], 24, 21),
           bg = ifelse(o[k] > 0, "black", "white"), cex = 0.9)
  }
  par(op); dev.off()
}
fwrite(rbindlist(start_log), file.path(d$out, sprintf("starts_%d_%d.csv", first_cal, last_cal)))
message(elapsed(), " done: ", d$out)
