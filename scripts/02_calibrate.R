# Rolling calibration: one ABC calibration per year (full 1 km runs).
#
# For year t (pops_settings$cal_years):
#   prior     = posterior of year t-1 (if cumulative_prior), else uninformative
#   start     = southern-zone trap catches 1 Jan - mid-May (run/<tag>/start_<t>.tif)
#   simulate  = weeks start_week-end_week with treatment (config/pops_settings.R)
#   calibrate = "mcc and RMSE" against transitional + northern trap cells in the
#               score weeks (run/<tag>/reference_<t>_calibrate.tif)
#   posterior = pops_outputs/<run_label>/calibration/<t>/calibration_result.rds,
#               the prior of t+1 and the parameters of the t+1 forecast (03_validate.R)
# A year whose result already exists is skipped, so a chain can be resubmitted.
#
# Run on Hazel (scripts/hpc/submit_full.sh submits one job per year, each
# waiting for the year before).
# Usage: Rscript scripts/02_calibrate.R            all calibration years in order
#        Rscript scripts/02_calibrate.R 2012       one year (needs 2011's posterior if cumulative)

args <- commandArgs(trailingOnly = TRUE)
# Hazel AUP: no analysis on login nodes. On Linux, refuse to run outside a Slurm job.
if (Sys.info()[["sysname"]] == "Linux" && !nzchar(Sys.getenv("SLURM_JOB_ID")))
  stop("Run this through sbatch (scripts/hpc/submit_full.sh), never on a Hazel login node.")
suppressPackageStartupMessages({ library(PoPS); library(terra) })
source("config/paths.R"); source("config/pops_settings.R")
source("R/fn_grid.R"); source("R/fn_pops_inputs.R"); source("R/fn_pops_config.R")
source("R/fn_full_run.R"); source("R/fn_rpops_patches.R")
patch_rpops_calibration()          # rpops 3.0.0 calibrate() ignores its ABC proposals otherwise
patch_rpops_calibration_ranges()   # generation-1 ranges from s$calibration_ranges
patch_rpops_rmse()                 # RMSE is NaN in weeks with no scored cells
patch_rpops_prior_files()          # chained years: rpops never reads prior files

s <- pops_settings
years <- if (length(args)) as.integer(args) else s$cal_years
root <- paths$out
d <- full_dirs(s)
cal_dir <- function(yr) file.path(d$out, "calibration", yr)
tables <- { dt <- file.path(d$out, "tables"); dir.create(dt, recursive = TRUE, showWarnings = FALSE)
            write_host_tables(dt, s$mortality_rate, s$mortality_time_lag) }
yaml::write_yaml(s, file.path(d$out, "settings.yaml"))
t0 <- Sys.time()
elapsed <- function() sprintf("[%6.1f min]", as.numeric(difftime(Sys.time(), t0, units = "mins")))
message(sprintf(paste("run %s: weeks %d-%d, score weeks %d-%d (zones %s), latency %d, mortality %g",
                      "after %d weeks, temperature DD/%g, treatment %s (efficacy %g), metric '%s',",
                      "ABC %g x %g, %g cores"),
                s$run_label, s$start_week, s$end_week, min(s$score_weeks), max(s$score_weeks),
                paste(s$cal_zones, collapse = ","), s$latency_period, s$mortality_rate,
                s$mortality_time_lag, s$temp_ref_dd, s$use_treatment, s$treatment_efficacy,
                s$success_metric, s$generation_size, s$number_of_generations, s$number_of_cores))

for (yr in years) {
  out <- cal_dir(yr)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  res_file <- file.path(out, "calibration_result.rds")
  if (file.exists(res_file)) { message(yr, ": already calibrated, skipping"); next }
  f <- full_files(yr, "calibrate", s, tables)
  miss <- unlist(f)[!file.exists(unlist(f))]
  if (length(miss)) stop(yr, ": missing inputs (01_prep_infected.R):\n  ", paste(miss, collapse = "\n  "))
  st <- rast(f$start); n_start <- global(st > 0, "sum", na.rm = TRUE)[[1]]
  if (n_start == 0) stop(yr, ": the starting infestation is empty")

  # ---- prior -------------------------------------------------------------------
  prev <- cal_dir(yr - 1)
  use_prev <- s$cumulative_prior && yr != min(s$cal_years)
  if (use_prev && !file.exists(file.path(prev, "calibration_result.rds")))
    stop("No posterior for ", yr - 1, "; calibrate it first (cumulative_prior = TRUE).")
  if (use_prev) {
    prev_res <- readRDS(file.path(prev, "calibration_result.rds"))
    prior <- write_param_files(prev_res$posterior_means, as.matrix(prev_res$posterior_cov_matrix),
                               out, "prior")
    prior_n <- prev_res$total_number_of_observations
  } else {
    prior <- write_param_files(s$initial_means, NULL, out, "prior")
    prior_n <- 0
  }

  # ---- config + calibrate --------------------------------------------------------
  f$prior_means <- prior[["means"]]; f$prior_cov <- prior[["cov"]]
  n_obs <- n_observations(rast(f$infected))
  cfg <- pops_config(yr, "calibrate", f, out, root, s, n_obs = n_obs, prior_n = prior_n)
  config <- configuration(write_pops_yaml(cfg, file.path(out, "config_calibrate.yaml")))
  if (!is.null(config$failure)) stop(yr, ": ", config$failure)
  config <- copy_safe_host_pools(config)    # see R/fn_rpops_patches.R (4)
  config$keep_proposed_parameters <- TRUE    # see R/fn_rpops_patches.R
  config$cew_ranges <- s$calibration_ranges  # see R/fn_rpops_patches.R
  rds <- file.path(out, "config.rds"); saveRDS(config, rds)

  message(sprintf("%s calibrating %d on %d cell-weeks from %d start cells (prior: %s, prior n = %s)",
                  elapsed(), yr, n_obs, n_start, if (use_prev) yr - 1 else "initial guess", prior_n))
  res <- calibrate(rds)
  if (is.character(res)) stop(yr, ": ", res)
  names(res$posterior_means) <- PARAM_NAMES
  saveRDS(res, res_file)
  unlink(rds)
  message(elapsed(), " posterior means ", yr, ":")
  print(round(res$posterior_means, 4))
}
