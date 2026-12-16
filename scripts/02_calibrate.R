# Rolling calibration: one ABC calibration per year.
#
# For year t (pops_settings$cal_years):
#   prior     = posterior of year t-1 (if cumulative_prior), else uninformative
#   calibrate = compare 52 weekly simulated layers with infected_<t>.tif
#   posterior = written to pops_outputs/calibration/<t>/ and used for
#               (a) the prior of year t+1 and (b) the forecast of year t+1 in 03_validate.R
#
# Run on Hazel (ABC = thousands of PoPS runs on a 1 km eastern-US grid).
# Usage: Rscript scripts/02_calibrate.R            all calibration years in order
#        Rscript scripts/02_calibrate.R 2012       one year (needs 2011's posterior if cumulative)

suppressPackageStartupMessages({ library(PoPS); library(terra) })
source("config/paths.R"); source("config/pops_settings.R")
source("R/fn_pops_config.R"); source("R/fn_rpops_patches.R")
patch_rpops_calibration()          # rpops 3.0.0 calibrate() ignores its ABC proposals otherwise
patch_rpops_calibration_ranges()   # generation-1 ranges from s$calibration_ranges
patch_rpops_prior_files()          # chained years: rpops never reads prior files

s <- pops_settings
args <- commandArgs(trailingOnly = TRUE)
years <- if (length(args)) as.integer(args) else s$cal_years

root    <- paths$out
in_dir  <- file.path(root, "pops_inputs")
inf_dir <- file.path(in_dir, "infected")
cal_dir <- function(yr) file.path(paths$pops_out, "calibration", yr)
n_obs   <- read.csv(file.path(inf_dir, "n_observations.csv"))
tables  <- write_host_tables(in_dir, s$mortality_rate, s$mortality_time_lag)

input_files <- function(yr) list(
  start      = file.path(inf_dir, sprintf("start_%d_%s.tif", yr, s$start_method)),
  host       = file.path(paths$host, sprintf("all_hosts_%d.tif", yr)),
  total_pop  = file.path(paths$host, "total_populations.tif"),
  temp_coef  = file.path(paths$coefficient, sprintf("temp_coef_%d.tif", yr)),
  mask       = paths$template,
  infected   = file.path(inf_dir, sprintf("infected_%d.tif", yr)),
  pest_host  = tables[["pest_host"]],
  competency = tables[["competency"]]
)

for (yr in years) {
  out <- cal_dir(yr)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  # ---- prior -----------------------------------------------------------------
  prev <- cal_dir(yr - 1)
  use_prev <- s$cumulative_prior && yr != min(s$cal_years) &&
    file.exists(file.path(prev, "calibration_result.rds"))
  if (s$cumulative_prior && yr != min(s$cal_years) && !use_prev)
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

  # ---- config + calibrate ------------------------------------------------------
  f <- input_files(yr)
  f$prior_means <- prior[["means"]]; f$prior_cov <- prior[["cov"]]
  cfg <- pops_config(yr, "calibrate", f, out, root, s,
                     n_obs = n_obs$observed_cell_weeks[n_obs$year == yr], prior_n = prior_n)
  yml <- write_pops_yaml(cfg, file.path(out, sprintf("config_calibrate_%d.yaml", yr)))
  config <- configuration(yml)
  if (!is.null(config$failure)) stop(yr, ": ", config$failure)
  config <- copy_safe_host_pools(config)   # see R/fn_rpops_patches.R (4)
  config$keep_proposed_parameters <- TRUE   # see R/fn_rpops_patches.R
  config$cew_ranges <- s$calibration_ranges       # see R/fn_rpops_patches.R
  rds <- file.path(out, "config.rds"); saveRDS(config, rds)

  message(sprintf("Calibrating %d (prior: %s, prior n = %s)", yr,
                  if (use_prev) yr - 1 else "initial guess", prior_n))
  res <- calibrate(rds)
  if (is.character(res)) stop(yr, ": ", res)
  names(res$posterior_means) <- PARAM_NAMES
  saveRDS(res, file.path(out, "calibration_result.rds"))
  print(round(res$posterior_means, 4))
}
