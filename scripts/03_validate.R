# Rolling validation: forecast year t+1 with the parameters calibrated on year t
# (full 1 km runs).
#
# For each calibrated year t whose t+1 has trap data:
#   parameters = posterior means + covariance from calibration/<t>/
#   simulate   = year t+1 from its own spring start, with treatment,
#                `validation_iterations` stochastic runs
#   forecast   = weekly rasters across runs (R/fn_pops_outputs.R): prob_<t+1>.tif,
#                prob_occ100_<t+1>.tif, mean_occ_<t+1>.tif (one layer per run week)
#   compare    = rpops validate() against reference_<t+1>_validate.tif, and skill by
#                zone and state at every trap cell in the score weeks
#                (R/fn_validation.R)
# Results: pops_outputs/<run_label>/validation/<t>_to_<t+1>/ and, across years,
# validation/validation_by_group_all.csv. A year whose results exist is skipped.
#
# Usage: Rscript scripts/03_validate.R          all years that have a calibration
#        Rscript scripts/03_validate.R 2012     forecast 2013 from the 2012 calibration

args <- commandArgs(trailingOnly = TRUE)
# Hazel AUP: no analysis on login nodes. On Linux, refuse to run outside a Slurm job.
if (Sys.info()[["sysname"]] == "Linux" && !nzchar(Sys.getenv("SLURM_JOB_ID")))
  stop("Run this through sbatch (scripts/hpc/submit_full.sh), never on a Hazel login node.")
suppressPackageStartupMessages({ library(PoPS); library(terra); library(data.table) })
source("config/paths.R"); source("config/pops_settings.R")
source("R/fn_grid.R"); source("R/fn_pops_inputs.R"); source("R/fn_pops_config.R")
source("R/fn_pops_outputs.R"); source("R/fn_full_run.R"); source("R/fn_validation.R")
source("R/fn_rpops_patches.R")

s <- pops_settings
s$number_of_cores <- s$validation_cores
cal_years <- if (length(args)) as.integer(args) else s$cal_years
root <- paths$out
d <- full_dirs(s)
tables <- write_host_tables(file.path(d$out, "tables"), s$mortality_rate, s$mortality_time_lag)
tmpl <- rast(paths$template)
lk <- state_lookup(tmpl)
wk_run <- s$start_week:s$end_week
t0 <- Sys.time()
elapsed <- function() sprintf("[%6.1f min]", as.numeric(difftime(Sys.time(), t0, units = "mins")))

for (t in cal_years) {
  v <- t + 1
  res_file <- file.path(d$out, "calibration", t, "calibration_result.rds")
  if (v > s$last_data_year) { message("no trap data for ", v, "; no forecast to score"); next }
  if (!file.exists(res_file)) stop("no calibration for ", t, ": ", res_file)
  out <- file.path(d$out, "validation", sprintf("%d_to_%d", t, v))
  if (file.exists(file.path(out, "validation_by_group.csv"))) { message(v, ": done, skipping"); next }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  f <- full_files(v, "validate", s, tables)
  miss <- unlist(f)[!file.exists(unlist(f))]
  if (length(miss)) stop(v, ": missing inputs (01_prep_infected.R):\n  ", paste(miss, collapse = "\n  "))

  res <- readRDS(res_file)
  par <- write_param_files(res$posterior_means, as.matrix(res$posterior_cov_matrix), out,
                           sprintf("params_from_%d", t))
  f$param_means <- par[["means"]]; f$param_cov <- par[["cov"]]
  cfg <- pops_config(v, "validate", f, out, root, s)
  config <- configuration(write_pops_yaml(cfg, file.path(out, "config_validate.yaml")))
  if (!is.null(config$failure)) stop(v, ": ", config$failure)
  config <- copy_safe_host_pools(config)   # see R/fn_rpops_patches.R (4)
  rds <- file.path(out, "config.rds"); saveRDS(config, rds)

  message(sprintf("%s forecasting %d with %d parameters (%d runs, %d cores)", elapsed(), v, t,
                  s$validation_iterations, s$number_of_cores))
  pops_simulate(rds)
  fc <- summarise_weekly_runs(config$output_path, out, v, rast(f$host), tmpl,
                              levels = s$forecast_levels, keep_raw = s$keep_raw_runs)
  m <- validate(rds)                       # one row per weekly output step
  if (!s$keep_ensembles) cleanup_ensembles(config$output_path)
  unlink(rds)
  m$week <- wk_run[seq_len(nrow(m))]; m$cal_year <- t; m$val_year <- v
  write.csv(m, file.path(out, "validation_by_week.csv"), row.names = FALSE)

  # skill by zone and state at every trap cell in the score weeks
  occ <- rast(file.path(d$occ, sprintf("cew_%d.tif", v)))[[wk_run]]
  z <- zone_cells(v, tmpl)
  sk <- forecast_skill(occ, fc, wk_run, s$score_weeks, z, lk$of)
  sk$by_group[, `:=`(cal_year = t, val_year = v)]
  fwrite(sk$by_week, file.path(out, "validation_by_group_week.csv"))
  fwrite(sk$by_group, file.path(out, "validation_by_group.csv"))
  message(elapsed(), " forecast skill ", v, " (weeks ", min(s$score_weeks), "-", max(s$score_weeks), "):")
  print(sk$by_group)
  forecast_maps_png(file.path(out, sprintf("forecast_maps_%d.png", v)), rast(f$start),
                    rast(fc[["prob"]]), occ, wk_run, z, lk$states, tmpl, v,
                    sprintf("Spring start, week %d: infested units", s$start_week))
}

# all forecast years of this run in one table
fs <- list.files(file.path(d$out, "validation"), "^validation_by_group\\.csv$", recursive = TRUE,
                 full.names = TRUE)
if (length(fs)) {
  all <- rbindlist(lapply(fs, fread))[order(val_year, group)]
  fwrite(all, file.path(d$out, "validation", "validation_by_group_all.csv"))
  message("summary: ", file.path(d$out, "validation", "validation_by_group_all.csv"))
}
