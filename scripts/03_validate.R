# Rolling validation: forecast year t+1 with the parameters calibrated on year t.
#
# For each calibrated year t:
#   parameters = posterior means + covariance from pops_outputs/calibration/<t>/
#   simulate   = year t+1, `validation_iterations` stochastic runs
#   forecast   = weekly rasters across runs (R/fn_pops_outputs.R): prob_<t+1>.tif,
#                prob_occ<L>_<t+1>.tif, mean_occ_<t+1>.tif (52 layers each)
#   compare    = with infected_<t+1>.tif, week by week (rpops validate())
# Results: pops_outputs/validation/<t>_to_<t+1>/ and a summary across all years
# in pops_outputs/validation/validation_summary.csv.
# rpops's create_summary_stats_and_stacks() is not used: it writes ~137 GB of
# uncompressed files per year and its file names make validate() compare the
# wrong weeks (see R/fn_pops_outputs.R).
#
# Usage: Rscript scripts/03_validate.R          all years that have a calibration
#        Rscript scripts/03_validate.R 2012     forecast 2013 from the 2012 calibration

suppressPackageStartupMessages({ library(PoPS); library(terra) })
source("config/paths.R"); source("config/pops_settings.R")
source("R/fn_grid.R"); source("R/fn_pops_config.R"); source("R/fn_pops_outputs.R")
source("R/fn_rpops_patches.R")

s <- pops_settings
args <- commandArgs(trailingOnly = TRUE)
cal_years <- if (length(args)) as.integer(args) else s$cal_years

root    <- paths$out
in_dir  <- file.path(root, "pops_inputs")
inf_dir <- file.path(in_dir, "infected")
tables  <- write_host_tables(in_dir, s$mortality_rate, s$mortality_time_lag)
tmpl    <- rast(paths$template)

summary_rows <- list()
for (t in cal_years) {
  v <- t + 1
  res_file <- file.path(paths$pops_out, "calibration", t, "calibration_result.rds")
  if (!file.exists(res_file)) { message("no calibration for ", t, "; skipping"); next }
  if (!file.exists(file.path(inf_dir, sprintf("infected_%d.tif", v)))) {
    message("no observations for ", v, "; skipping"); next
  }
  out <- file.path(paths$pops_out, "validation", sprintf("%d_to_%d", t, v))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  res <- readRDS(res_file)
  par <- write_param_files(res$posterior_means, as.matrix(res$posterior_cov_matrix), out,
                           sprintf("params_from_%d", t))
  f <- list(
    start      = file.path(inf_dir, sprintf("start_%d_%s.tif", v, s$start_method)),
    host       = file.path(paths$host, sprintf("all_hosts_%d.tif", v)),
    total_pop  = file.path(paths$host, "total_populations.tif"),
    temp_coef  = file.path(paths$coefficient, sprintf("temp_coef_%d.tif", v)),
    mask       = paths$template,
    infected   = file.path(inf_dir, sprintf("infected_%d.tif", v)),
    pest_host  = tables[["pest_host"]],
    competency = tables[["competency"]],
    param_means = par[["means"]], param_cov = par[["cov"]]
  )
  cfg <- pops_config(v, "validate", f, out, root, s)
  yml <- write_pops_yaml(cfg, file.path(out, sprintf("config_validate_%d.yaml", v)))
  config <- configuration(yml)
  if (!is.null(config$failure)) stop(v, ": ", config$failure)
  config <- copy_safe_host_pools(config)   # see R/fn_rpops_patches.R (4)
  rds <- file.path(out, "config.rds"); saveRDS(config, rds)

  message(sprintf("Forecasting %d with %d parameters (%d runs)", v, t, s$validation_iterations))
  pops_simulate(rds)
  fc <- summarise_weekly_runs(config$output_path, out, v, rast(f$host), tmpl,
                              levels = s$forecast_levels, keep_raw = s$keep_raw_runs)
  message("forecast rasters: ", paste(basename(fc), collapse = ", "))
  m <- validate(rds)                       # one row per weekly output step
  if (!s$keep_ensembles) cleanup_ensembles(config$output_path)
  m$week <- seq_len(nrow(m)); m$cal_year <- t; m$val_year <- v
  write.csv(m, file.path(out, "validation_by_week.csv"), row.names = FALSE)
  summary_rows[[length(summary_rows) + 1]] <- m
}

if (length(summary_rows)) {
  all <- do.call(rbind, summary_rows)
  write.csv(all, file.path(paths$pops_out, "validation", "validation_summary.csv"),
            row.names = FALSE)
  # one line per forecast year: mean of the weekly metrics over weeks with data
  num <- sapply(all, is.numeric)
  print(aggregate(all[, num & !names(all) %in% c("week", "cal_year", "val_year", "output_ts")],
                  by = list(cal_year = all$cal_year, val_year = all$val_year),
                  FUN = mean, na.rm = TRUE))
}
