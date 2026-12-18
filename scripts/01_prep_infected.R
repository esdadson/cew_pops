# Occurrence + host + temperature -> PoPS inputs for the full 1 km runs
#
# Per year (see R/fn_full_run.R for the layout):
#   infected/infected_<yr>.tif     52 weekly infested host units (NA = no trap):
#                                  round(host * occurrence / 100), >= 1 if moths caught
#   run/<tag>/start_<yr>.tif       starting infestation at start_week: southern-zone
#                                  trap cells, weekly units over spring_weeks added
#                                  up and capped at host
#   run/<tag>/temp_coef_<yr>.tif   run weeks, DD / temp_ref_dd per day, capped at 1
#   run/<tag>/reference_<yr>_calibrate.tif / _validate.tif   run weeks, scored weeks
#   run/<tag>/treatment_<yr>.tif   1 in every cell with host
#   run/<tag>/inputs_summary.csv
# and host/total_populations.tif (100 inside the domain).
# Needs 01_prep_traps.R, 01_prep_hosts.R and 01_prep_temperature.R for every year.
#
# Usage: Rscript scripts/01_prep_infected.R              every year the run needs
#        Rscript scripts/01_prep_infected.R 2008 2009    only these years

suppressPackageStartupMessages({ library(terra); library(data.table) })
source("config/paths.R"); source("config/pops_settings.R")
source("R/fn_grid.R"); source("R/fn_pops_inputs.R"); source("R/fn_temperature_coefficient.R")
source("R/fn_full_run.R")
args <- commandArgs(trailingOnly = TRUE)
# Hazel AUP: no analysis on login nodes. On Linux, refuse to run outside a Slurm job.
if (Sys.info()[["sysname"]] == "Linux" && !nzchar(Sys.getenv("SLURM_JOB_ID")))
  stop("Run this through sbatch (scripts/hpc/submit_full.sh), never on a Hazel login node.")
terraOptions(progress = 0, memfrac = 0.6)

s <- pops_settings
years <- if (length(args)) as.integer(args) else
  intersect(sort(unique(c(s$cal_years, s$cal_years + 1))), 2008:s$last_data_year)
d <- full_dirs(s)
dir.create(d$inf, recursive = TRUE, showWarnings = FALSE)
dir.create(d$run, recursive = TRUE, showWarnings = FALSE)
tmpl <- rast(paths$template)
t0 <- Sys.time()
elapsed <- function() sprintf("[%5.1f min]", as.numeric(difftime(Sys.time(), t0, units = "mins")))
message("inputs for ", paste(range(years), collapse = "-"), " in ", d$run)

need <- unlist(lapply(years, function(yr) c(
  file.path(d$occ, sprintf("cew_%d.tif", yr)), file.path(d$host, sprintf("all_hosts_%d.tif", yr)),
  file.path(d$coef, sprintf("temp_coef_%d.tif", yr)))))
if (any(!file.exists(need)))
  stop("missing inputs (01_prep_traps.R, 01_prep_hosts.R, 01_prep_temperature.R):\n  ",
       paste(need[!file.exists(need)], collapse = "\n  "))

f_tp <- file.path(d$host, "total_populations.tif")
if (!file.exists(f_tp))
  writeRaster(tmpl * 100, f_tp, datatype = "INT1U", NAflag = 255, gdal = "COMPRESS=DEFLATE")

rows <- list()
for (yr in years) {
  f_inf <- file.path(d$inf, sprintf("infected_%d.tif", yr))
  if (!file.exists(f_inf)) {
    occ <- rast(file.path(d$occ, sprintf("cew_%d.tif", yr)))
    host <- rast(file.path(d$host, sprintf("all_hosts_%d.tif", yr)))
    inf <- infected_from_occurrence(occ, host, min_one = s$min_one_infected_if_caught)
    write_weekly_stack(function(i) inf[[i]], 52, names(occ), f_inf)
  }
  rows[[length(rows) + 1]] <- r <- build_run_inputs(yr, s, tmpl)
  message(elapsed(), " ", yr, ": start ", r$start_cells, " cells, ", r$start_units,
          " units; scored cell-weeks: calibration ", r$cal_cell_weeks, ", validation ",
          r$val_cell_weeks)
}
f_sum <- file.path(d$run, "inputs_summary.csv")
old <- if (file.exists(f_sum)) fread(f_sum)[!year %in% years] else NULL
fwrite(rbind(old, rbindlist(rows))[order(year)], f_sum)
message(elapsed(), " done: ", f_sum)
