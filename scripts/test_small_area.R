# End-to-end test of the yearly calibrate -> forecast/validate scheme on a test area.
#
# Builds every PoPS input for the test area, calibrates on one year with a small
# ABC, forecasts the next year with the posterior, and reports how the forecast
# does at southern-zone vs non-southern trap cells.
#
# Presets (choose with the first argument or $CEW_TEST_PRESET; default "small"):
#   small    300 km box on the North Carolina-Virginia border (36.60 N, 77.41 W),
#            1 km grid; calibrate 2013, forecast 2014. 22 southern + 9 non-southern
#            trap cells; 4 southern start cells, no dispersal direction.
#   east5km  whole model domain (eastern US east of 100 W) on a 5 km grid;
#            calibrate 2008, forecast 2009. The 2008 start is the fall-2007 catches
#            at ~50 southern-zone trap cells; both dispersal kernels point north and
#            their kappas are calibrated. Inputs are aggregated from 1 km (traps:
#            mean occurrence of trap cells; Daymet: daily temps averaged to 5 km
#            before degree days; hosts: CDL straight to 5 km cover).
#
# Everything is written to pops_test/<preset folder>/ in the corn_earworm output
# folder on the research drive (or to $CEW_TEST_DIR if set); nothing else there is
# changed. Inputs already built are reused. Don't point it at a folder synced by
# iCloud (e.g. ~/Desktop with Desktop & Documents sync on): rpops re-reads the
# trap raster on every calibration run, and reads there failed intermittently
# ("[mask] cannot read from ...") after 70-150 runs.
#
# Usage: Rscript scripts/test_small_area.R [small|east5km] [inputs]
#        "inputs" builds the inputs only.

suppressPackageStartupMessages({ library(terra); library(data.table); library(ncdf4) })
source("config/paths.R"); source("config/pops_settings.R")
source("R/fn_grid.R"); source("R/fn_hosts.R"); source("R/fn_temperature_coefficient.R")
source("R/fn_pops_inputs.R"); source("R/fn_pops_config.R"); source("R/fn_pops_outputs.R")
terraOptions(progress = 0)

presets <- list(
  small = list(
    folder = "small_area", agg = 1,
    center_lonlat = c(-77.41, 36.60), half_width_m = 150000,
    seed_year = 2012, cal_year = 2013, val_year = 2014,
    natural_dir = "NONE", anthropogenic_dir = "NONE", estimate_kappa = FALSE,
    host_groups = names(CEW_HOST_GROUPS),
    # small ABC and ensemble: this checks that everything runs, it is not a real calibration
    generation_size = 20, number_of_generations = 3,
    validation_iterations = 20, number_of_cores = 6),
  east5km = list(
    folder = "east_5km", agg = 5,
    center_lonlat = NULL, half_width_m = NULL,          # whole model domain
    seed_year = 2007, cal_year = 2008, val_year = 2009,
    natural_dir = "N", anthropogenic_dir = "N", estimate_kappa = TRUE,
    host_groups = "all_hosts",                          # the only layer PoPS reads
    generation_size = 20, number_of_generations = 3,
    validation_iterations = 20, number_of_cores = 2),  # 12 workers x ~4.5 GB exhausted 32 GB RAM; 4 hit 95% with ~25 GB used by other apps
  # same folder and grid as east5km, one year later: run with "inputs" to add the
  # 2010-2011 inputs used by the rolling runs in scripts/test_seeding.R
  east5km_2011 = list(
    folder = "east_5km", agg = 5,
    center_lonlat = NULL, half_width_m = NULL,
    seed_year = 2009, cal_year = 2010, val_year = 2011,
    natural_dir = "N", anthropogenic_dir = "N", estimate_kappa = TRUE,
    host_groups = "all_hosts",
    generation_size = 20, number_of_generations = 3,
    validation_iterations = 20, number_of_cores = 2)
)
args <- commandArgs(trailingOnly = TRUE)
inputs_only <- "inputs" %in% args
preset <- intersect(args, names(presets))
preset <- if (length(preset)) preset[1] else Sys.getenv("CEW_TEST_PRESET", "small")
test <- presets[[preset]]
if (is.null(test)) stop("unknown preset ", preset, "; use one of ", paste(names(presets), collapse = ", "))
# Hazel AUP: no analysis on login nodes. On Linux, refuse to run outside a Slurm job.
if (Sys.info()[["sysname"]] == "Linux" && !nzchar(Sys.getenv("SLURM_JOB_ID")))
  stop("Run this through sbatch on Hazel, never on a login node (see scripts/hpc/README.md).")

s <- pops_settings
s$cal_years <- test$cal_year
s[c("generation_size", "number_of_generations", "validation_iterations", "number_of_cores",
    "natural_dir", "anthropogenic_dir")] <-
  test[c("generation_size", "number_of_generations", "validation_iterations", "number_of_cores",
         "natural_dir", "anthropogenic_dir")]
if (test$estimate_kappa) s$params_to_estimate[5:6] <- TRUE   # natural, anthropogenic kappa
s$keep_ensembles <- FALSE; s$keep_raw_runs <- FALSE
# this test starts on 1 Jan with 52 weekly layers, the old model structure and no
# treatment (the shared settings now describe the mid-May full runs)
s$start_week <- NULL; s$n_weeks <- NULL; s$use_treatment <- FALSE
s$latency_period <- 6; s$mortality_time_lag <- 4; s$success_metric <- "mcc"
s$natural_dir <- test$natural_dir; s$anthropogenic_dir <- test$anthropogenic_dir
s$params_to_estimate <- c(TRUE, TRUE, TRUE, TRUE, test$estimate_kappa, test$estimate_kappa)

root <- normalizePath(Sys.getenv("CEW_TEST_DIR", file.path(paths$out, "pops_test", test$folder)),
                      winslash = "/", mustWork = FALSE)
d_in <- file.path(root, "pops_inputs")
d <- list(occ = file.path(d_in, "occurrence"), host = file.path(d_in, "host"),
          coef = file.path(d_in, "coefficient"), inf = file.path(d_in, "infected"),
          cal = file.path(root, "pops_outputs", "calibration", test$cal_year),
          val = file.path(root, "pops_outputs", "validation",
                          sprintf("%d_to_%d", test$cal_year, test$val_year)))
invisible(lapply(d, dir.create, recursive = TRUE, showWarnings = FALSE))
years <- test$seed_year:test$val_year
sim_years <- c(test$cal_year, test$val_year)
t0 <- Sys.time()
message("preset ", preset, ": ", test$agg, " km grid, calibrate ", test$cal_year, ", forecast ",
        test$val_year, ", direction ", test$natural_dir, "/", test$anthropogenic_dir)
elapsed <- function() sprintf("[%4.1f min]", as.numeric(difftime(Sys.time(), t0, units = "mins")))

# ---- 1. grid ------------------------------------------------------------------
# t1k: the 1 km cells covering the test area; tmpl: the model grid (t1k aggregated
# by `agg`; a coarse cell is in the domain if any of its 1 km cells is)
full <- rast(paths$template)
t1k <- if (is.null(test$center_lonlat)) full else {
  ctr <- project(matrix(test$center_lonlat, 1), "EPSG:4326", crs(full))
  h <- test$half_width_m
  crop(full, ext(ctr[1] - h, ctr[1] + h, ctr[2] - h, ctr[2] + h), snap = "out")
}
to_grid <- function(r, fun = "mean") {          # 1 km layer(s) -> model grid
  if (test$agg > 1) aggregate(r, test$agg, fun = fun, na.rm = TRUE) else r
}
f_tmpl <- file.path(d_in, "template.tif")
if (!file.exists(f_tmpl))
  writeRaster(to_grid(t1k, "max"), f_tmpl, datatype = "INT1U", NAflag = 255,
              gdal = "COMPRESS=DEFLATE")
tmpl <- rast(f_tmpl)
message(elapsed(), " grid: ", nrow(tmpl), " x ", ncol(tmpl), " cells of ", test$agg, " km, ",
        global(tmpl, "notNA")[[1]], " in the domain")

# ---- 2. trap occurrence (crop of the full-domain rasters) -----------------------
for (yr in years) {
  f <- file.path(d$occ, sprintf("cew_%d.tif", yr))
  if (file.exists(f)) next
  occ <- crop(rast(file.path(paths$occurrence, sprintf("cew_%d.tif", yr))), t1k)
  # coarse grid: mean occurrence of the trap cells inside each cell (NA if none)
  occ <- mask(round(to_grid(occ, "mean")), tmpl)
  writeRaster(occ, f, datatype = "INT1U", NAflag = 255, gdal = "COMPRESS=DEFLATE",
              overwrite = TRUE)
}

# ---- 3. hosts ------------------------------------------------------------------
f_tp <- file.path(d$host, "total_populations.tif")
if (!file.exists(f_tp)) writeRaster(tmpl * 100, f_tp, datatype = "INT1U", NAflag = 255,
                                    gdal = "COMPRESS=DEFLATE")
for (yr in sim_years) {
  f <- file.path(d$host, sprintf("all_hosts_%d.tif", yr))
  if (file.exists(f)) next
  cdl <- file.path(paths$cdl_dir, sprintf("%d_30m_cdls", yr), sprintf("%d_30m_cdls.tif", yr))
  hosts <- make_host_rasters(cdl, tmpl, CEW_HOST_GROUPS[test$host_groups])
  writeRaster(hosts, file.path(d$host, sprintf("host_%d.tif", yr)), datatype = "INT1U",
              NAflag = 255, gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
  writeRaster(hosts[["all_hosts"]], f, datatype = "INT1U", NAflag = 255,
              gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
  message(elapsed(), " hosts ", yr, ": mean cover ",
          round(global(hosts, "mean", na.rm = TRUE)[[1]], 2)[names(hosts) == "all_hosts"], " %")
}
host_file <- function(yr) file.path(d$host, sprintf("all_hosts_%d.tif",
                                                    sim_years[which.min(abs(sim_years - yr))]))

# ---- 4. temperature coefficient from Daymet (window read from the NetCDF) -------
# Reads the 1 km window covering t1k in batches of days and averages each batch to
# the model grid, so the whole domain never sits in memory at 1 km. On a coarse
# grid, degree days are computed from cell-mean temperatures (a small bias from
# the non-linear thresholds; fine for a test).
read_daymet_grid <- function(var, yr, batch = 15) {
  nc <- nc_open(file.path(paths$daymet, var, sprintf("daymet_v4_daily_na_%s_%d.nc", var, yr)))
  on.exit(nc_close(nc))
  x <- ncvar_get(nc, "x"); y <- ncvar_get(nc, "y")
  e <- ext(t1k)
  ix <- which(x > e$xmin & x < e$xmax); iy <- which(y > e$ymin & y < e$ymax)
  stopifnot(length(ix) == ncol(t1k), length(iy) == nrow(t1k), all(diff(y[iy]) < 0))
  n_day <- nc$dim$time$len
  out <- lapply(split(seq_len(n_day), ceiling(seq_len(n_day) / batch)), function(b) {
    a <- ncvar_get(nc, var, start = c(min(ix), min(iy), min(b)),
                   count = c(length(ix), length(iy), length(b)), collapse_degen = FALSE)
    r <- rast(aperm(a, c(2, 1, 3)))         # [x, y, day] -> rows (north first), cols, layers
    ext(r) <- e; crs(r) <- crs(t1k)
    to_grid(r, "mean")
  })
  rast(out)
}
for (yr in sim_years) {
  f <- file.path(d$coef, sprintf("temp_coef_%d.tif", yr))
  if (file.exists(f)) next
  tmin <- read_daymet_grid("tmin", yr)
  tmax <- read_daymet_grid("tmax", yr)
  # Daymet has 365 days every year (31 Dec is dropped in leap years)
  dates <- as.Date(sprintf("%d-01-01", yr)) + 0:(nlyr(tmin) - 1)
  coef <- temperature_coefficient_raster(tmin, tmax, dates, week = pops_week(dates))
  coef <- mask(coef, tmpl)
  names(coef) <- sprintf("week_%02d", 1:52)
  writeRaster(coef, f, datatype = "FLT4S", gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
  wk <- global(coef, "mean", na.rm = TRUE)[[1]]
  message(elapsed(), " temp coef ", yr, ": ", nlyr(coef), " weeks, peak weekly mean ",
          round(max(wk), 2), " (week ", which.max(wk), ")")
}

# ---- 5. infected and starting rasters -------------------------------------------
n_obs <- data.frame()
for (yr in years) {
  f <- file.path(d$inf, sprintf("infected_%d.tif", yr))
  occ <- rast(file.path(d$occ, sprintf("cew_%d.tif", yr)))
  host <- rast(host_file(yr))
  if (!file.exists(f)) {
    inf <- infected_from_occurrence(occ, host, min_one = s$min_one_infected_if_caught)
    write_weekly_stack(function(i) inf[[i]], 52, names(occ), f)
  }
  inf <- rast(f)
  n_obs <- rbind(n_obs, data.frame(
    year = yr, observed_cell_weeks = n_observations(inf),
    infested_cell_weeks = sum(global(inf > 0, "sum", na.rm = TRUE)[[1]], na.rm = TRUE),
    lost_catches = sum(global(occ > 0 & inf == 0, "sum", na.rm = TRUE)[[1]], na.rm = TRUE)))
}
write.csv(n_obs, file.path(d$inf, "n_observations.csv"), row.names = FALSE)
print(n_obs)
start_file <- function(yr) file.path(d$inf, sprintf("start_%d_previous_fall.tif", yr))
for (yr in sim_years) {
  src <- zone_source_cells(paths$traps, tmpl, s$start_zones, years = yr - 1)
  st <- starting_infection(rast(file.path(d$inf, sprintf("infected_%d.tif", yr - 1))),
                           s$start_weeks_fall, tmpl, NULL, src, host = rast(host_file(yr)))
  writeRaster(st, start_file(yr), datatype = "INT1U", NAflag = 255,
              gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
  message("start ", yr, ": ", global(st > 0, "sum", na.rm = TRUE)[[1]], " cells, ",
          global(st, "sum", na.rm = TRUE)[[1]], " infested host units")
}
tables <- write_host_tables(d_in, s$mortality_rate, s$mortality_time_lag)
input_files <- function(yr) list(
  start = start_file(yr), host = host_file(yr), total_pop = f_tp,
  temp_coef = file.path(d$coef, sprintf("temp_coef_%d.tif", yr)), mask = f_tmpl,
  infected = file.path(d$inf, sprintf("infected_%d.tif", yr)),
  pest_host = tables[["pest_host"]], competency = tables[["competency"]])
message(elapsed(), " inputs done")
if (inputs_only) quit(save = "no")

suppressPackageStartupMessages(library(PoPS))
source("R/fn_rpops_patches.R"); patch_rpops_calibration(); patch_rpops_calibration_ranges(); patch_rpops_prior_files()

# ---- 6. calibrate cal_year (uninformative prior) --------------------------------
res_file <- file.path(d$cal, "calibration_result.rds")
if (!file.exists(res_file)) {
  prior <- write_param_files(s$initial_means, NULL, d$cal, "prior")
  f <- input_files(test$cal_year)
  f$prior_means <- prior[["means"]]; f$prior_cov <- prior[["cov"]]
  cfg <- pops_config(test$cal_year, "calibrate", f, d$cal, root, s,
                     n_obs = n_obs$observed_cell_weeks[n_obs$year == test$cal_year])
  config <- configuration(write_pops_yaml(cfg, file.path(d$cal, "config_calibrate.yaml")))
  if (!is.null(config$failure)) stop("calibration config: ", config$failure)
  config <- copy_safe_host_pools(config)   # see R/fn_rpops_patches.R (4)
  config$keep_proposed_parameters <- TRUE   # see R/fn_rpops_patches.R
  config$cew_ranges <- s$calibration_ranges       # see R/fn_rpops_patches.R
  rds <- file.path(d$cal, "config.rds"); saveRDS(config, rds)
  message(elapsed(), " calibrating ", test$cal_year, " (ABC ", s$generation_size, " x ",
          s$number_of_generations, ")")
  res <- calibrate(rds)
  if (is.character(res)) stop("calibration: ", res)
  names(res$posterior_means) <- PARAM_NAMES
  saveRDS(res, res_file)
}
res <- readRDS(res_file)
message(elapsed(), " posterior means:")
print(round(res$posterior_means, 4))

# ---- 7. forecast and validate val_year ------------------------------------------
pf <- write_param_files(res$posterior_means, as.matrix(res$posterior_cov_matrix), d$val,
                         sprintf("params_from_%d", test$cal_year))
f <- input_files(test$val_year)
f$param_means <- pf[["means"]]; f$param_cov <- pf[["cov"]]
cfg <- pops_config(test$val_year, "validate", f, d$val, root, s)
config <- configuration(write_pops_yaml(cfg, file.path(d$val, "config_validate.yaml")))
if (!is.null(config$failure)) stop("validation config: ", config$failure)
config <- copy_safe_host_pools(config)   # see R/fn_rpops_patches.R (4)
rds <- file.path(d$val, "config.rds"); saveRDS(config, rds)
message(elapsed(), " forecasting ", test$val_year, " (", s$validation_iterations, " runs)")
pops_simulate(rds)
fc <- summarise_weekly_runs(config$output_path, d$val, test$val_year, rast(f$host), tmpl,
                            levels = s$forecast_levels, keep_raw = s$keep_raw_runs)
m <- validate(rds)
cleanup_ensembles(config$output_path)
m$week <- seq_len(nrow(m))
write.csv(m, file.path(d$val, "validation_by_week.csv"), row.names = FALSE)
message(elapsed(), " validation done")

# ---- 8. forecast skill by overwintering zone ------------------------------------
# Presence = at least one infested host unit. At each observed trap cell-week:
# predicted probability from prob_<year>.tif vs observed presence.
obs  <- rast(f$infected)
prob <- rast(fc[["prob"]])
south <- zone_source_cells(paths$traps, tmpl, 2, years = test$val_year)
other <- setdiff(zone_source_cells(paths$traps, tmpl, 0:1, years = test$val_year), south)
mcc <- function(tp, tn, fp, fn) {
  tp <- as.numeric(tp); tn <- as.numeric(tn); fp <- as.numeric(fp); fn <- as.numeric(fn)  # no int overflow
  den <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  if (den == 0) NA_real_ else (tp * tn - fp * fn) / den
}
zone_rows <- rbindlist(lapply(1:52, function(j) {
  o <- values(obs[[j]])[, 1]; p <- values(prob[[j]])[, 1] / 100
  r <- rbindlist(lapply(list(southern = south, non_southern = other), function(cl) {
    cl <- cl[!is.na(o[cl])]
    if (!length(cl)) return(NULL)
    y <- o[cl] > 0; pr <- p[cl]; yhat <- pr >= 0.5
    data.table(n = length(cl), observed = sum(y), mean_prob = mean(pr),
               brier = mean((pr - y)^2), tp = sum(y & yhat), tn = sum(!y & !yhat),
               fp = sum(!y & yhat), fn = sum(y & !yhat))
  }), idcol = "zone")
  if (!nrow(r)) return(NULL)
  r[, week := j]
}))
fwrite(zone_rows, file.path(d$val, "validation_by_zone_week.csv"))
zs <- zone_rows[, .(cell_weeks = sum(n), observed_present = round(sum(observed) / sum(n), 2),
                    mean_prob = round(weighted.mean(mean_prob, n), 2),
                    brier = round(weighted.mean(brier, n), 3),
                    brier_climatology = round({ q <- sum(observed) / sum(n); q * (1 - q) }, 3),
                    accuracy = round((sum(tp) + sum(tn)) / sum(n), 2),
                    mcc = round(mcc(sum(tp), sum(tn), sum(fp), sum(fn)), 2)), by = zone]
fwrite(zs, file.path(d$val, "validation_by_zone.csv"))
message(elapsed(), " forecast skill by zone (", test$val_year, ", presence, prob >= 50 %):")
print(zs)

# ---- 9. maps -----------------------------------------------------------------
png(file.path(d$val, sprintf("forecast_maps_%d.png", test$val_year)), width = 1500,
    height = 1000, res = 130)
op <- par(mfrow = c(2, 3), mar = c(1, 1, 2.5, 4))
xy <- xyFromCell(tmpl, c(south, other))
for (j in c(18, 22, 26, 30, 34, 38)) {
  plot(prob[[j]], type = "continuous", range = c(0, 100), axes = FALSE, col = hcl.colors(50, "YlOrRd", rev = TRUE),
       main = sprintf("%d week %d: %% of runs infested", test$val_year, j))
  o <- values(obs[[j]])[c(south, other), 1]; k <- !is.na(o)
  points(xy[k, , drop = FALSE], pch = c(rep(24, length(south)), rep(21, length(other)))[k],
         bg = ifelse(o[k] > 0, "black", "white"), cex = 1.1)
}
par(op); dev.off()
message(elapsed(), " done. Outputs in ", d$val,
        "\n  maps: triangles = southern traps, circles = non-southern; filled = moths caught")
