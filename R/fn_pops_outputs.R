# Weekly forecast rasters from the stochastic PoPS runs of one simulated year.
#
# rpops 3.0's create_summary_stats_and_stacks() writes no probability raster, and
# it writes one uncompressed float file per output step holding every run
# (~2.6 GB per week at 1 km over the eastern US, ~137 GB per year). Its file
# names are also unpadded (pops_ensemble_ts_1, _10, _11, ..., _2), and
# validate() pairs them with reference layers in list.files() order, so with 52
# weeks it compares simulated week 10 with observed week 2.
#
# summarise_weekly_runs() replaces it:
#   1. reads each pops_output_<i>.rds once and keeps only the infected maps
#      (compressed 8-bit GeoTIFF per run, 52 layers);
#   2. per week, writes pops_ensemble_ts_<ww>.tif (zero-padded, so validate()
#      pairs weeks correctly; compressed 8-bit) and summarises across runs;
#   3. writes 52-layer forecast rasters for the year:
#        prob_<year>.tif          % of runs with >= 1 infested host unit (0-100)
#        prob_occ<L>_<year>.tif   % of runs with predicted occurrence >= L
#                                 (occurrence = infected / host * 100, the same
#                                 scale as cew_<year>.tif; L = 100 is >= 70
#                                 moths/week)
#        mean_occ_<year>.tif      mean predicted occurrence across runs (0-100)
# NA = outside the model domain.

#' Numeric-order list of rpops run files in a folder
run_files <- function(dir) {
  f <- list.files(dir, pattern = "pops_output_\\d+\\.rds$", full.names = TRUE)
  f[order(as.integer(sub(".*pops_output_(\\d+)\\.rds$", "\\1", f)))]
}

#' Rasterise one rpops matrix (rows x cols, as made by terra::as.matrix(wide = TRUE))
matrix_to_rast <- function(m, template) {
  terra::setValues(terra::rast(template), as.vector(t(m)))
}

#' Summarise the weekly outputs of a set of rpops runs
#'
#' @param run_dir folder with pops_output_<i>.rds (rpops output_path).
#' @param out_dir where the forecast rasters go.
#' @param year label for file names.
#' @param host host raster (percent cover, 0-100) used in the simulation.
#' @param template domain raster (NA outside the domain).
#' @param levels occurrence levels for exceedance probabilities.
#' @param keep_raw keep the pops_output_<i>.rds files (each holds all host
#'   states for every week of one run; large).
#' @return paths of the written forecast rasters, invisibly. The ensemble files
#'   pops_ensemble_ts_<ww>.tif stay in run_dir for validate(); remove them with
#'   cleanup_ensembles() afterwards.
summarise_weekly_runs <- function(run_dir, out_dir, year, host, template,
                                  levels = 100, keep_raw = FALSE) {
  rf <- run_files(run_dir)
  if (!length(rf)) stop("no pops_output_<i>.rds files in ", run_dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. one compressed 8-bit stack of infected maps per run
  run_tifs <- file.path(run_dir, sprintf("run_infected_%03d.tif", seq_along(rf)))
  n_weeks <- NA_integer_
  for (i in seq_along(rf)) {
    inf <- readRDS(rf[i])$host_pools[[1]]$infected
    if (is.na(n_weeks)) n_weeks <- length(inf)
    if (length(inf) != n_weeks) stop(rf[i], ": ", length(inf), " outputs, expected ", n_weeks)
    write_weekly_stack(function(j) matrix_to_rast(inf[[j]], template), n_weeks,
                       sprintf("week_%02d", seq_len(n_weeks)), run_tifs[i])
    rm(inf); gc(verbose = FALSE)
  }
  if (!keep_raw) unlink(rf)

  # 2. per-week ensembles (one layer per run) for validate()
  ens <- file.path(run_dir, sprintf("pops_ensemble_ts_%02d.tif", seq_len(n_weeks)))
  for (j in seq_len(n_weeks)) {
    e <- terra::rast(lapply(run_tifs, function(f) terra::rast(f, lyrs = j)))
    names(e) <- sprintf("run_%03d", seq_along(run_tifs))
    terra::writeRaster(e, ens[j], datatype = "INT1U", NAflag = 255,
                       gdal = c("COMPRESS=DEFLATE", "TILED=YES"), overwrite = TRUE)
  }
  unlink(run_tifs)

  # 3. forecast rasters
  in_domain <- !is.na(template)
  has_host  <- host > 0
  pct_runs  <- function(x) terra::mask(round(100 * terra::mean(x)), template)
  wk <- sprintf("week_%02d", seq_len(n_weeks))
  out <- c(prob = file.path(out_dir, sprintf("prob_%d.tif", year)),
           mean_occ = file.path(out_dir, sprintf("mean_occ_%d.tif", year)))

  write_weekly_stack(function(j) pct_runs(terra::rast(ens[j]) > 0), n_weeks, wk, out[["prob"]])
  write_weekly_stack(function(j) {
    m <- terra::mean(terra::rast(ens[j]))
    occ <- terra::ifel(has_host, terra::clamp(round(100 * m / host), upper = 100), 0)
    terra::mask(occ, template)
  }, n_weeks, wk, out[["mean_occ"]])
  for (L in levels) {
    f <- file.path(out_dir, sprintf("prob_occ%d_%d.tif", L, year))
    # occurrence >= L  <=>  infected >= L / 100 * host (cells with host only)
    write_weekly_stack(function(j) pct_runs(has_host & (100 * terra::rast(ens[j]) >= L * host)),
                       n_weeks, wk, f)
    out[[sprintf("prob_occ%d", L)]] <- f
  }
  invisible(out)
}

#' Remove the per-week ensemble files once validate() has used them
cleanup_ensembles <- function(run_dir) {
  unlink(list.files(run_dir, pattern = "^pops_ensemble_ts_\\d+\\.tif$", full.names = TRUE))
}
