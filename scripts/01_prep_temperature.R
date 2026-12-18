# Daymet daily Tmin/Tmax (1 km) -> weekly temperature coefficient on the 1 km grid
#
# coefficient/temp_coef_<year>.tif: 52 layers (PoPS weeks, 1 Jan start; the last
# 1-2 days of the year fold into week 52, R/fn_grid.R pops_week), each
#   sum of daily degree-days over the week / (days * (t_high - t_low))
# with the MOTHZV-2 thresholds 12.6 / 33.3 C, single sine, intermediate cutoff
# (R/fn_temperature_coefficient.R). Degree-days are computed from each 1 km cell's
# own temperatures. 01_prep_infected.R trims the run weeks and rescales them.
#
# The template is Daymet's own 1 km Lambert grid cut to the domain, so the NetCDF
# window is read directly, one week at a time (~1 GB in memory per week).
# About 5,300 domain cells have no Daymet weather (coast and lake edges, 2009);
# they get coefficient 0, because rpops cannot take missing values inside the domain.
#
# Usage: Rscript scripts/01_prep_temperature.R 2012        one year (Hazel array task)
#        Rscript scripts/01_prep_temperature.R             2008-2021

suppressPackageStartupMessages({ library(terra); library(ncdf4) })
source("config/paths.R"); source("R/fn_grid.R"); source("R/fn_temperature_coefficient.R")
args <- commandArgs(trailingOnly = TRUE)
years <- if (length(args)) as.integer(args) else 2008:2021
# Hazel AUP: no analysis on login nodes. On Linux, refuse to run outside a Slurm job.
if (Sys.info()[["sysname"]] == "Linux" && !nzchar(Sys.getenv("SLURM_JOB_ID")))
  stop("Run this through sbatch (scripts/hpc/submit_full.sh), never on a Hazel login node.")
terraOptions(progress = 0)

tmpl <- rast(paths$template)
dir.create(paths$coefficient, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
elapsed <- function() sprintf("[%5.1f min]", as.numeric(difftime(Sys.time(), t0, units = "mins")))

#' Open one Daymet year and find the template window
daymet_window <- function(var, yr) {
  nc <- nc_open(file.path(paths$daymet, var, sprintf("daymet_v4_daily_na_%s_%d.nc", var, yr)))
  x <- ncvar_get(nc, "x"); y <- ncvar_get(nc, "y")
  e <- ext(tmpl)
  ix <- which(x > e$xmin & x < e$xmax); iy <- which(y > e$ymin & y < e$ymax)
  if (length(ix) != ncol(tmpl) || length(iy) != nrow(tmpl) || any(diff(y[iy]) >= 0))
    stop("Daymet ", var, " ", yr, ": window does not match the template grid")
  list(nc = nc, ix = ix, iy = iy, n_day = nc$dim$time$len)
}
#' Days `d` of the window as a matrix: rows = cells in template order, cols = days
read_days <- function(w, var, d) {
  a <- ncvar_get(w$nc, var, start = c(min(w$ix), min(w$iy), min(d)),
                 count = c(length(w$ix), length(w$iy), length(d)), collapse_degen = FALSE)
  # [x, y, day] -> cell order of a terra raster (row by row from the north, x fastest)
  matrix(a, ncol = length(d))
}

for (yr in years) {
  f <- file.path(paths$coefficient, sprintf("temp_coef_%d.tif", yr))
  if (file.exists(f)) { message(yr, ": exists, skipping"); next }
  wn <- daymet_window("tmin", yr); wx <- daymet_window("tmax", yr)
  stopifnot(wn$n_day == wx$n_day)
  # Daymet has 365 days every year (31 Dec is dropped in leap years)
  dates <- as.Date(sprintf("%d-01-01", yr)) + 0:(wn$n_day - 1)
  wk <- pops_week(dates)
  inside <- !is.na(values(tmpl)[, 1])
  write_weekly_stack(function(w) {
    d <- which(wk == w)
    tn <- read_days(wn, "tmin", d)[inside, , drop = FALSE]
    tx <- read_days(wx, "tmax", d)[inside, , drop = FALSE]
    dd <- matrix(degree_days(as.vector(tn), as.vector(tx)), ncol = length(d))
    out <- rast(tmpl); v <- rep(NA_real_, ncell(tmpl))
    co <- pmin(1, rowSums(dd) / (length(d) * (CEW_T_HIGH - CEW_T_LOW)))
    co[is.na(co)] <- 0          # domain cells without Daymet weather (coast, lake edges)
    v[inside] <- co
    values(out) <- v
    if (w %% 13 == 0) message(elapsed(), " ", yr, " week ", w)
    out
  }, 52, sprintf("week_%02d", 1:52), f, datatype = "FLT4S", NAflag = NA)
  nc_close(wn$nc); nc_close(wx$nc)
  co <- rast(f); m <- global(co, "mean", na.rm = TRUE)[[1]]
  message(elapsed(), " temp coef ", yr, ": peak weekly mean ", round(max(m), 2),
          " (week ", which.max(m), ")")
}
