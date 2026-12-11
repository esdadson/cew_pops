# Cropland Data Layer (30 m) -> yearly host rasters on the 1 km model grid
#
# host_<year>.tif, one layer per host group plus `all_hosts`:
#   0       no host crop in the cell
#   1-100   percent of the 1 km cell covered by the host (cover < min_cover_pct = 0)
#   NA      outside the domain
# total_populations.tif: 100 inside the domain (hosts are percent of the cell),
# so PoPS's S/N is "share of the cell that is susceptible host".
#
# Heavy: a CONUS CDL year is ~15 billion pixels. Run the full years on Hazel;
# set `test_window` to try a small area locally.

suppressPackageStartupMessages({ library(terra) })
source("config/paths.R")
source("R/fn_grid.R"); source("R/fn_hosts.R")

# Usage:  Rscript scripts/01_prep_hosts.R          all years, full domain
#         Rscript scripts/01_prep_hosts.R test     one year, 60 km box near Raleigh, temp folder
args <- commandArgs(trailingOnly = TRUE)
years <- 2008:2021
test_window <- NULL   # c(xmin, xmax, ymin, ymax) in EPSG:5070 metres
if ("test" %in% args) {
  years <- 2015
  ctr <- crds(project(vect(cbind(-78.64, 35.78), crs = "EPSG:4326"), "EPSG:5070"))
  test_window <- c(ctr[1] - 30000, ctr[1] + 30000, ctr[2] - 30000, ctr[2] + 30000)
}
terraOptions(memfrac = 0.6, progress = 0)

min_cover_pct <- 0.5   # cells with less host cover count as non-host (R/fn_hosts.R)

dir.create(paths$host, recursive = TRUE, showWarnings = FALSE)
tmpl <- rast(paths$template)
if (!is.null(test_window)) {
  win <- project(as.polygons(ext(test_window), crs = "EPSG:5070"), crs(tmpl))
  tmpl <- crop(tmpl, win)
  paths$host <- "test_output/host"   # never overwrite real outputs with a test (git-ignored)
  dir.create(paths$host, recursive = TRUE, showWarnings = FALSE)
}

# total populations: 100 inside the domain
tp <- tmpl * 100
writeRaster(tp, file.path(paths$host, "total_populations.tif"), datatype = "INT1U",
            NAflag = 255, gdal = "COMPRESS=DEFLATE", overwrite = TRUE)

for (yr in years) {
  f_cdl <- file.path(paths$cdl_dir, sprintf("%d_30m_cdls", yr), sprintf("%d_30m_cdls.tif", yr))
  if (!file.exists(f_cdl)) { message("missing CDL for ", yr); next }
  # the test window is given in the CDL's Albers projection; tmpl is already cropped to it
  hosts <- make_host_rasters(f_cdl, tmpl, CEW_HOST_GROUPS, min_cover_pct)
  f <- file.path(paths$host, sprintf("host_%d.tif", yr))
  writeRaster(hosts, f, datatype = "INT1U", NAflag = 255,
              gdal = c("COMPRESS=DEFLATE", "TILED=YES"), overwrite = TRUE)
  # single-layer copy of all hosts combined: the host file PoPS reads (single-host setup)
  writeRaster(hosts[["all_hosts"]], file.path(paths$host, sprintf("all_hosts_%d.tif", yr)),
              datatype = "INT1U", NAflag = 255, gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
  message(yr, " -> ", basename(f), ", all_hosts_", yr, ".tif")
}
