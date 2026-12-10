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
source("R/fn_grid.R")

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

# CDL codes (checked against the 2023 CDL attribute table). Double crops count
# toward both crops (e.g. 241 Corn/Soybeans is corn and soybean).
host_groups <- list(
  corn    = c(1, 12, 13, 225, 226, 228, 237, 241),
  cotton  = c(2, 232, 238, 239),
  sorghum = c(4, 234, 235, 236),
  soybean = c(5, 26, 239, 240, 241, 254),
  peanut  = c(10),
  tomato  = c(54)
)
host_groups$all_hosts <- sort(unique(unlist(host_groups)))

# Cells with less than min_cover_pct host cover count as non-host (0). Rounding
# every trace of host up to 1 % roughly doubled corn area in a test window,
# because scattered single CDL pixels (often misclassified) were inflated.
min_cover_pct <- 0.5
to_percent_host <- function(frac) {
  # frac: share of the cell covered (0-1) -> integer percent, 0 below min_cover_pct
  pct <- frac * 100
  ifel(pct < min_cover_pct, 0, ifel(pct < 1, 1, round(pct)))
}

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
  cdl <- rast(f_cdl)
  # crop the CDL to the domain (in the CDL's Albers projection) before any work
  dom_albers <- project(as.polygons(ext(tmpl), crs = crs(tmpl)), crs(cdl))
  cdl <- crop(cdl, if (is.null(test_window)) dom_albers else ext(test_window))
  valid <- cdl != 0   # 0 = CDL background (outside CONUS)

  out <- lapply(names(host_groups), function(g) {
    is_host <- ifel(valid, cdl %in% host_groups[[g]], NA)
    # 30 m -> 300 m mean (share of host), then area-weighted average onto the 1 km grid
    f300 <- aggregate(is_host, fact = 10, fun = "mean", na.rm = TRUE)
    f1k  <- project(f300, tmpl, method = "average")
    f1k  <- ifel(is.na(f1k), 0, f1k)
    mask(to_percent_host(f1k), tmpl)
  })
  hosts <- rast(out); names(hosts) <- names(host_groups)
  f <- file.path(paths$host, sprintf("host_%d.tif", yr))
  writeRaster(hosts, f, datatype = "INT1U", NAflag = 255,
              gdal = c("COMPRESS=DEFLATE", "TILED=YES"), overwrite = TRUE)
  # single-layer copy of all hosts combined: the host file PoPS reads (single-host setup)
  writeRaster(hosts[["all_hosts"]], file.path(paths$host, sprintf("all_hosts_%d.tif", yr)),
              datatype = "INT1U", NAflag = 255, gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
  message(yr, " -> ", basename(f), ", all_hosts_", yr, ".tif")
}
