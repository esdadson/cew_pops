# Cropland Data Layer (30 m) -> percent host cover on the 1 km model grid.

# CDL codes (checked against the 2023 CDL attribute table). Double crops count
# toward both crops (e.g. 241 Corn/Soybeans is corn and soybean).
CEW_HOST_GROUPS <- list(
  corn    = c(1, 12, 13, 225, 226, 228, 237, 241),
  cotton  = c(2, 232, 238, 239),
  sorghum = c(4, 234, 235, 236),
  soybean = c(5, 26, 239, 240, 241, 254),
  peanut  = c(10),
  tomato  = c(54)
)
CEW_HOST_GROUPS$all_hosts <- sort(unique(unlist(CEW_HOST_GROUPS)))

#' Share of cell (0-1) -> integer percent host, 0 below `min_cover_pct`
#'
#' Rounding every trace of host up to 1 % roughly doubled corn area in a test
#' window, because scattered single CDL pixels (often misclassified) were
#' inflated, so cells under `min_cover_pct` count as non-host.
to_percent_host <- function(frac, min_cover_pct = 0.5) {
  pct <- frac * 100
  terra::ifel(pct < min_cover_pct, 0, terra::ifel(pct < 1, 1, round(pct)))
}

#' Host rasters for one CDL year on the model grid
#'
#' @param cdl_file path to the 30 m CDL GeoTIFF.
#' @param tmpl model grid (NA outside the domain); only its extent is read from
#'   the CDL.
#' @return SpatRaster, one layer per host group (0-100, NA outside the domain).
make_host_rasters <- function(cdl_file, tmpl, groups = CEW_HOST_GROUPS,
                              min_cover_pct = 0.5) {
  cdl <- terra::rast(cdl_file)
  # crop the CDL to the grid (in the CDL's Albers projection) before any work
  dom <- terra::project(terra::as.polygons(terra::ext(tmpl), crs = terra::crs(tmpl)),
                        terra::crs(cdl))
  cdl <- terra::crop(cdl, dom)
  valid <- cdl != 0   # 0 = CDL background (outside CONUS)
  out <- lapply(names(groups), function(g) {
    is_host <- terra::ifel(valid, cdl %in% groups[[g]], NA)
    # 30 m -> 300 m mean (share of host), then area-weighted average onto the 1 km grid
    f300 <- terra::aggregate(is_host, fact = 10, fun = "mean", na.rm = TRUE)
    f1k  <- terra::project(f300, tmpl, method = "average")
    f1k  <- terra::ifel(is.na(f1k), 0, f1k)
    terra::mask(to_percent_host(f1k, min_cover_pct), tmpl)
  })
  hosts <- terra::rast(out)
  names(hosts) <- names(groups)
  hosts
}
