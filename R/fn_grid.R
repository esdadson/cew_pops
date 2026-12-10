# Model grid: Daymet's 1 km Lambert Conformal Conic grid, cropped to the
# eastern United States (CONUS east of the 100th meridian).
# Using the Daymet grid itself means temperature coefficients need no resampling.

#' Build the eastern-US 1 km template from a Daymet NetCDF header
#'
#' @param daymet_nc any Daymet v4 daily NetCDF (only the grid is read).
#' @param west_lon western boundary (degrees). 100th meridian by default.
#' @return SpatRaster, 1 inside the domain, NA outside.
make_template <- function(daymet_nc, west_lon = -100) {
  stopifnot(requireNamespace("terra", quietly = TRUE),
            requireNamespace("sf", quietly = TRUE),
            requireNamespace("maps", quietly = TRUE))
  dm <- terra::rast(daymet_nc)[[1]]
  # CONUS outline (maps package), clipped at west_lon
  us <- terra::vect(sf::st_as_sf(maps::map("usa", fill = TRUE, plot = FALSE)))
  terra::crs(us) <- "EPSG:4326"
  us <- terra::makeValid(us)
  dom <- terra::crop(us, terra::ext(west_lon, -60, 20, 52))
  dom <- terra::aggregate(dom)
  dom <- terra::project(dom, terra::crs(dm))
  tmpl <- terra::crop(terra::rast(dm), dom, snap = "out")   # geometry only, no data read
  tmpl <- terra::rasterize(dom, tmpl, field = 1, background = NA)
  names(tmpl) <- "domain"
  tmpl
}

#' PoPS weekly time step (1-52) for a date, with weeks starting on 1 January.
#' Days 365-366 (the last 1-2 days of the year) are folded into week 52.
pops_week <- function(date) {
  wk <- (as.integer(format(as.Date(date), "%j")) - 1L) %/% 7L + 1L
  pmin(wk, 52L)
}

#' Write a multi-layer GeoTIFF one layer at a time (keeps memory low)
#'
#' @param make_layer function(i) returning a single-layer SpatRaster for layer i.
#' @param n number of layers (e.g. 52 weeks).
#' @param layer_names names for the layers.
write_weekly_stack <- function(make_layer, n, layer_names, filename,
                               datatype = "INT1U", NAflag = 255) {
  tmp <- vapply(seq_len(n), function(i) {
    f <- tempfile(fileext = ".tif")
    terra::writeRaster(make_layer(i), f, datatype = datatype, NAflag = NAflag,
                       gdal = "COMPRESS=DEFLATE")
    f
  }, character(1))
  s <- terra::rast(tmp)
  names(s) <- layer_names
  terra::writeRaster(s, filename, datatype = datatype, NAflag = NAflag,
                     gdal = c("COMPRESS=DEFLATE", "TILED=YES"), overwrite = TRUE)
  unlink(tmp)
  invisible(filename)
}
