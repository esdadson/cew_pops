# Build the per-year PoPS comparison and starting rasters from occurrence + host.
#
# PoPS counts infested host units, which must be <= host units in every cell.
# Hosts are percent cover (0-100) and occurrence is 0-100 (70 moths/week = 100), so
#   infected = round(host * occurrence / 100)
# and infected / host * 100 is the percent of host infested.
# NA (no trap that week) stays NA; rpops treats NA reference cells as "not
# sampled" and leaves them out of the confusion-matrix metrics.

#' Infested host units from occurrence and host rasters (layer by layer)
#'
#' @param min_one if TRUE, a cell-week with moths caught (occurrence > 0) and any
#'   host keeps at least 1 infested unit. Otherwise round() turns small host x
#'   small occurrence into 0, i.e. a catch counts as an absence (15-20 % of
#'   catches in the small-area test).
infected_from_occurrence <- function(occ, host, min_one = FALSE) {
  out <- round(occ * host / 100)
  if (min_one) {
    bump <- occ > 0 & host > 0 & out == 0          # NA where there was no trap
    out <- out + terra::ifel(is.na(bump), 0, bump)  # NA + 0 stays NA
  }
  names(out) <- names(occ)
  out
}

#' Starting infestation for a simulation year
#'
#' @param infected multi-layer infected raster (52 weeks) for the relevant year.
#' @param weeks which weekly layers to use.
#' @param max_lat optional: set cells north of this latitude to 0 (crude
#'   overwintering limit; superseded by `source_cells`).
#' @param source_cells optional: cell numbers allowed to seed the start (e.g.
#'   southern-zone trap cells from `zone_source_cells()`); all others set to 0.
#' @return single layer: max infested host units over those weeks, 0 elsewhere
#'   inside the domain.
starting_infection <- function(infected, weeks, template, max_lat = NULL,
                               source_cells = NULL, host = NULL,
                               combine = c("max", "sum")) {
  # combine: "max" takes each cell's largest weekly value, "sum" adds the weeks up
  combine <- match.arg(combine)
  s <- suppressWarnings(terra::app(infected[[weeks]], combine, na.rm = TRUE))
  s <- terra::ifel(is.na(s) | !is.finite(s), 0, s)
  # `host`: host layer of the simulated year. A previous-fall start comes from
  # last year's host map, so a cell can start with more infested units than it
  # has hosts this year; pops-core mortality then fails ("Mortality[i] is
  # higher than current number of total hosts"). Cap the start at the host.
  if (!is.null(host)) {
    h <- terra::ifel(is.na(host), 0, host)
    s <- terra::ifel(s > h, h, s)
  }
  if (!is.null(source_cells)) {
    cl <- terra::cells(s, 1:255)[[1]]
    drop <- setdiff(cl, source_cells)
    if (length(drop)) s[drop] <- 0
  }
  if (!is.null(max_lat)) {
    cl <- terra::cells(s, 1:255)[[1]]           # cells with a starting infestation
    if (length(cl)) {
      ll <- terra::project(terra::xyFromCell(s, cl), terra::crs(s), "EPSG:4326")
      s[cl[ll[, 2] > max_lat]] <- 0
    }
  }
  terra::mask(s, template)
}

#' Template cells holding traps in the given overwintering zones
#'
#' Lawton et al. (2022) assign each trap record a zone (`zone_30y`: 2 = southern
#' range, 1 = transitional, 0 = northern limits). The southern range is the
#' source population for the rest, so only its trap cells seed the starting
#' infestation. The zone can change from year to year at the same trap (147
#' locations, 60 of them moving in or out of zone 2), so `years` picks which
#' years' records count: use the year of the catches that seed the start.
#' A cell with records in more than one zone counts if any record is in `zones`.
zone_source_cells <- function(traps_csv, template, zones = 2, years = NULL) {
  d <- data.table::fread(traps_csv, select = c("longitude", "latitude", "date", "zone_30y"))
  # calendar year of the record date, as in 01_prep_traps.R
  d[, yr := as.integer(substr(date, 1, 4))]
  if (!is.null(years)) d <- d[yr %in% years]
  d <- unique(d[zone_30y %in% zones, .(longitude, latitude)])
  if (!nrow(d)) return(integer(0))
  xy <- terra::project(as.matrix(d), "EPSG:4326", terra::crs(template))
  cl <- terra::cellFromXY(template, xy)
  sort(unique(cl[!is.na(cl)]))
}

#' Number of observed cell-weeks (non-NA) in a reference raster
n_observations <- function(infected) {
  sum(terra::global(!is.na(infected), "sum")[[1]])
}
