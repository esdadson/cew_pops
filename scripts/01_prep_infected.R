# Occurrence (cew_<year>.tif) + host (all_hosts_<year>.tif) -> PoPS inputs per year:
#   infected/infected_<year>.tif   52 weekly layers of infested host units (NA = no trap)
#   infected/start_<year>_<method>.tif   starting infestation
#   infected/n_observations.csv    observed cell-weeks per year (rpops number_of_observations)
# Needs 01_prep_traps.R and 01_prep_hosts.R to have run.

suppressPackageStartupMessages(library(terra))
source("config/paths.R"); source("config/pops_settings.R")
source("R/fn_grid.R"); source("R/fn_pops_inputs.R")

s <- pops_settings
years <- sort(unique(c(s$cal_years, s$cal_years + 1)))
if (s$start_method == "previous_fall") years <- sort(unique(c(min(years) - 1, years)))
host_years <- as.integer(sub("all_hosts_(\\d{4})\\.tif", "\\1",
                  list.files(paths$host, "^all_hosts_\\d{4}\\.tif$")))
inf_dir <- file.path(paths$out, "pops_inputs", "infected")
dir.create(inf_dir, recursive = TRUE, showWarnings = FALSE)
tmpl <- rast(paths$template)

infected_file <- function(yr) file.path(inf_dir, sprintf("infected_%d.tif", yr))

n_obs <- data.frame()
for (yr in years) {
  occ  <- rast(file.path(paths$occurrence, sprintf("cew_%d.tif", yr)))
  # closest available host year (CDL starts in 2008, so 2007 uses 2008)
  hy <- host_years[which.min(abs(host_years - yr))]
  host <- rast(file.path(paths$host, sprintf("all_hosts_%d.tif", hy)))
  inf  <- infected_from_occurrence(occ, host, min_one = s$min_one_infected_if_caught)
  write_weekly_stack(function(i) inf[[i]], 52, names(occ), infected_file(yr))
  n_obs <- rbind(n_obs, data.frame(
    year = yr, observed_cell_weeks = n_observations(inf),
    infested_cell_weeks = sum(global(inf > 0, "sum", na.rm = TRUE)[[1]], na.rm = TRUE),
    # trap cell-weeks with moths caught but 0 infested units (little or no host in the cell)
    lost_catches = sum(global(occ > 0 & inf == 0, "sum", na.rm = TRUE)[[1]], na.rm = TRUE)))
  message(yr, ": ", tail(n_obs$observed_cell_weeks, 1), " observed cell-weeks")
}
write.csv(n_obs, file.path(inf_dir, "n_observations.csv"), row.names = FALSE)

# starting infestation: only cells with traps in the source zones (southern range)
# (zone as recorded in the year of the seeding catches; zones vary by year)
for (yr in intersect(years, c(s$cal_years, s$cal_years + 1))) {
  seed_year <- if (s$start_method == "previous_fall") yr - 1 else yr
  src <- if (is.null(s$start_zones)) NULL else
    zone_source_cells(paths$traps, tmpl, s$start_zones, years = seed_year)
  host_yr <- rast(file.path(paths$host, sprintf("all_hosts_%d.tif",
                                                host_years[which.min(abs(host_years - yr))])))
  st <- switch(s$start_method,
    early_season  = starting_infection(rast(infected_file(yr)), s$start_weeks_early, tmpl,
                                       s$start_max_lat, src, host = host_yr),
    previous_fall = if (file.exists(infected_file(yr - 1)))
      starting_infection(rast(infected_file(yr - 1)), s$start_weeks_fall, tmpl,
                         s$start_max_lat, src, host = host_yr))
  if (is.null(st)) { message("no start for ", yr); next }
  message("start ", yr, ": ", global(st > 0, "sum", na.rm = TRUE)[[1]], " source cells")
  writeRaster(st, file.path(inf_dir, sprintf("start_%d_%s.tif", yr, s$start_method)),
              datatype = "INT1U", NAflag = 255, gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
}
