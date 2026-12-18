# File layout and input builders for the full 1 km runs (scripts/01_prep_infected.R,
# 02_calibrate.R, 03_validate.R), so all three agree on every file name.
#
# <corn_earworm>/pops_inputs/
#   cew_template_1km.tif             domain (1 inside, NA outside)
#   occurrence/cew_<yr>.tif          52 weekly trap layers (01_prep_traps.R)
#   host/all_hosts_<yr>.tif          percent host cover (01_prep_hosts.R)
#   host/total_populations.tif       100 inside the domain
#   coefficient/temp_coef_<yr>.tif   52 weekly temperature coefficients (01_prep_temperature.R)
#   infected/infected_<yr>.tif       52 weekly infested host units (01_prep_infected.R)
#   run/<tag>/                       inputs trimmed to the run weeks (01_prep_infected.R):
#     start_<yr>.tif                 starting infestation (week start_week)
#     temp_coef_<yr>.tif             run weeks, rescaled to temp_ref_dd
#     reference_<yr>_calibrate.tif   run weeks; NA outside score weeks and cal_zones
#     reference_<yr>_validate.tif    run weeks; NA outside score weeks
#     treatment_<yr>.tif             treated share of each cell (1 where host)
#     inputs_summary.csv             start size and scored cell-weeks per year
# <corn_earworm>/pops_outputs/<run_label>/
#   calibration/<yr>/, validation/<t>_to_<t+1>/

#' Tag naming the trimmed inputs, e.g. w20-41_s20-40_spring01-19sum_ref10
run_tag <- function(s) {
  sprintf("w%02d-%02d_s%02d-%02d_%s%02d-%02d%s_ref%g", s$start_week, s$end_week,
          min(s$score_weeks), max(s$score_weeks), s$start_method, min(s$spring_weeks),
          max(s$spring_weeks), s$spring_combine, s$temp_ref_dd)
}

full_dirs <- function(s) {
  i <- file.path(paths$out, "pops_inputs")
  list(inputs = i, host = paths$host, coef = paths$coefficient, occ = paths$occurrence,
       inf = file.path(i, "infected"), run = file.path(i, "run", run_tag(s)),
       out = file.path(paths$pops_out, s$run_label))
}

#' Input files of one simulated year (role "calibrate" or "validate")
full_files <- function(yr, role, s, tables) {
  d <- full_dirs(s)
  f <- list(
    start      = file.path(d$run, sprintf("start_%d.tif", yr)),
    host       = file.path(d$host, sprintf("all_hosts_%d.tif", yr)),
    total_pop  = file.path(d$host, "total_populations.tif"),
    temp_coef  = file.path(d$run, sprintf("temp_coef_%d.tif", yr)),
    mask       = paths$template,
    infected   = file.path(d$run, sprintf("reference_%d_%s.tif", yr, role)),
    pest_host  = tables[["pest_host"]],
    competency = tables[["competency"]])
  if (isTRUE(s$use_treatment)) f$treatment <- file.path(d$run, sprintf("treatment_%d.tif", yr))
  f
}

#' Trap cells by overwintering zone in one year (a cell counts in its highest zone)
zone_cells <- function(yr, tmpl) {
  z2 <- zone_source_cells(paths$traps, tmpl, 2, years = yr)
  z1 <- setdiff(zone_source_cells(paths$traps, tmpl, 1, years = yr), z2)
  z0 <- setdiff(zone_source_cells(paths$traps, tmpl, 0, years = yr), c(z1, z2))
  list(southern = z2, transitional = z1, northern = z0)
}

#' Build the trimmed inputs of one year; existing files are kept
#' @return one-row data.frame summarising the year
build_run_inputs <- function(yr, s, tmpl) {
  d <- full_dirs(s); dir.create(d$run, recursive = TRUE, showWarnings = FALSE)
  wk_run <- s$start_week:s$end_week
  f_inf <- file.path(d$inf, sprintf("infected_%d.tif", yr))
  f_host <- file.path(d$host, sprintf("all_hosts_%d.tif", yr))
  host <- terra::rast(f_host)
  f <- full_files(yr, "calibrate", s, list(pest_host = "", competency = ""))

  # starting infestation: southern trap cells, spring weeks, capped at host
  if (!file.exists(f$start)) {
    src <- zone_source_cells(paths$traps, tmpl, s$start_zones, years = yr)
    st <- starting_infection(terra::rast(f_inf), s$spring_weeks, tmpl, NULL, src,
                             host = host, combine = s$spring_combine)
    terra::writeRaster(st, f$start, datatype = "INT1U", NAflag = 255,
                       gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
  }

  # temperature coefficient: run weeks, DD / temp_ref_dd per day, capped at 1
  if (!file.exists(f$temp_coef)) {
    scale <- (CEW_T_HIGH - CEW_T_LOW) / s$temp_ref_dd
    co <- terra::rast(file.path(d$coef, sprintf("temp_coef_%d.tif", yr)))[[wk_run]]
    write_weekly_stack(function(j) terra::clamp(co[[j]] * scale, upper = 1, values = TRUE),
                       length(wk_run), sprintf("week_%02d", wk_run), f$temp_coef,
                       datatype = "FLT4S", NAflag = NA)
  }

  # reference rasters: run weeks; NA outside the score weeks; calibration keeps
  # only trap cells in cal_zones (rpops skips NA cells)
  inf <- terra::rast(f_inf)[[wk_run]]
  z <- zone_cells(yr, tmpl)
  for (role in c("calibrate", "validate")) {
    fr <- file.path(d$run, sprintf("reference_%d_%s.tif", yr, role))
    if (file.exists(fr)) next
    keep <- NULL
    if (role == "calibrate") {
      keep <- terra::rast(tmpl); terra::values(keep) <- NA
      keep[unlist(z[c("transitional", "northern")[c(1, 0) %in% s$cal_zones]])] <- 1
    }
    write_weekly_stack(function(j) {
      x <- inf[[j]]
      if (!(wk_run[j] %in% s$score_weeks)) x <- terra::init(x, NA)
      if (!is.null(keep)) x <- terra::mask(x, keep)
      x
    }, length(wk_run), sprintf("week_%02d", wk_run), fr)
  }

  # treatment: the whole of every cell with host (efficacy is applied by rpops)
  if (isTRUE(s$use_treatment) && !file.exists(f$treatment)) {
    tr <- terra::mask(terra::ifel(!is.na(host) & host > 0, 1, 0), tmpl)
    terra::writeRaster(tr, f$treatment, datatype = "INT1U", NAflag = 255,
                       gdal = "COMPRESS=DEFLATE", overwrite = TRUE)
  }

  st <- terra::rast(f$start); cl <- terra::cells(st, 1:255)[[1]]
  data.frame(year = yr, start_cells = length(cl),
             start_units = if (length(cl)) sum(st[cl][[1]]) else 0,
             cal_cell_weeks = n_observations(terra::rast(file.path(d$run, sprintf("reference_%d_calibrate.tif", yr)))),
             val_cell_weeks = n_observations(terra::rast(file.path(d$run, sprintf("reference_%d_validate.tif", yr)))),
             southern_trap_cells = length(z$southern), transitional_trap_cells = length(z$transitional),
             northern_trap_cells = length(z$northern))
}
