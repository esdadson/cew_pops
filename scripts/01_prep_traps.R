# Weekly CEW trap counts -> yearly 52-layer occurrence rasters (cew_<year>.tif)
#
# Cell values (per 1 km cell, per PoPS week):
#   NA      no trap observation
#   0       trap(s) checked, 0 moths
#   1-100   moths caught, scaled so that `saturation` moths/week = 100
# With the default saturation of 70 moths/week (= 10 moths/night, the spray
# threshold), value = round(100 * min(count, 70) / 70), i.e. percent of the
# level at which the host in that cell is treated as fully infested.
# Set count_mode = "cap" to store the raw count capped at 100 instead.
#
# Several traps in one cell in one week: mean of their weekly counts.
# Weeks start on 1 January (PoPS weekly time step); see pops_week().

suppressPackageStartupMessages({ library(terra); library(data.table) })
source("config/paths.R")
source("R/fn_grid.R")

years       <- 2007:2021       # model years 2008-2021 (CDL starts 2008); 2007 only supplies
                               # the fall catches that start 2008 (start_method = "previous_fall")
saturation  <- 70              # moths/week that count as 100
count_mode  <- "scale"         # "scale" (default) or "cap"
trap_types  <- c("PH", "BL", "BL_PH")   # TBD: keep pheromone only?

count_to_occurrence <- function(count, mode = count_mode, sat = saturation) {
  out <- if (mode == "scale") round(100 * pmin(count, sat) / sat) else pmin(round(count), 100)
  # a non-zero catch should never round down to 0 (0 means "none caught")
  out[count > 0 & out == 0] <- 1
  out
}

dir.create(paths$occurrence, recursive = TRUE, showWarnings = FALSE)

# --- template -----------------------------------------------------------------
if (!file.exists(paths$template)) {
  dir.create(dirname(paths$template), recursive = TRUE, showWarnings = FALSE)
  nc <- list.files(file.path(paths$daymet, "tmin"), pattern = "\\.nc$", full.names = TRUE)[1]
  writeRaster(make_template(nc), paths$template, datatype = "INT1U",
              gdal = "COMPRESS=DEFLATE")
}
tmpl <- rast(paths$template)

# --- trap records -> cells and PoPS weeks --------------------------------------
d <- fread(paths$traps)
d <- d[year %in% years & !is.na(CEW_sum) & trap_type %in% trap_types]
d[, date := as.Date(substr(date, 1, 10))]
d[, week := pops_week(date)]
d[, year := as.integer(format(date, "%Y"))]       # calendar year of the record date
xy <- project(as.matrix(d[, .(longitude, latitude)]), "EPSG:4326", crs(tmpl))
d[, cell := cellFromXY(tmpl, xy)]
dom_val <- rep(NA_real_, nrow(d))
dom_val[!is.na(d$cell)] <- tmpl[d$cell[!is.na(d$cell)]][[1]]
d[, in_domain := !is.na(dom_val)]
message(sprintf("%d of %d records fall inside the eastern-US domain",
                sum(d$in_domain), nrow(d)))
d <- d[in_domain == TRUE]

# mean per trap-week first (in case a trap has 2 records in one PoPS week),
# then mean across traps in the same cell-week
cw <- d[, .(count = mean(CEW_sum)), by = .(year, week, cell, location)]
cw <- cw[, .(count = mean(count), n_traps = .N), by = .(year, week, cell)]
cw[, value := count_to_occurrence(count)]
fwrite(cw, file.path(paths$occurrence, "cew_cell_weeks.csv"))

# --- write one 52-layer raster per year ------------------------------------------
for (yr in sort(unique(cw$year))) {
  y <- cw[year == yr]
  make_week <- function(wk) {
    r <- rast(tmpl, vals = NA_real_)     # all NA
    v <- y[week == wk]
    if (nrow(v)) r[v$cell] <- v$value
    r
  }
  f <- file.path(paths$occurrence, sprintf("cew_%d.tif", yr))
  write_weekly_stack(make_week, 52, sprintf("week_%02d", 1:52), f)
  message(sprintf("%d: %d cell-weeks, %d cells -> %s", yr, nrow(y),
                  uniqueN(y$cell), basename(f)))
}
