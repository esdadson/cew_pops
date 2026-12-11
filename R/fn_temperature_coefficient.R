# Temperature -> PoPS weather coefficient for corn earworm (Helicoverpa zea)
#
# See docs/model_design.md, Section 3.
# Coefficient = share of the maximum possible development completed in a time
# step, in [0, 1]:
#   coef = sum(daily DD over the step) / (n_days * (t_high - t_low))
#
# Thresholds: MOTHZV-2, Hartstack et al. (1976), as listed by UC IPM
# (ipm.ucanr.edu, corn earworm phenology model, updated 03/2026):
#   lower 12.6 C (54.7 F), upper 33.3 C (91.9 F), single sine, intermediate cutoff,
#   egg-to-adult 422.3 DD (C), adult-to-adult 484.9 DD (C).
# Wallace et al. (2025) and Coop et al. (1993) use a lower threshold of 12.5 C.

CEW_T_LOW  <- 12.6
CEW_T_HIGH <- 33.3
CEW_DD_EGG_TO_ADULT   <- 422.3
CEW_DD_ADULT_TO_ADULT <- 484.9

#' Daily degree-days from Tmin/Tmax
#'
#' @param tmin,tmax numeric vectors (deg C), same length.
#' @param t_low lower developmental threshold.
#' @param t_high upper developmental threshold.
#' @param method "sine" (single sine) or "average".
#' @param cutoff what happens above t_high (sine method only):
#'   "intermediate" (Hartstack; heat above t_high is subtracted, so very hot
#'   days slow development), "horizontal" (development capped at the t_high
#'   rate), or "none".
#' @return numeric vector of degree-days.
degree_days <- function(tmin, tmax, t_low = CEW_T_LOW, t_high = CEW_T_HIGH,
                        method = c("sine", "average"),
                        cutoff = c("intermediate", "horizontal", "none")) {
  method <- match.arg(method)
  cutoff <- match.arg(cutoff)
  stopifnot(length(tmin) == length(tmax))
  if (method == "average") {
    tmean <- (pmin(tmax, t_high) + pmax(tmin, t_low)) / 2
    return(pmax(0, tmean - t_low))
  }
  # Single sine: area under the daily sine curve above t_low, minus
  # 0x (none), 1x (horizontal) or 2x (intermediate) the area above t_high.
  .sine_area <- function(tmin, tmax, thr) {
    out <- numeric(length(tmin))
    mean_t <- (tmax + tmin) / 2
    amp <- (tmax - tmin) / 2
    ok <- !is.na(tmin) & !is.na(tmax)          # NA days (e.g. water cells) stay 0 here,
    all_above <- ok & tmin >= thr               # then NA in degree_days()
    out[all_above] <- mean_t[all_above] - thr
    part <- ok & !all_above & tmax > thr
    if (any(part)) {
      a <- amp[part]
      m <- mean_t[part]
      theta <- asin(pmin(1, pmax(-1, (thr - m) / a)))
      out[part] <- ((m - thr) * (pi / 2 - theta) + a * cos(theta)) / pi
    }
    out
  }
  k <- c(none = 0, horizontal = 1, intermediate = 2)[[cutoff]]
  dd <- .sine_area(tmin, tmax, t_low) - k * .sine_area(tmin, tmax, t_high)
  dd[is.na(tmin) | is.na(tmax)] <- NA
  pmax(0, dd)
}

#' Weekly (or any step) temperature coefficient from a vector of daily DD
#'
#' @param dd daily degree-days.
#' @param step integer index (e.g. week number) for each day, same length as dd.
#' @return named numeric vector, one value per step, in [0, 1].
temperature_coefficient <- function(dd, step, t_low = CEW_T_LOW,
                                    t_high = CEW_T_HIGH) {
  dd_step <- tapply(dd, step, sum)
  n_days  <- tapply(dd, step, length)
  out <- pmin(1, as.numeric(dd_step) / (as.numeric(n_days) * (t_high - t_low)))
  names(out) <- names(dd_step)
  out
}

#' Raster version: daily Tmin/Tmax SpatRaster stacks -> weekly coefficient stack
#'
#' @param tmin,tmax terra SpatRaster, one layer per day (same dates, same grid).
#' @param dates Date vector, one per layer.
#' @param week_start day the PoPS week starts on; must match the PoPS start_date.
#' @return SpatRaster with one layer per week, named by the week's start date.
temperature_coefficient_raster <- function(tmin, tmax, dates, week_start = min(dates),
                                           t_low = CEW_T_LOW, t_high = CEW_T_HIGH,
                                           method = "sine", cutoff = "intermediate",
                                           week = NULL) {
  stopifnot(requireNamespace("terra", quietly = TRUE),
            terra::nlyr(tmin) == length(dates), terra::nlyr(tmax) == length(dates))
  dd <- terra::lapp(terra::sds(tmin, tmax),
                    fun = function(a, b) degree_days(a, b, t_low, t_high, method, cutoff))
  # `week`: optional step index per day (e.g. pops_week(dates), which folds the
  # last 1-2 days of the year into week 52 to match the 52 trap layers)
  if (is.null(week)) week <- as.integer(floor(as.numeric(dates - as.Date(week_start)) / 7))
  stopifnot(length(week) == length(dates))
  dd_week <- terra::tapp(dd, index = week, fun = "sum")
  n_days  <- as.numeric(table(week))
  coef <- terra::clamp(dd_week / (n_days * (t_high - t_low)), 0, 1)
  names(coef) <- paste0("step_", sort(unique(week)))
  coef
}

#' Approximate SEI latency (time steps) from degree-days per generation
#'
#' @param dd_per_generation egg-to-adult degree-days (base t_low). TBD from literature.
#' @param dd_per_step typical DD per time step in the season (e.g. median weekly DD).
latency_steps <- function(dd_per_generation, dd_per_step) {
  as.integer(ceiling(dd_per_generation / dd_per_step))
}
