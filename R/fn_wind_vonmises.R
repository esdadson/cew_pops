# Wind -> von Mises mu and kappa for PoPS dispersal direction
#
# See docs/model_design.md, Section 5.
# Conventions (verified in pops-core radial_kernel.hpp):
#   - theta is a compass bearing: 0 = north, 90 = east, clockwise.
#   - theta is the direction propagules travel TOWARD.
#   - rpops `natural_dir` accepts only N, NE, E, SE, S, SW, W, NW or NONE,
#     and one direction + one kappa per run.
# Meteorological wind direction is where the wind comes FROM; u/v components
# give the TO bearing directly via atan2(u, v).
#
# Statistical idea: PoPS draws one direction per dispersal event from
# von Mises(mu, kappa). If dispersal events happen during flight hours, the
# directions the wind blows toward during those hours are a sample from the
# distribution PoPS needs. So mu and kappa are the maximum-likelihood
# von Mises fit to those directions (Fisher 1993, ch. 4; Best & Fisher 1981).

#' Convert meteorological "from" direction (deg) + speed to u/v components
wind_from_to_uv <- function(dir_from_deg, speed) {
  to_rad <- ((dir_from_deg + 180) %% 360) * pi / 180
  list(u = speed * sin(to_rad), v = speed * cos(to_rad))
}

#' Bearing (deg, 0 = N, clockwise) the air moves TOWARD, from u/v
uv_to_bearing <- function(u, v) (atan2(u, v) * 180 / pi) %% 360

#' Inverse of A1(kappa) = I1(kappa)/I0(kappa): kappa from mean resultant length
#' Piecewise approximation from Fisher (1993), as in circular::A1inv.
A1inv <- function(r) {
  vapply(r, function(x) {
    if (is.na(x)) return(NA_real_)
    if (x < 0.53) 2 * x + x^3 + 5 * x^5 / 6
    else if (x < 0.85) -0.4 + 1.39 * x + 0.43 / (1 - x)
    else if (x < 1) 1 / (x^3 - 4 * x^2 + 3 * x)
    else Inf
  }, numeric(1))
}

#' Maximum-likelihood von Mises fit to directions
#'
#' @param theta_deg bearings in degrees (0 = N, clockwise).
#' @param w optional non-negative weights (e.g. wind speed, or expected moth flux).
#'   NULL = every observation counts equally.
#' @param bias_correct apply the Best & Fisher (1981) small-sample correction
#'   to kappa (matters when n is small, e.g. < 20).
#' @return list: mu_deg, r_bar, kappa, n, n_eff (Kish effective n for weights).
vonmises_mle <- function(theta_deg, w = NULL, bias_correct = TRUE) {
  ok <- !is.na(theta_deg)
  if (!is.null(w)) ok <- ok & !is.na(w)
  th <- theta_deg[ok] * pi / 180
  w  <- if (is.null(w)) rep(1, length(th)) else w[ok]
  n <- length(th)
  if (n == 0 || sum(w) == 0) {
    return(list(mu_deg = NA_real_, r_bar = NA_real_, kappa = 0, n = n, n_eff = 0))
  }
  C <- sum(w * cos(th)) / sum(w)
  S <- sum(w * sin(th)) / sum(w)
  mu <- (atan2(S, C) * 180 / pi) %% 360   # bearing: atan2(east, north)
  r_bar <- sqrt(C^2 + S^2)
  kappa <- A1inv(r_bar)
  n_eff <- sum(w)^2 / sum(w^2)
  if (bias_correct && is.finite(kappa)) {
    kappa <- if (kappa < 2) max(kappa - 2 / (n_eff * kappa), 0)
             else (n_eff - 1)^3 * kappa / (n_eff^3 + n_eff)
  }
  list(mu_deg = mu, r_bar = r_bar, kappa = kappa, n = n, n_eff = n_eff)
}

#' Rayleigh test of uniformity (is there a preferred direction at all?)
#' Approximate p-value from Zar (1999, eq. 27.4). Use the effective n when
#' observations are autocorrelated (e.g. number of nights, not hours).
rayleigh_p <- function(r_bar, n) {
  R <- n * r_bar
  p <- exp(sqrt(1 + 4 * n + 4 * (n^2 - R^2)) - (1 + 2 * n))
  min(max(p, 0), 1)
}

#' Snap a bearing (deg) to the 8 compass points rpops accepts
deg_to_compass8 <- function(deg) {
  pts <- c("N", "NE", "E", "SE", "S", "SW", "W", "NW")
  out <- pts[(round((deg %% 360) / 45) %% 8) + 1]
  out[is.na(deg)] <- "NONE"
  out
}

#' Summarize wind vectors (already filtered to flight hours) as von Mises
#' parameters for PoPS.
#'
#' @param u,v wind components (m/s), eastward and northward, at flight altitude.
#' @param weight "none" (each flight hour is one dispersal opportunity) or
#'   "speed" (stronger winds count more).
#' @param kappa_max cap for kappa (rpops ABC proposes kappa roughly in 0-5).
wind_to_vonmises <- function(u, v, weight = c("none", "speed"), kappa_max = 5,
                             bias_correct = TRUE) {
  weight <- match.arg(weight)
  w <- if (weight == "speed") sqrt(u^2 + v^2) else NULL
  fit <- vonmises_mle(uv_to_bearing(u, v), w = w, bias_correct = bias_correct)
  fit$kappa <- min(fit$kappa, kappa_max)
  fit$mu_compass <- if (fit$kappa == 0) "NONE" else deg_to_compass8(fit$mu_deg)
  fit$mean_speed <- mean(sqrt(u^2 + v^2), na.rm = TRUE)
  fit
}

#' Season-level mu/kappa with a night-block bootstrap
#'
#' Hourly winds within a night are strongly autocorrelated, so hours are not
#' independent samples. Resampling whole nights gives honest uncertainty.
#'
#' @param wind data.frame with `u`, `v`, `night` (an id per flight night, e.g. the
#'   local date of sunset), already filtered to flight hours and to the season
#'   and years of interest.
#' @param B number of bootstrap resamples.
#' @return list: estimate (wind_to_vonmises output), mu_ci (deg), kappa_ci,
#'   compass_share (share of resamples per 8-point direction), rayleigh_p
#'   using the number of nights as n.
season_vonmises <- function(wind, weight = c("none", "speed"), B = 1000,
                            kappa_max = 5, conf = 0.95) {
  weight <- match.arg(weight)
  est <- wind_to_vonmises(wind$u, wind$v, weight = weight, kappa_max = kappa_max)
  nights <- unique(wind$night)
  idx <- split(seq_len(nrow(wind)), wind$night)
  boot <- t(vapply(seq_len(B), function(b) {
    rows <- unlist(idx[sample(as.character(nights), replace = TRUE)], use.names = FALSE)
    f <- wind_to_vonmises(wind$u[rows], wind$v[rows], weight = weight,
                          kappa_max = kappa_max)
    c(f$mu_deg, f$kappa)
  }, numeric(2)))
  a <- (1 - conf) / 2
  # Circular CI for mu: quantiles of deviations from the point estimate
  dev <- ((boot[, 1] - est$mu_deg + 180) %% 360) - 180
  list(
    estimate = est,
    mu_ci = (est$mu_deg + quantile(dev, c(a, 1 - a), na.rm = TRUE)) %% 360,
    kappa_ci = quantile(boot[, 2], c(a, 1 - a), na.rm = TRUE),
    compass_share = prop.table(table(deg_to_compass8(boot[, 1]))),
    rayleigh_p = rayleigh_p(est$r_bar, length(nights)),
    n_nights = length(nights)
  )
}

#' Weekly table of mu/kappa from an hourly wind data frame
#'
#' @param wind data.frame with columns `time` (POSIXct), `u`, `v`, and a logical
#'   `flight` column marking flight hours (e.g. sunset to sunset + 4 h).
#' @param week_start Date the PoPS weeks start on (match the PoPS start_date).
weekly_vonmises <- function(wind, week_start, weight = c("none", "speed"),
                            kappa_max = 5) {
  weight <- match.arg(weight)
  w <- wind[wind$flight, , drop = FALSE]
  w$week <- as.integer(floor(as.numeric(as.Date(w$time) - as.Date(week_start)) / 7))
  res <- lapply(split(w, w$week), function(d) {
    p <- wind_to_vonmises(d$u, d$v, weight = weight, kappa_max = kappa_max)
    data.frame(week = d$week[1],
               week_start = as.Date(week_start) + 7 * d$week[1],
               mu_deg = p$mu_deg, mu_compass = p$mu_compass, r_bar = p$r_bar,
               kappa = p$kappa, mean_speed = p$mean_speed, n_hours = p$n)
  })
  do.call(rbind, res)
}
