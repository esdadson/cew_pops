# Forecast skill at trap cells, by overwintering zone and by state.
#
# Observed presence = moths caught (trap occurrence > 0); predicted = share of runs
# with >= 1 infested unit (presence called at 50 %). The threshold scores use
# occurrence 100 (>= 70 moths/week) and the forecast's P(occurrence >= 100).
# Brier score: mean squared error of the predicted chance (lower is better);
# brier_climatology: the score of always predicting the observed share.

.mcc <- function(tp, tn, fp, fn) {
  tp <- as.numeric(tp); tn <- as.numeric(tn); fp <- as.numeric(fp); fn <- as.numeric(fn)
  den <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  if (den == 0) NA_real_ else (tp * tn - fp * fn) / den
}

#' State name of each template cell (for grouping trap cells)
state_lookup <- function(tmpl) {
  us <- sf::st_transform(spData::us_states, terra::crs(tmpl)); us$id <- seq_len(nrow(us))
  r <- terra::rasterize(terra::vect(us), tmpl, field = "id", touches = TRUE)
  list(states = us, of = function(cl) us$NAME[r[cl][[1]]])
}

#' Skill tables for one forecast year
#'
#' @param occ trap occurrence stack trimmed to the run weeks.
#' @param fc named forecast files from summarise_weekly_runs() (prob, prob_occ100, mean_occ).
#' @param wk_run calendar weeks of the run layers; @param score_weeks weeks scored.
#' @param z trap cells by zone (zone_cells()); @param state_of function(cells) -> state names.
#' @return list(by_week, by_group) data.tables.
forecast_skill <- function(occ, fc, wk_run, score_weeks, z, state_of,
                           states = c("Mississippi", "North Carolina", "Virginia")) {
  prob <- terra::rast(fc[["prob"]]); p100 <- terra::rast(fc[["prob_occ100"]])
  mocc <- terra::rast(fc[["mean_occ"]])
  all_traps <- unlist(z); st <- state_of(all_traps)
  groups <- c(z, list(non_southern = c(z$transitional, z$northern)),
              setNames(lapply(states, function(x) all_traps[st %in% x]), states))
  rows <- data.table::rbindlist(lapply(which(wk_run %in% score_weeks), function(j) {
    o <- terra::values(occ[[j]])[, 1]; p <- terra::values(prob[[j]])[, 1] / 100
    q <- terra::values(p100[[j]])[, 1] / 100; mo <- terra::values(mocc[[j]])[, 1]
    data.table::rbindlist(lapply(groups, function(cl) {
      cl <- cl[!is.na(o[cl])]
      if (!length(cl)) return(NULL)
      y <- o[cl] > 0; pr <- p[cl]; yhat <- pr >= 0.5; y100 <- o[cl] >= 100
      data.table::data.table(week = wk_run[j], n = length(cl), observed = sum(y),
        mean_prob = mean(pr), brier = mean((pr - y)^2), tp = sum(y & yhat),
        tn = sum(!y & !yhat), fp = sum(!y & yhat), fn = sum(y & !yhat),
        obs_occ = mean(o[cl]), pred_occ = mean(mo[cl]),
        obs100 = sum(y100), brier100 = mean((q[cl] - y100)^2))
    }), idcol = "group")
  }))
  gs <- rows[, .(cell_weeks = sum(n), observed_present = round(sum(observed) / sum(n), 2),
                 mean_prob = round(weighted.mean(mean_prob, n), 3),
                 brier = round(weighted.mean(brier, n), 3),
                 brier_climatology = round({ q <- sum(observed) / sum(n); q * (1 - q) }, 3),
                 mcc = round(.mcc(sum(tp), sum(tn), sum(fp), sum(fn)), 2),
                 obs_occ = round(weighted.mean(obs_occ, n), 1),
                 pred_occ = round(weighted.mean(pred_occ, n), 1),
                 share_over_threshold = round(sum(obs100) / sum(n), 2),
                 brier_threshold = round(weighted.mean(brier100, n), 3)), by = group]
  list(by_week = rows, by_group = gs)
}

#' PNG: starting infestation and five forecast weeks with trap catches on top
forecast_maps_png <- function(file, start, prob, occ, wk_run, z, us, tmpl, year, title_start,
                              weeks = c(22, 26, 30, 34, 38)) {
  grDevices::png(file, width = 1500, height = 1000, res = 130)
  op <- graphics::par(mfrow = c(2, 3), mar = c(1, 1, 2.5, 4))
  on.exit({ graphics::par(op); grDevices::dev.off() })
  sr <- start; sr[sr == 0] <- NA
  terra::plot(tmpl * 0, col = "grey92", legend = FALSE, axes = FALSE, main = title_start)
  terra::plot(sr, add = TRUE, col = grDevices::hcl.colors(20, "YlOrRd", rev = TRUE))
  terra::lines(terra::vect(us), col = "grey60", lwd = 0.5)
  traps <- unlist(z); xy <- terra::xyFromCell(tmpl, traps); south <- traps %in% z$southern
  for (w in intersect(weeks, wk_run)) {
    j <- match(w, wk_run)
    terra::plot(prob[[j]], type = "continuous", range = c(0, 100), axes = FALSE,
                col = grDevices::hcl.colors(50, "YlOrRd", rev = TRUE),
                main = sprintf("%d week %d: %% of runs infested", year, w))
    terra::lines(terra::vect(us), col = "grey60", lwd = 0.5)
    o <- terra::values(occ[[j]])[traps, 1]; k <- !is.na(o)
    graphics::points(xy[k, , drop = FALSE], pch = ifelse(south[k], 24, 21),
                     bg = ifelse(o[k] > 0, "black", "white"), cex = 0.6)
  }
}
