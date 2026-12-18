# Write rpops (v3) YAML configs for the rolling calibrate -> validate scheme.
#
# rpops 3 workflow:
#   calibration: configuration(yaml) -> saveRDS -> calibrate(rds)
#   validation:  configuration(yaml) -> saveRDS -> pops_simulate(rds)
#                -> summarise_weekly_runs() (R/fn_pops_outputs.R) -> validate(rds)
# Field names follow rpops inst/extdata/configs_calibration/ts1_config_t1.yaml.
# All input files are given relative to `input_path` (= paths$out).
# rpops pastes output_path and file names without a separator, so output_path
# must end in "/".

PARAM_NAMES <- c("reproductive_rate", "natural_distance_scale",
                 "percent_natural_dispersal", "anthropogenic_distance_scale",
                 "natural_kappa", "anthropogenic_kappa")

#' Write a parameter means vector and covariance matrix in rpops CSV format
write_param_files <- function(means, cov = NULL, dir, prefix) {
  if (is.null(cov)) cov <- matrix(0, length(means), length(means))
  f_m <- file.path(dir, paste0(prefix, "_means.csv"))
  f_c <- file.path(dir, paste0(prefix, "_cov_matrix.csv"))
  write.csv(data.frame(x = means), f_m, row.names = FALSE)
  cv <- as.data.frame(cov); names(cv) <- paste0("V", seq_along(means))
  write.csv(cv, f_c, row.names = FALSE)
  c(means = f_m, cov = f_c)
}

#' Single-host pest/host and competency tables (all hosts combined for now)
#'
#' @param mortality_rate,mortality_time_lag infested host units die at
#'   `mortality_rate` per mortality step once they are older than
#'   `mortality_time_lag` steps (pops-core cohorts; dead units are removed from
#'   the host pool for the rest of the run). 0 turns mortality off.
write_host_tables <- function(dir, mortality_rate = 0, mortality_time_lag = 1) {
  f_ph <- file.path(dir, "pest_host_table.csv")
  f_ct <- file.path(dir, "competency_table.csv")
  write.csv(data.frame(host = "all_hosts", susceptibility_mean = 1, susceptibility_sd = 0,
                       mortality_rate_mean = mortality_rate, mortality_rate_sd = 0,
                       mortality_time_lag = mortality_time_lag), f_ph, row.names = FALSE)
  write.csv(data.frame(all_hosts = c(0, 1), competency_mean = c(0, 1),
                       competency_sd = c(0, 0)), f_ct, row.names = FALSE)
  c(pest_host = f_ph, competency = f_ct)
}

rel <- function(f, root) {
  R <- normalizePath(root, winslash = "/", mustWork = FALSE)
  F <- normalizePath(f, winslash = "/", mustWork = FALSE)
  ifelse(startsWith(F, paste0(R, "/")), substring(F, nchar(R) + 2), F)
}

#' Build the config list for one year
#'
#' @param year simulation year.
#' @param role "calibrate" or "validate".
#' @param files named list of absolute paths: start, host, total_pop, temp_coef,
#'   mask, infected, pest_host, competency, and either (prior_means, prior_cov) for
#'   calibration or (param_means, param_cov) for validation; optional `treatment`
#'   (treated share of each cell) turns management on.
#' @param n_obs observed cell-weeks in this year's reference raster.
#' @param prior_n prior number of observations (0 = uninformative).
pops_config <- function(year, role = c("calibrate", "validate"), files, out_dir,
                        root, settings, n_obs = 0, prior_n = 0) {
  role <- match.arg(role)
  s <- settings
  # optional spring start: s$start_week (PoPS week of the year, weeks start on
  # 1 Jan) and s$n_weeks. Every weekly input (temperature coefficient, reference
  # infected raster) must then start at that week too: rpops reads layer 1 as the
  # start week. From a mid-year start pops-core counts the end date as one more
  # step, so a run gives n_weeks + 1 outputs (weeks start_week to start_week +
  # n_weeks) and the weekly inputs need n_weeks + 1 layers (checked with rpops
  # 3.0.0); from 1 Jan, n_weeks = 52 gives 52.
  start_week <- s$start_week %||% 1
  n_weeks <- s$n_weeks %||% (53 - start_week)
  start <- as.Date(sprintf("%d-01-01", year)) + 7 * (start_week - 1)
  cfg <- list(
    input_path = root,
    output_path = paste0(normalizePath(out_dir, winslash = "/", mustWork = FALSE), "/"),
    starting_infected_files = list(rel(files$start, root)),
    parameter_means_file = rel(if (role == "validate") files$param_means else files$prior_means, root),
    parameter_cov_matrix_file = rel(if (role == "validate") files$param_cov else files$prior_cov, root),
    pest_host_table_file = rel(files$pest_host, root),
    competency_table_file = rel(files$competency, root),
    county_level_infection_data = FALSE,
    use_initial_condition_uncertainty = FALSE,
    start_exposed = FALSE,
    latency_period = s$latency_period,
    exposed_files = list(""),
    host_files = list(rel(files$host, root)),
    total_populations_file = rel(files$total_pop, root),
    use_host_uncertainty = FALSE,
    start_date = format(start),
    # rpops counts weekly steps as floor((end - start) / 7): start + 364 days gives
    # exactly 52 steps and 52 outputs, matching the 52 reference layers (start +
    # 363, i.e. 30 Dec, gives only 51; checked with rpops 3.0.0)
    end_date = format(start + 7 * n_weeks),
    time_step = "week",
    model_type = s$model_type,
    season_month_start = 1, season_month_end = 12,
    number_of_iterations = if (role == "validate") s$validation_iterations else 1,
    number_of_cores = s$number_of_cores,
    output_frequency = "week", output_frequency_n = 1,
    use_lethal_temperature = FALSE, lethal_temperature_file = "", lethal_temperature = -30,
    lethal_temperature_month = 1,
    use_overwinter_survival = FALSE, overwinter_survival_rate_month = 3,
    overwinter_survival_rate_day = 15, overwinter_survival_rates_file = "",
    use_temperature = s$use_temperature,
    temperature_coefficient_file = rel(files$temp_coef, root),
    temperature_coefficient_sd_file = "",
    use_precipitation = FALSE, precipitation_coefficient_file = "",
    precipitation_coefficient_sd_file = "",
    weather_type = "deterministic",
    mortality_frequency = s$mortality_frequency %||% "year", mortality_frequency_n = 1,
    # treatment (files$treatment = treated share of each cell, 0-1): applied on the
    # start date and lasting the whole run; rpops multiplies the map by
    # pesticide_efficacy when the duration is > 0 (see config/pops_settings.R)
    use_treatment = !is.null(files$treatment),
    treatments_file = if (is.null(files$treatment)) "" else rel(files$treatment, root),
    treatment_dates = list(format(start)),
    treatment_method = s$treatment_method %||% "ratio",
    pesticide_durations = list(if (is.null(files$treatment)) 0 else as.integer(7 * n_weeks - 1)),
    pesticide_efficacy = if (is.null(files$treatment)) 0 else s$treatment_efficacy,
    use_quarantine = FALSE, quarantine_areas_file = "", quarantine_directions = "",
    natural_kernel_type = s$natural_kernel_type, natural_dir = s$natural_dir,
    anthropogenic_kernel_type = s$anthropogenic_kernel_type,
    anthropogenic_dir = s$anthropogenic_dir,
    network_files = list(""), network_movement_types = list("walk"),
    network_min_distances = list(0), network_max_distances = list(0), network_weights = list(1),
    use_movements = FALSE, movements_file = "",
    use_multiple_random_seeds = FALSE, multiple_random_seeds_file = NULL,
    generate_stochasticity = TRUE, establishment_stochasticity = TRUE,
    movement_stochasticity = TRUE, dispersal_stochasticity = TRUE,
    establishment_probability = 0.5, dispersal_percentage = 0.99,
    use_spreadrates = FALSE, use_overpopulation_movements = FALSE,
    overpopulation_percentage = 0.75, leaving_percentage = 0.5, leaving_scale_coefficient = 5,
    use_soils = FALSE, soil_starting_pest_file = "", start_with_soil_populations = FALSE,
    dispersers_to_soils_percentage = 0,
    use_mask = TRUE, mask_file = rel(files$mask, root),
    infected_val_cal_file = rel(files$infected, root),
    perform_calibration = role == "calibrate",
    params_to_estimate = as.list(s$params_to_estimate),
    prior_means_file = rel(files$prior_means %||% files$param_means, root),
    prior_cov_matrix_file = rel(files$prior_cov %||% files$param_cov, root),
    prior_number_of_observations = prior_n,
    number_of_observations = n_obs,
    success_metric = s$success_metric,
    verbose = TRUE,
    natural_kappa = s$natural_kappa, anthropogenic_kappa = s$anthropogenic_kappa,
    calibration_method = s$calibration_method,
    generation_size = s$generation_size,
    number_of_generations = s$number_of_generations,
    perform_validation = role == "validate",
    point_file = "", use_configuration = FALSE, use_distance = FALSE,
    use_s3 = FALSE, bucket = "",
    random_seed = NULL, testing = FALSE
  )
  cfg
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Write a config list to YAML and return the path
write_pops_yaml <- function(cfg, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(cfg, file)
  file
}
