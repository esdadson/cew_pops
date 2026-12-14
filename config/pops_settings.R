# Shared PoPS settings for calibration (02) and validation (03).
# Rolling scheme: calibrate year t -> use its posterior to forecast year t+1.

pops_settings <- list(
  # years: calibrate t in cal_years, validate on t + 1
  cal_years = 2008:2020,
  cumulative_prior = TRUE,    # TRUE: prior for year t = posterior of t-1 (Jones et al. 2021 updating)
                              # FALSE: every year calibrated from the same uninformative prior

  # model structure
  model_type = "SEI",
  latency_period = 6,         # weeks egg -> adult; ~5 (Gulf) to ~9 (upper Midwest), see design doc 3.2
  natural_kernel_type = "cauchy",
  anthropogenic_kernel_type = "cauchy",   # long-distance (wind-borne) kernel
  natural_dir = "NONE",       # set from 01_prep_wind.R once wind is estimated
  natural_kappa = 0,
  anthropogenic_dir = "NONE",
  anthropogenic_kappa = 0,
  use_temperature = TRUE,

  # starting infestation each year (OPEN DECISION, see design doc 6)
  # "early_season" (weeks 1-12 of the same year) leaves 0-19 cells per year and
  # none at all in 2011, 2014, 2016, 2017, so the default is the previous fall.
  start_method = "previous_fall",  # "previous_fall" or "early_season"
  start_weeks_early = 1:12,        # weeks of the same year used for "early_season"
  start_weeks_fall = 36:52,        # weeks of the previous year used for "previous_fall"
  start_zones = 2,                 # only traps in these Lawton et al. (2022) overwintering
                                   # zones seed the start (zone_30y: 2 = southern range,
                                   # 1 = transitional, 0 = northern); NULL = all traps.
                                   # The southern range is the source for the rest.
                                   # Replace with a gridded zone/survival map later.
  # a trap cell-week with moths caught and any host keeps >= 1 infested unit
  # (round(host * occurrence / 100) otherwise drops 15-20 % of catches)
  min_one_infected_if_caught = TRUE,
  start_max_lat = NULL,            # optional latitude cutoff (old default 40); superseded
                                   # by start_zones.

  # initial parameter guess, order used by rpops:
  # reproductive_rate, natural_distance_scale (m), percent_natural_dispersal,
  # anthropogenic_distance_scale (m), natural_kappa, anthropogenic_kappa
  initial_means = c(1, 2000, 0.95, 50000, 0, 0),
  params_to_estimate = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE),  # kappa on once wind is set

  # Mortality of infested host units (fixed; rpops cannot calibrate it). An
  # infested unit survives mortality_time_lag weeks, then dies at
  # mortality_rate per week (pops-core removes the oldest cohort outright, so
  # a unit lives at most lag + 1/rate weeks). Dead units leave the host pool
  # for the rest of the year (crop used up / harvested). Without mortality,
  # infestation only accumulates and over-predicts every autumn. Lag 4 + rate
  # 0.5 (1/rate must be a whole number) ~ one CEW generation in summer.
  mortality_rate = 0.5,
  mortality_time_lag = 4,
  mortality_frequency = "week",

  # calibration (ABC)
  calibration_method = "ABC",
  # Generation-1 proposal ranges (see patch 3 in R/fn_rpops_patches.R). rpops'
  # own ranges cap the long-distance scale at 80 km and keep >= 87 % of
  # dispersal local, too short for a migrant moth. Scales are drawn
  # log-uniform; NULL keeps rpops' range for that parameter.
  calibration_ranges = list(
    reproductive_rate            = c(0.5, 50),    # rpops caps at 8; 2008 posteriors sat at 6-7.6
    anthropogenic_distance_scale = c(2e4, 1e6),   # 20-1000 km long-distance (wind) kernel
    percent_natural_dispersal    = c(0.3, 1),     # up to 70 % long-distance
    natural_distance_scale       = NULL),
  success_metric = "mcc",     # presence/absence at trap cell-weeks; NA cells are skipped by rpops
  generation_size = 1000,
  number_of_generations = 7,

  # validation
  validation_iterations = 100,
  # each SEI run returns every host state for all 52 weeks: ~17 GB in memory at
  # the full 1 km extent, so set cores by node memory (e.g. 192 GB -> <= 10).
  number_of_cores = max(1, parallel::detectCores() - 1),

  # weekly forecast rasters (R/fn_pops_outputs.R)
  forecast_levels = 100,     # also map P(predicted occurrence >= L); 100 = 70 moths/week
  keep_raw_runs = FALSE,     # keep rpops pops_output_<i>.rds (all host states, very large)
  keep_ensembles = FALSE     # keep per-week files with every run (pops_ensemble_ts_<ww>.tif)
)
