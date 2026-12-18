# Shared PoPS settings for the full runs (1 km grid, eastern US):
#   scripts/01_prep_infected.R -> 02_calibrate.R -> 03_validate.R
# Rolling scheme: calibrate year t -> use its posterior to forecast year t + 1.
# The test scripts (test_small_area.R, test_seeding.R) start from these and
# override what they test.
#
# Environment variables override the run-size settings, so Hazel jobs can change
# them without editing this file (scripts/hpc/submit_full.sh sets them):
#   CEW_FIRST_YEAR, CEW_LAST_YEAR   calibration years (default 2008-2021)
#   CEW_GENERATION_SIZE, CEW_GENERATIONS   ABC size (default 100 x 7)
#   CEW_VALIDATION_RUNS            stochastic forecast runs (default 50)
#   CEW_CORES, CEW_VALIDATION_CORES   rpops workers for calibration / forecasts
#   CEW_TREATMENT_EFFICACY         share of treated corn earworm removed (default 0.6)
#   CEW_RUN_LABEL                  output sub-folder of pops_outputs/

.env_num <- function(name, default) {
  v <- Sys.getenv(name, ""); if (nzchar(v)) as.numeric(v) else default
}

pops_settings <- list(
  # years: calibrate t in cal_years and forecast t + 1 where t + 1 has trap data
  # (2021 is the last trap year: its calibration gives the parameters for
  # forecasting later years, but has no forecast to score)
  cal_years = .env_num("CEW_FIRST_YEAR", 2008):.env_num("CEW_LAST_YEAR", 2021),
  last_data_year = 2021,
  cumulative_prior = TRUE,    # TRUE: prior for year t = posterior of t-1 (Jones et al. 2021 updating)
                              # FALSE: every year calibrated from the same uninformative prior

  # ---- season ------------------------------------------------------------------
  # Each year runs from PoPS week 20 (13-19 May) to week 41 (early October). PoPS
  # weeks start on 1 Jan (R/fn_grid.R pops_week). From a mid-year start pops-core
  # counts the end date as one more step, so a run gives n_weeks + 1 = 22 weekly
  # outputs (weeks 20-41) and every weekly input has 22 layers (rpops 3.0.0).
  start_week = 20, end_week = 41,
  score_weeks = 20:40,        # weeks compared with traps (calibration and forecasts)
  cal_zones = 0:1,            # calibration scores only transitional (1) + northern (0)
                              # trap cells (Lawton et al. 2022 zone_30y); forecasts are
                              # scored at every trap cell and reported by zone

  # ---- starting infestation (week 20) -----------------------------------------------
  # Southern-range trap cells (zone_30y = 2) with host: each cell's weekly infested
  # units from 1 Jan to 12 May (weeks 1-19) added up, capped at the cell's host.
  # Only catches made before the run starts are used.
  start_method = "spring",
  spring_weeks = 1:19,
  spring_combine = "sum",          # "sum" adds the weeks up; "max" takes the largest week
  start_zones = 2,                 # only traps in these zones seed the start
  start_weeks_fall = 36:52,        # previous-fall start (test_small_area.R only)
  # a trap cell-week with moths caught and any host keeps >= 1 infested unit
  # (round(host * occurrence / 100) otherwise drops 15-20 % of catches)
  min_one_infected_if_caught = TRUE,

  # ---- model structure -----------------------------------------------------------
  model_type = "SEI",
  # Latency 2 weeks + mortality after 3 weeks: an infested unit disperses for at
  # least 3 weeks, so offspring become infectious 3-5 weeks after their parents
  # (~4 weeks, one generation) and generations overlap. The infectious period must
  # be at least latency + 1 weeks or generations pulse (see scripts/test_seeding.R).
  latency_period = 2,
  mortality_rate = 0.5,       # weekly, after the lag; dead units leave the host pool
  mortality_time_lag = 3,
  mortality_frequency = "week",
  natural_kernel_type = "cauchy",
  anthropogenic_kernel_type = "cauchy",   # long-distance (wind-borne) kernel
  natural_dir = "N",          # northward spring migration; kappas are calibrated
  natural_kappa = 0,
  anthropogenic_dir = "N",
  anthropogenic_kappa = 0,
  use_temperature = TRUE,
  # Temperature coefficient = daily degree-days / temp_ref_dd, capped at 1. The
  # stored coefficient is DD / 20.7 (MOTHZV-2 thresholds 12.6-33.3 C); PoPS
  # multiplies both dispersal and establishment by it, which held northern
  # arrival back 4-6 weeks, so a normal summer day (>= 10 DD) counts as 1.
  temp_ref_dd = 10,

  # ---- management ------------------------------------------------------------------
  # One treatment at the start of each run (week 20) lasting the whole run. In
  # every cell with host, the treated share (1 = all of the cell's host) times
  # treatment_efficacy of susceptible, exposed and infested units become
  # resistant (pops-core pesticide treatment; rpops multiplies the treatment map
  # by the efficacy when the duration is > 0).
  use_treatment = TRUE,
  treatment_efficacy = .env_num("CEW_TREATMENT_EFFICACY", 0.6),
  treatment_method = "ratio",

  # ---- parameters ------------------------------------------------------------------
  # initial guess, order used by rpops:
  # reproductive_rate, natural_distance_scale (m), percent_natural_dispersal,
  # anthropogenic_distance_scale (m), natural_kappa, anthropogenic_kappa
  initial_means = c(1, 2000, 0.95, 50000, 0, 0),
  params_to_estimate = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),

  # ---- calibration (ABC) -------------------------------------------------------------
  calibration_method = "ABC",
  # Generation-1 proposal ranges (patch 3 in R/fn_rpops_patches.R). rpops' own
  # ranges cap the long-distance scale at 80 km and keep >= 87 % of dispersal
  # local, too short for a migrant moth. Scales are drawn log-uniform; NULL keeps
  # rpops' range for that parameter.
  calibration_ranges = list(
    reproductive_rate            = c(0.5, 50),
    anthropogenic_distance_scale = c(2e4, 1e6),   # 20-1000 km long-distance (wind) kernel
    percent_natural_dispersal    = c(0.3, 1),     # up to 70 % long-distance
    natural_distance_scale       = NULL),
  # MCC (presence at trap cell-weeks) and RMSE of infested units (catch level);
  # NA cells are skipped. RMSE needs patch 5 (weeks with no scored cells).
  success_metric = "mcc and RMSE",
  generation_size = .env_num("CEW_GENERATION_SIZE", 100),
  number_of_generations = .env_num("CEW_GENERATIONS", 7),
  number_of_cores = .env_num("CEW_CORES", max(1, parallel::detectCores() - 1)),

  # ---- forecasts -------------------------------------------------------------------
  validation_iterations = .env_num("CEW_VALIDATION_RUNS", 50),
  # each forecast run holds every host state for 22 weeks in memory (several GB
  # at 1 km), so forecasts use fewer workers than calibration
  validation_cores = .env_num("CEW_VALIDATION_CORES", 8),
  forecast_levels = 100,     # also map P(predicted occurrence >= L); 100 = 70 moths/week
  keep_raw_runs = FALSE,     # keep rpops pops_output_<i>.rds (all host states, very large)
  keep_ensembles = FALSE     # keep per-week files with every run (pops_ensemble_ts_<ww>.tif)
)
pops_settings$n_weeks <- pops_settings$end_week - pops_settings$start_week
pops_settings$run_label <- Sys.getenv("CEW_RUN_LABEL", sprintf(
  "full1km_abc%gx%g_trt%g", pops_settings$generation_size,
  pops_settings$number_of_generations, pops_settings$treatment_efficacy))
