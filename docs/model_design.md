# CEW-PoPS model design notes

Working notes for adapting the Pest or Pathogen Spread (PoPS) model to corn
earworm, *Helicoverpa zea* (CEW). This is a design document, not a final
specification: items marked **TBD** need a decision or a value from the
literature/data.

## 0. Reference check

- The PoPS forecasting-platform paper is **Jones et al. (2021)**, "Iteratively
  forecasting biological invasions with PoPS and a little help from our
  friends", *Front. Ecol. Environ.* 19:411–418. The underlying model structure
  comes from Meentemeyer et al. (2011) (sudden oak death).
- **Jones et al. (2019)** in the library is a different paper: "Movement Ecology
  of Pest *Helicoverpa*", *Annu. Rev. Entomol.* 64:277–295. It is useful for
  the wind/migration section, but it is not the PoPS paper.
- R implementation: `rpops` (v3.0.0 on GitHub `ncsu-landscape-dynamics/rpops`),
  which wraps the C++ `pops-core`.

## 1. How PoPS works and where CEW fits in

From Jones et al. (2021), Panel 1/Fig. 2: for each cell and time step, PoPS
- **Reproduction**: dispersers ~ Poisson(β × I × weather coefficient), where I is
  the number of infested hosts in the cell and the weather coefficient is 0–1.
- **Dispersal**: distance drawn from a radial kernel (scale α₁ for natural,
  α₂ for long distance, with γ = share that is natural). Direction drawn from a
  **von Mises(μ = ω, κ)** distribution: ω is the main wind direction, κ the
  concentration ("wind strength").
- **Establishment**: probability = weather coefficient × S/N (susceptible hosts
  / total potential hosts) in the receiving cell.

Calibration is ABC (sequential MCMC with a multivariate normal perturbation
kernel) over β, α₁, α₂, γ, κ, …; validation is by hindcasting and
quantity/allocation/configuration disagreement (Pickard et al. 2017).

**The main conceptual mismatch.** PoPS was built for invaders spreading into
new ground and tracks *infested hosts*. CEW is a native, migratory pest that
re-colonizes most of its range every year from an overwintering zone (roughly
south of 40° N; Westbrook 2010). Our data are **weekly trap counts** (abundance),
not infested/not-infested host surveys. So we need:
1. a definition of "host unit" and "infested host" (Section 2),
2. an observation model that links trap counts to simulated infested hosts
   (Section 6),
3. a yearly reset tied to overwintering (Section 3.3).

## 2. Host maps

**Decided (2026-12-10):** model grid = Daymet's own 1 km Lambert Conformal Conic
grid, cropped to CONUS east of the 100th meridian (2724 × 2426 cells, 3.73 M land
cells; `R/fn_grid.R::make_template`). Using the Daymet grid means the
temperature coefficients need no resampling.

| PoPS input | CEW definition | Source |
| --- | --- | --- |
| `host_file(s)` | `host_<year>.tif`: percent of the 1 km cell covered by each host group (layers corn, cotton, sorghum, soybean, peanut, tomato, all_hosts). 0 = no host (< 0.5 % cover), 1–100 = percent cover (rounded), NA outside the domain. Rounding every trace of host up to 1 % roughly doubled corn area in a test window near Raleigh (0.65 % vs 0.36 % from the raw CDL), because isolated CDL pixels were inflated; with the 0.5 % rule the test gives 0.31 % | CDL 30 m, 2008–2023, `scripts/01_prep_hosts.R` |
| `total_populations_file` | `total_populations.tif` = 100 everywhere in the domain, so S/N = share of the cell that is susceptible host | derived |
| `infected_file` | Infested host units = host × occurrence / 100 (Section 6) | trap data + host map |

CDL codes used (checked against the 2023 CDL attribute table): corn 1, 12, 13,
225, 226, 228, 237, 241; cotton 2, 232, 238, 239; sorghum 4, 234, 235, 236;
soybean 5, 26, 239, 240, 241, 254; peanut 10; tomato 54. Double crops count
toward both crops.

**Host crops.** Corn (field and sweet) is the main host; later-season hosts
include cotton, soybean, sorghum, peanut, tomato (Reay-Jones 2019; Dorman et al.
2021; Santos et al. 2023; Huseth et al. 2024). rpops 3.0 supports **multiple
host pools** (`host_files` + `competency_table` + `pest_host_table`), so give
each crop its own raster and a relative competency (corn > cotton/soybean …).
Competency values **TBD** (literature, or calibrate).

**Host phenology.** CEW prefers corn at silking, then moves to other crops as corn
dries down. PoPS host maps are fixed within a run. Two ways to handle this:
- fold crop attractiveness into the weekly coefficient
  (`coefficient = temperature × host phenology`); this is the simplest, but the
  coefficient is per cell, not per host;
- or run season segments with different host/competency tables (see 5.3).

**Resolution.** CDL is 30 m. Aggregate to a model grid (sum host pixels per cell).
CEW moves from km scale (local foraging) to hundreds of km (migration). Suggested
starting point: 1 km for NC-only; 3–5 km for a multi-state domain. **TBD**,
depends on trap density and run time.

## 3. Temperature → weather coefficient

### 3.1 What the coefficient means

The PoPS weather coefficient scales β (reproduction) and establishment, per cell
per time step, in [0, 1]. For an insect developing in degree-days, read it as
**"share of maximum possible development completed this week"**:

```
DD_day   = degree-days for the day, base T_low, horizontal cutoff T_high
DD_week  = sum of DD_day over the 7 days of the time step
coef     = DD_week / (7 × (T_high − T_low))        # 0 when cold, 1 at max development rate
```

With this form, β is the disperser output of one infested host unit in a week of
maximum development; cooler weeks produce proportionally fewer moths.

**Decided (2026-12-10): thresholds from Hartstack et al. (1976)**, the MOTHZV-2
*Heliothis* simulation model (USDA ARS-S-127, field studies at College Station,
TX), as listed in the UC IPM corn earworm phenology model (updated 03/2026):

| Item | Value |
| --- | --- |
| Lower threshold | 12.6 °C (54.7 °F) |
| Upper threshold | **33.3 °C (91.9 °F)** |
| Method | single sine, **intermediate cutoff** |
| Egg → adult | 422.3 DD (°C) |
| Adult → adult (incl. pre-oviposition, 62.6 DD) | 484.9 DD (°C) |

Other sets on the same UC IPM page: Coop et al. (1993) 12.5 °C lower, no upper
threshold; Butler (1976) about 12.3 °C lower and 34.0 °C upper on corn
(horizontal cutoff recommended). Wallace et al. (2025) use 12.5 °C. The 0.1 °C
difference in the lower threshold is negligible; we use the Hartstack pair
because the upper threshold and generation DD come from the same study.

**Intermediate cutoff** means degree-days above 33.3 °C are *subtracted*, so
very hot hours slow development instead of being capped (horizontal) or
ignored. The maximum daily DD is therefore 33.3 − 12.6 = 20.7, reached only
when temperature sits at 33.3 °C all day.

So the coefficient is

```
coef_week = DD_week / (7 × 20.7) = DD_week / 144.9
```

Notes on the scaling:
- In practice the coefficient never reaches 1. A day with Tmin 22 °C, Tmax 33 °C
  gives about 14.9 DD, i.e. about 0.72. This is fine: β is "dispersers per
  infested host per week at the maximum development rate", and calibration
  absorbs the scale.
- Alternative: divide by the 99th percentile of weekly DD in the domain, so peak
  summer weeks sit near 1. This makes β easier to interpret but ties the
  scaling to the years used. Keep the theoretical maximum unless β estimates
  look strange.
- Implemented in `R/fn_temperature_coefficient.R` (`degree_days(...,
  cutoff = "intermediate")`, verified against numerical integration of the
  daily sine curve).

**Alternative (nonlinear).** Replace the linear DD rate with a fitted development
rate curve, r(T) (e.g. Brière), normalized so max r = 1. This lets very hot weeks
lower the coefficient instead of only capping it. Worth testing once the linear
version runs.

Weather input: Daymet (1 km daily Tmin/Tmax, already used by Wallace et al.)
or PRISM (4 km). Output: one coefficient raster layer per weekly time step,
stacked in a single GeoTIFF (`temperature_coefficient_file`).

### 3.2 Generation time (multivoltinism)

PoPS has no explicit life stages, but it has an **SEI** model type: newly infested
hosts sit in "exposed" for `latency_period` time steps before they produce
dispersers. For CEW: **latency = egg-to-adult development time**, so each
generation becomes one E → I cycle.

```
latency_weeks ≈ ceiling( DD_per_generation / median weekly DD during the season )
```

- `DD_per_generation`: **422.3 DD** egg → adult (Hartstack et al. 1976). The new
  adults then disperse; 484.9 DD adult → adult if pre-oviposition is included.
- Check with 2015 Daymet at four trap sites (single-pixel extraction, intermediate cutoff):

  | Site | Annual DD | Generations (÷ 422.3) | Peak weekly coef | Median Jun–Aug weekly DD | Latency (weeks) |
  | --- | --- | --- | --- | --- | --- |
  | Louisiana 32.1° N | 2968 | 7.0 | 0.79 | 103 | 5 |
  | Tennessee 35.8° N | 2222 | 5.3 | 0.76 | 91 | 5 |
  | Pennsylvania 40.5° N | 1340 | 3.2 | 0.56 | 65 | 7 |
  | Wisconsin 43.3° N | 1097 | 2.6 | 0.52 | 51 | 9 |

  The intermediate and horizontal cutoffs differ only in the South (Louisiana
  peak 0.79 vs 0.83; 80 days above 33.3 °C there vs 0–1 in PA/WI).
- Limitation: `latency_period` is a single integer number of time steps; it does
  not change with temperature or place. Over the eastern US the egg-to-adult time
  ranges from about 5 weeks (Gulf Coast) to 9 weeks (upper Midwest) in summer.
  A single value will be wrong somewhere; 6 weeks is a reasonable compromise to
  start with, but this is one of the stronger arguments for extending pops-core. In warm weeks the coefficient still speeds up
  reproduction, but the lag is fixed. Options:
  1. use one latency per region/season (calculated from the climatology above);
  2. run season segments with different latencies (warm midsummer vs. spring);
  3. later, extend pops-core to accumulate thermal time per exposed cohort.

The adult flight peaks in trap data (one per generation) are a direct check: the
simulated I-curve per trap cell should reproduce the spacing of flight peaks.

### 3.3 Overwintering and the yearly reset

- `use_overwinter_survival` + `overwinter_survival_rates_file` (rpops 3.0): a
  0–1 raster applied once a year. Build it from winter temperature (and soil
  conditions; Dillard et al. 2023; Schardong et al. 2024). The continental
  overwintering gradient in Lawton et al. (2022) is a useful reference.
- `use_lethal_temperature`: a simpler alternative (kill infestation in cells
  below a threshold in a given month).
- Starting infestation each year: either (a) the survivors of the previous
  season × overwintering survival, or (b) early-season trap catches in the
  southern part of the domain. The domain **must include the overwintering source
  areas**, because PoPS has no immigration from outside the grid.

### 3.4 Precipitation / soil moisture (optional)

Pupation success depends on soil moisture and type (Dillard et al. 2023;
Schardong et al. 2024). If needed, add it as `precipitation_coefficient_file`;
PoPS multiplies it with the temperature coefficient.

## 4. Season and time step

- `time_step = "week"` to match trap data.
- `season_month_start`/`season_month_end`: e.g. 3–11; **TBD** from first/last
  non-zero trap weeks.
- `output_frequency = "week"` so each simulated week can be compared with traps.

## 5. Wind → von Mises μ and κ

### 5.1 What pops-core does (verified in source)

From `pops-core/include/pops/radial_kernel.hpp` and `utils.hpp`:
- θ ~ von Mises(μ, κ), then `row -= d·cos θ / ns_res`, `col += d·sin θ / ew_res`.
  So θ is a **compass bearing (0 = north, clockwise)** and it is the
  direction the moth **travels to**.
- μ comes from `natural_dir`, which accepts only 8 compass points
  (`N, NE, E, SE, S, SW, W, NW`, i.e. 0, 45, … 315°) or `NONE` (κ forced to 0).
- κ (`natural_kappa`) is one scalar. rpops's ABC proposes κ in roughly 0–5.
- In rpops both are **fixed for a whole run** (one value per species). The same
  applies to `anthropogenic_dir`/`anthropogenic_kappa` for the long-distance
  kernel.

### 5.2 From wind data to μ and κ

**Which winds.** CEW emigrates at night: radar shows take-off starting ~0.5 h
after sunset, peak density ~1.25 h after sunset, a mean flight altitude of ~400 m
AGL, and peak density at ~400–600 m, often in the low-level jet (Westbrook 2010).
Jones et al. (2019) describe migration at 400–800 m with tailwinds. So use:
- winds at ~400–800 m AGL: ERA5 hourly **925 hPa** (or 950–900 hPa) u/v, or
  NARR at a similar level. 10 m surface winds are a poor proxy;
- only **flight hours**: about sunset to sunset + 4 h (**TBD**);
- optionally only **flight nights**: dusk temperature above a flight threshold,
  no heavy rain (**TBD**).

**μ (direction).** Average the u/v vectors over all flight hours in the week
(per cell, or over the domain), then

```
mu_deg = atan2(mean_u, mean_v) in degrees, mod 360     # bearing the air moves TOWARD
```

Note: meteorological "wind direction" is where the wind comes **from**. A
"southerly" (from 180°) wind carries moths toward 0° (north). Convert with
`to = (from + 180) %% 360`. With u/v components, `atan2(u, v)` already gives the
"to" bearing.

### 5.2a Estimating μ and κ statistically

**Why a von Mises fit to wind directions is the right estimate.** PoPS draws a
direction independently for every dispersal event. If dispersal happens during
flight hours and moths go roughly where the air goes, then the set of
"toward" bearings during flight hours *is* a sample from the distribution PoPS
needs. Fitting a von Mises to that sample by maximum likelihood gives μ and κ
directly (Fisher 1993, ch. 4):

```
theta_i = bearing the wind blows TOWARD in flight hour i     # atan2(u_i, v_i)
C = mean(cos theta_i),  S = mean(sin theta_i)
mu_hat  = atan2(S, C)                                        # circular mean direction
R_bar   = sqrt(C^2 + S^2)                                    # 0 = no preferred direction, 1 = all identical
kappa_hat = A1inv(R_bar)                                     # solves I1(k)/I0(k) = R_bar
```

Practical points:
1. **Small samples overestimate κ.** Apply the Best & Fisher (1981) correction:
   if κ̂ < 2, κ* = max(κ̂ − 2/(nκ̂), 0); else κ* = (n−1)³κ̂/(n³+n).
2. **Hours are not independent.** Winds within one night are nearly the same, so
   the effective sample size is closer to the number of nights. Get confidence
   intervals with a **night-block bootstrap** (resample whole nights), and run
   the Rayleigh test (is there any preferred direction?) with n = number of
   nights.
3. **Weighting.** Each flight hour counts once by default ("each hour is one
   dispersal opportunity"). Optional: weight by wind speed (strong-wind nights
   move more moths farther), or later by an estimate of moth flux (e.g. nights
   above a temperature threshold, or radar-derived density).
4. **Check for two directions.** Spring flow is mostly northward and autumn flow
   southward. Pooled over a whole season these partly cancel: R̄ and κ drop, and
   μ may point somewhere uninformative. Fit spring and autumn separately and
   compare. If they differ a lot, a single PoPS run per season is a poor fit,
   and that is the argument for season segments.
5. **Wind vs. moth displacement.** Moths are not passive: airspeed is about
   3.5–4.5 m/s and they often fly at an angle to the wind (Westbrook 2010).
   In strong winds the track is close to the wind; in light winds it is not. So
   the wind-based κ is an *upper bound / prior*. Use the bootstrap interval as
   the calibration prior for κ in ABC, and fix μ from the data.
6. **rpops rounding.** μ is snapped to the nearest of 8 compass points (up to
   ±22.5° error). The bootstrap shows how often each compass point is chosen;
   if it is split (e.g. 55 % N, 45 % NE), calibrate both.

Implemented in `R/fn_wind_vonmises.R`: `vonmises_mle()`, `season_vonmises()`
(night-block bootstrap, Rayleigh test, compass-point shares) and
`weekly_vonmises()`. Simulation check: κ = 0.5, 1, 2, 4 and μ = 30° are
recovered within a few percent with n ≥ 200.

Optional strength adjustment (not used by default): κ × min(1, mean speed /
v_ref), with v_ref about the moth airspeed.

### 5.2b Which wind data

| Product | Grid | Time | Levels | Years | Access | Notes |
| --- | --- | --- | --- | --- | --- | --- |
| **ERA5 (recommended)** | 0.25° (~28 km) | hourly | 1000, 975, 950, **925**, 900 hPa … | 1940–present | Copernicus CDS (free account; R package `ecmwfr`) | Hourly matches the sunset → +4 h flight window; reanalysis, consistent over all trap years |
| NARR | 32 km | 3-hourly | pressure levels incl. 925 hPa | 1979–present | NOAA PSL (no account) | Coarser in time: only 1–2 values per flight window |
| HRRR | 3 km | hourly | many | 2014–present | AWS/Google archive | Resolves the low-level jet best, but huge and misses 2008–2013 |
| Surface (10 m) | — | — | — | — | — | Not suitable: moths fly at 400–800 m |

Recommendation: **ERA5 hourly u/v at 925 hPa** (about 750 m above sea level,
i.e. roughly 500–750 m above ground over the coastal plain and Midwest, inside the
400–800 m flight layer), with 950 hPa as a check. Over the Appalachians 925 hPa
is close to or below the ground, so 900–850 hPa there, or ERA5 model levels, if
that matters. Flight hours from sunset times (computed from lat/lon and date,
e.g. with `suncalc`).

For a single PoPS value: pool flight hours over the season months and
calibration years, over the domain (or over the southern source region, where
long-distance movement starts), and fit as above.

Wind speed mainly controls **distance**, not direction. In PoPS distance comes
from the kernel scale (α), which is also fixed per run. A later extension could
scale α by nightly displacement (speed × flight duration).

The prototype in `R/fn_wind_vonmises.R` implements these steps and snaps μ to
the 8 compass points rpops accepts.

### 5.3 Getting time-varying wind into rpops

**Decided (2026-12-10): for now, use wind as PoPS currently does** (one
`natural_dir` and one `natural_kappa` per run), estimated as in 5.2a. The
options below are for later.

Because rpops takes one direction and one κ per run, options from easiest to most
flexible:

1. **Season segments.** Split the season into periods with steady regimes (e.g.
   spring northward movement, midsummer, fall southward return). Run rpops for
   each segment with its own μ/κ, using the end state of one as the start of the
   next. Weekly segments are possible but slow, especially inside ABC.
2. **Two kernels.** Use the natural kernel for local, non-directional movement
   (`natural_dir = "NONE"`) and the anthropogenic (long-distance) kernel slot for
   wind-borne migration with direction and κ. Still static per run, but it
   separates local foraging from directional migration, which matches CEW
   biology.
3. **Extend pops-core.** The C++ von Mises already takes μ in radians, so the
   change is to accept a time series of (μ, κ) per step, and possibly a raster
   of μ/κ for spatially varying wind. This is the cleanest option. PoPS is
   developed at NCSU's Center for Geospatial Analytics, so it is worth asking the
   developers before forking.

Also note: a single μ/κ for the whole grid is only reasonable for a small
domain. Over a multi-state domain, wind varies in space, which argues for
option 3.

## 6. Linking trap counts to the model (calibration and validation)

- **Trap data.** Lawton et al. (2022), Dryad doi:10.5061/dryad.m0cfxpp5x:
  98,023 weekly sums, 2,094 locations, 1981–2021, 86 % pheromone traps.
  Counts: median 1, 90th percentile 67, 99th percentile 657; 41 % zeros; about
  10 % of trap-weeks ≥ 70. Model years with host maps: **2008–2021** (CDL starts
  2008).
- **Occurrence rasters (decided 2026-12-10):** `cew_<year>.tif`, 52 weekly
  layers on the 1 km grid (`scripts/01_prep_traps.R`):
  - NA = no trap observation; 0 = trap checked, 0 moths; otherwise 1–100.
  - Weeks start on 1 January; days 365–366 fold into week 52.
  - Several traps in one cell-week: mean count.
  - **Count → 0–100 (decided 2026-12-10):**
    `round(100 × min(count, 70) / 70)`, so 70 moths/week (10/night, the spray
    threshold) = 100 = host fully infested, and counts scale linearly below that.
    Any non-zero catch is at least 1. (The script keeps `count_mode = "cap"`, the raw
    count capped at 100, as an option.)
- **From occurrence to PoPS infected hosts.** PoPS needs infested host units
  ≤ host units in every cell. With hosts as percent cover (1–100):

  ```
  infected = round(host × occurrence / 100)    # host units infested
  percent of host infested = infected / host × 100 ≈ occurrence
  ```

  Consequences to check: a trap in a cell with 0 % host can't hold an
  infestation (infected = 0 whatever the count), and small host shares round to 0
  infested units. Count how many trap cell-weeks this affects once host maps
  exist.
- **Trap type.** Pheromone traps catch males only and differ in efficiency from
  blacklight traps. All three types are kept for now; filtering to pheromone only
  is a one-line change.
- **Comparison mask.** Only cells with traps (or trap catchment buffers) have
  observations. Use the rpops `mask` so metrics are computed only there.
- **Metrics available in rpops calibrate/validate:** quantity, allocation and
  configuration disagreement, accuracy, precision, recall, specificity, MCC, RMSE,
  distance difference, odds ratio.
### 6.1 Rolling calibration and validation (decided 2026-12-10)

**The parameters calibrated on year t are used to forecast year t+1, and that
forecast is the validation.** Then year t+1 is calibrated and forecasts t+2,
and so on:

```
calibrate 2008 ──posterior──▶ forecast 2009 = validation 2009
      │ (prior)
calibrate 2009 ──posterior──▶ forecast 2010 = validation 2010
      │
     ...
calibrate 2020 ──posterior──▶ forecast 2021 = validation 2021 (only 55 trap cells)
```

- **Prior for year t** (`cumulative_prior = TRUE`, default): the posterior of
  year t−1, weighted by the number of observations behind it. rpops does the
  Bayesian update itself: with `prior_number_of_observations` = n_prior and
  `number_of_observations` = n_t, the prior weight is n_prior / (n_prior + n_t)
  (Jones et al. 2021). With `cumulative_prior = FALSE`, every year starts from the
  same uninformative prior, so year t's parameters come from year t alone.
- **Calibration** (`scripts/02_calibrate.R`): ABC (generation size 1000, 7
  generations) over β, natural distance scale, percent natural dispersal and
  long-distance scale; κ is added once the wind direction is set. Success
  metric: MCC on presence/absence of infested hosts at observed cell-weeks.
- **Validation** (`scripts/03_validate.R`): 100 stochastic runs of year t+1
  with year t's posterior (means + covariance), then `validate()` compares each
  weekly output with `infected_<t+1>.tif`. Output: metrics per week per forecast
  year, plus a summary across years.
- **Weekly forecast rasters** (`R/fn_pops_outputs.R`, written for every
  forecast year in `pops_outputs/validation/<t>_to_<t+1>/`, 52 layers, 0–100, NA
  outside the domain):
  - `prob_<year>.tif`: % of runs with at least one infested host unit;
  - `prob_occ<L>_<year>.tif`: % of runs with predicted occurrence ≥ L, where
    occurrence = infected / host × 100 as in `cew_<year>.tif` (`forecast_levels`,
    default L = 100, i.e. ≥ 70 moths/week);
  - `mean_occ_<year>.tif`: mean predicted occurrence across runs.

  These are forecasts made on 1 January and never updated with that year's
  traps, so week w is a w-week-ahead forecast and late-season maps will be broad.
- **Why not rpops's `create_summary_stats_and_stacks()`:** rpops 3.0 writes no
  probability raster; it writes one uncompressed float file per week holding
  every run (~2.6 GB per week, ~137 GB per year at full extent); and its file
  names are unpadded (`pops_ensemble_ts_1, _10, _11, …, _2`), which `validate()`
  pairs with reference layers in `list.files()` order, so with 52 weeks it
  compares simulated week 10 with observed week 2. Our step writes compressed
  8-bit, zero-padded `pops_ensemble_ts_<ww>.tif` for `validate()`, then deletes
  them and the raw run files (`keep_ensembles`, `keep_raw_runs`). Tested on
  synthetic run files: every value matched a direct calculation.
- **Memory:** each SEI run returns every host state (infected, susceptible,
  7 exposed cohorts, …) for all 52 weeks, about 17 GB at full extent, so set
  `number_of_cores` by node memory, not core count.
- rpops call sequence: calibration = `configuration()` → `calibrate()`;
  validation = `configuration()` → `pops_simulate()` →
  `summarise_weekly_runs()` → `validate()`. Configs are YAML files
  written by `R/fn_pops_config.R`, with the same fields as rpops's own example
  config.
- Each simulated year runs 1 Jan → 30 Dec in 52 weekly steps, matching the 52
  layers of the reference raster. **Not yet confirmed with rpops**: that this
  start/end pair gives exactly 52 outputs. Check on the first run.

### 6.2 Starting infestation (open)

Each simulated year needs a starting infestation (`start_<year>_<method>.tif`):

| Method | Source | Starting cells per year | Notes |
| --- | --- | --- | --- |
| `early_season` | max over weeks 1–12 of the same year | 0–19; none in 2011, 2014, 2016, 2017 | Too sparse; also uses the forecast year's own early data |
| **`previous_fall`** (default) | max over weeks 36–52 of the previous year | 78–226 before the latitude cut | Needs 2007 traps for 2008 (added); host map for 2007 = 2008 CDL |

**Decided 2026-12-10: only southern-zone traps seed the start** (`start_zones = 2`
in `config/pops_settings.R`; this replaces the earlier 40° N cutoff, now
`start_max_lat = NULL`). The zone used is the one recorded for the trap in the
year of the seeding catches, because zones change from year to year at 147 trap
locations (60 move in or out of the southern zone). Start cells per year (fall
catches at southern traps, max over weeks 36–52 of the previous year):

| Start year | 2008 | 2009 | 2010 | 2011 | 2012 | 2013 | 2014 | 2015 | 2016 | 2017 | 2018 | 2019 | 2020 | 2021 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| All fall catch cells | 252 | 226 | 179 | 179 | 78 | 176 | 120 | 82 | 87 | 83 | 91 | 105 | 89 | 96 |
| Southern start cells | 51 | 44 | 41 | 28 | 8 | 38 | 14 | 16 | 23 | 29 | 42 | 45 | 27 | 34 |

These counts are cells with a catch; cells with too little host will drop out
once the host maps exist. 2012 starts from only 8 cells.

**Overwintering zones in the trap data.** `Lawton_etal_data.csv` assigns each trap
to a zone (`zone_30y`: 2 = southern range, 1 = transitional, 0 = northern limits;
Lawton et al. 2022, from ERA5-Land mean minimum Dec–Feb soil temperature at
0–28 cm: > 5 °C, 0–5 °C, < 0 °C). The southern range is the source population
for transitional and northern traps, so the start should come from the southern
zone only, and everything north of it should start empty and fill by dispersal.
The 40° N cutoff does not match the zones (43 % of transitional sites are south
of 40° N). Options, from simplest:
1. Previous-fall catches at southern-zone traps only (`zone_30y == 2`); can be
   run now.
2. A gridded yearly zone/survival map from ERA5-Land soil temperature: seed host
   cells in the southern range, partial survival in the transitional zone,
   none in the north.
3. Option 2 for where, plus the previous fall's southern catch level for how many.
4. Carry the simulated end of year t through winter (with survival) as the start
   of t+1.

Option 1 is now the default; option 2 or 3 is the target. Validation metrics should
be reported by zone (south = local growth, transitional/north = dispersal).

### 6.3 Known issues

- **Catches lost to rounding.** infected = round(host × occurrence / 100) is 0
  when both are small (e.g. 3 % host × occurrence 10 = 0.3), so a cell-week with
  moths caught counts as an absence. `01_prep_infected.R` reports these per year
  (`lost_catches` in `n_observations.csv`). In a synthetic-host test it was 20 of
  171 catches.
- **Single latency** for the whole domain (Section 3.2).

### 6.4 Weekly calibration and forecasting (target design, after the yearly runs)

**Decided 2026-12-10: run the yearly scheme (Section 6.1) first; weekly is the
target design.** Weekly means calibrate on week w, forecast week w+1, and
validate against week w+1's traps. It answers the operational question (what
will traps catch next week, relative to the 70 moths/week threshold?), lets wind
change every week, and only needs the overwintering start once per season. The
yearly runs come first because they work in rpops as it is, with latency, and
they test the inputs end to end; their posterior can be the first prior of each
weekly season.

How it works:
- **One run per week.** Calibrate on week w (or the last 3–4 weeks, because one
  week has only ~100 trap cells), forecast week w+1, and compare with week w+1's
  traps. About 35 active weeks × 13 years ≈ 450 calibrations; run as Hazel job
  arrays, in order within a season.
- **Wind per week.** Each run covers one week, so rpops's single direction and κ
  per run is no longer a limit: use each week's μ and κ from
  `weekly_vonmises()` (Section 5.2a).
- **State carried between weeks.** Each week starts from the previous week's
  simulated infested and exposed maps, corrected where the new week's traps
  were observed. Start simple (overwrite trap cells with observations); the
  principled version is a particle filter (weight each stochastic run by its fit
  to the new week, then resample), which updates state and parameters together.
- **Prior discounting.** rpops weights the prior by n_prior / (n_prior + n_w);
  after ~20 weeks the prior would get ~95 % of the weight and parameters would
  stop moving. Cap or discount n_prior (e.g. count only the last 4–8 weeks) so
  β and dispersal can follow the season.
- **Validation.** Skill at 1-, 2- and 4-week leads against a persistence
  baseline (next week = this week), reported by overwintering zone. Every step
  for week w+1 may use only data from week w and earlier.

**Latency breaks short restarts (checked in pops-core source, `host_pool.hpp`
`step_forward()`).** pops-core keeps exposed hosts as a vector of latency + 1
cohorts, oldest at the front. Exposed hosts become infected only when the step
counter is ≥ the latency period, and the counter starts at 0 in every rpops run.
rpops also puts a restart's exposed layer in the youngest slot
(`exposed[[latency_period + 1]]` in `configuration.R`). So in an SEI run that
lasts one week, nothing exposed ever becomes infected, and the cohort rotation
moves the oldest cohort to the youngest position. rpops can pass and return the
full cohort list internally (`pops.cpp`), but the step check still blocks it.

Options:
1. **SI model for the weekly runs (start of the weekly phase).** No latency: the state is just
   the infested map, so a one-week restart is exact. Generation timing comes
   from the temperature coefficient and from correcting the state with each
   week's traps.
2. **Fix pops-core** so a run can start with cohorts already in place (e.g. a
   step offset, or infect from the oldest cohort whenever it is non-empty). This
   is a small change and the proper fix; PoPS is developed in the same lab, so
   propose it upstream.
3. Restart each week from a checkpoint at least one latency period back. This
   drops everyone exposed at the checkpoint, so it isn't recommended.

## 7. Proposed repository layout

```
cew_pops/
├── R/                          # reusable functions (sourced by scripts)
│   ├── fn_grid.R               # 1 km eastern-US template, PoPS weeks, stack writer
│   ├── fn_temperature_coefficient.R
│   └── fn_wind_vonmises.R
├── scripts/
│   ├── 01_prep_traps.R         # weekly counts → cew_<year>.tif, 2007–2021 (done)
│   ├── 01_prep_hosts.R         # CDL → host_<year>.tif, all_hosts_<year>.tif, total_populations.tif (run on Hazel)
│   ├── 01_prep_weather.R       # Daymet → temp_coef_<year>.tif; overwinter survival (next)
│   ├── 01_prep_wind.R          # ERA5 → season mu/kappa (next)
│   ├── 01_prep_infected.R      # occurrence × host → infected_<year>.tif, start rasters, n_observations.csv
│   ├── 02_calibrate.R          # calibrate year t (prior = posterior t−1)
│   └── 03_validate.R           # forecast t+1 with posterior t, weekly forecast rasters, compare with t+1 traps
├── R/fn_pops_inputs.R, R/fn_pops_config.R   # infected/start rasters; rpops YAML configs
├── R/fn_pops_outputs.R         # weekly forecast rasters (probability, exceedance, mean)
├── config/paths.R              # data locations (Mac /Volumes or Hazel /rs1)
├── config/pops_settings.R      # years, latency, kernels, start method, ABC sizes
└── docs/model_design.md
```

Data locations (`config/paths.R`):
- traps: `cmjone25/Data/Original/pest-occurrence/corn_earworm/.../Lawton_etal_data.csv`
- CDL: `cmjone25/Data/Raster/USA/landcover/<year>_30m_cdls/`
- Daymet: `rs1/.../cmjone25/Data/Original/Daymet/{tmin,tmax,...}/` (one 11 GB
  NetCDF per variable per year; reading full years over the network is slow, so
  run the weather prep on Hazel)
- outputs: `rs1/.../cmjone25/Data/Raster/USA/pops_casestudies/corn_earworm/`,
  new files under `pops_inputs/` and `pops_outputs/`, kept apart from the earlier
  `abundance/`, `gdd/`, `corn_rast/`, etc.

Raw data stay on research storage; the repo holds code and docs only.

## 8. Open decisions

Decided: 1 km Daymet grid over CONUS east of 100° W; Hartstack et al. (1976)
thresholds (12.6/33.3 °C, intermediate cutoff, 422.3 DD egg → adult); wind as
PoPS currently does it; occurrence and host raster formats (Sections 2 and 6),
including 70 moths/week = 100 for occurrence; rolling calibration/validation
(calibrate year t, forecast and validate year t+1, 2008 → 2021; Section 6.1);
yearly runs first, weekly calibration and forecasting as the target design
(SI model for weekly runs until pops-core can restart with exposed cohorts;
Section 6.4); starting
infestation from previous-fall catches at southern-zone traps (Section 6.2).

Still open:
1. Trap types to keep (all vs. pheromone only).
2. Host competency values per crop.
3. Wind product (ERA5 925 hPa recommended), flight-hour window, and whether to
   pool the whole season or fit spring/autumn separately.
4. Latency (SEI) value: one number for the whole domain (about 6 weeks) or calibrated.
5. Starting infestation: when to replace the southern-trap start (now the
   default) with a gridded zone/survival map (Section 6.2).
6. Whether each year's prior is the previous posterior (default) or uninformative.

## References (Zotero library)

- Dillard et al. (2023) *H. zea* in-season and overwintering pupation response to soil type.
- Dorman et al. (2021) Soybeans as a non-Bt refuge for *H. zea* in maize-cotton agroecosystems.
- Huseth et al. (2024) Linking corn earworm populations and management to landscapes across North America.
- Jones C.M. et al. (2019) Movement ecology of pest *Helicoverpa*. *Annu. Rev. Entomol.* 64:277–295.
- Jones C.M. et al. (2021) Iteratively forecasting biological invasions with PoPS. *Front. Ecol. Environ.* 19:411–418.
- Lawton et al. (2022) Pest population dynamics are related to a continental overwintering gradient.
- Meentemeyer et al. (2011) Epidemiological modeling of invasion in heterogeneous landscapes (SOD).
- Pickard et al. (2017) Comparing quantity, allocation and configuration accuracy of multiple land change models.
- Reay-Jones (2019) Pest status and management of corn earworm in field corn in the US.
- Santos et al. (2023) Factors affecting population dynamics of *H. zea* in a mixed landscape.
- Schardong et al. (2024) *H. zea* pupal success and adult eclosion across soil type and moisture.
- Thornton et al. (2022) Daymet v4 R1.
- Wallace et al. (2025) Forecasting interannual abundance of *H. zea*. *Environ. Entomol.* 54:378–385.
- Westbrook (2010) Long-distance migration in *Helicoverpa zea*: what we know and need to know.

Not in the library (cited secondhand, worth adding):
- Hartstack A.W. Jr., Hollingsworth J.P., Ridgway R.L., Lopez J.D. (1976) MOTHZV-2: a computer simulation of *Heliothis zea* and *virescens* population dynamics. User manual. USDA ARS-S-127. Thresholds as listed by UC IPM: https://ipm.ucanr.edu/weather/phenology-models-description/corn-earworm-cotton-bollworm-tomato-fruitworm/ (updated 03/2026).
- Coop L.B., Croft B.A., Drapek R.J. (1993) Model of corn earworm development, damage, and crop loss in sweet corn. *J. Econ. Entomol.* 86:906–916.
- Butler G.D. Jr. (1976) Bollworm: development in relation to temperature and larval food. *Environ. Entomol.* 5:520–522.
- Lindsey & Newman (1956).
- Best D.J., Fisher N.I. (1981) The bias of the maximum likelihood estimators of the von Mises–Fisher concentration parameters. *Commun. Stat. Simul. Comput.* 10:493–502.
- Fisher N.I. (1993) *Statistical Analysis of Circular Data*. Cambridge University Press.
- Zar J.H. (1999) *Biostatistical Analysis*, 4th ed. (Rayleigh test approximation).
- Lawton D. (2022) *Helicoverpa zea* weekly catches. Dryad, doi:10.5061/dryad.m0cfxpp5x.
