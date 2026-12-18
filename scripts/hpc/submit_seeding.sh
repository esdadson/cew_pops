#!/bin/bash
# Submit the seeding scenario comparison on Hazel (Slurm). Run from a Hazel login
# node in the repo root; it only calls sbatch, all R code runs in the jobs:
#   bash scripts/hpc/submit_seeding.sh
# One-time setup first: the conda env (scripts/hpc/cew_pops_env.yml) and
# bash scripts/hpc/install_pops.sh, both on the login node.
# Optional settings (environment variables, passed on to the jobs):
#   FIRST, LAST              calibration years (default 2008-2010; forecasts FIRST+1..LAST+1)
#   CEW_GENERATION_SIZE      ABC proposals kept per generation (default 100)
#   CEW_GENERATIONS          ABC generations (default 5)
#   CEW_VALIDATION_RUNS      stochastic forecast runs (default 50)
#   CEW_LATENCY, CEW_MORTALITY_LAG  latency and weeks before mortality starts (default 2 and 3)
#   CEW_MORTALITY_RATE       weekly mortality of infested units after the lag (default 0.5; 0 = off)
#   CEW_TEMP_REF_DD          degree-days per day that give a temperature coefficient of 1 (default 10)
#   CEW_SUCCESS_METRIC       rpops calibration metric (default "mcc and RMSE")
#   CEW_RUN_LABEL            output sub-folder (default
#                            abc<size>x<gens>_lat<L>_lag<K>_mort<M>_ref<T>_<metric>)
# e.g. FIRST=2008 LAST=2012 CEW_GENERATION_SIZE=200 bash scripts/hpc/submit_seeding.sh
#
# The 5 km inputs for every year FIRST-1..LAST+1 must already exist in
# pops_test/east_5km/pops_inputs (scripts/test_small_area.R east5km and
# east5km_2011 with "inputs"; add a preset for later years).

set -euo pipefail
cd "$(dirname "$0")/../.."
mkdir -p logs
source scripts/hpc/check_env.sh     # fail now, not after the queue, if PoPS is missing
prep=$(sbatch --parsable --export=ALL scripts/hpc/seeding_prep.slurm)
main=$(sbatch --parsable --export=ALL --dependency=afterok:${prep} scripts/hpc/seeding.slurm)
echo "submitted prep job ${prep} and scenario array ${main} (runs after ${prep} succeeds)"
echo "logs: logs/cew_seeding_prep_${prep}.log, logs/cew_seeding_${main}_<0-2>.log"
