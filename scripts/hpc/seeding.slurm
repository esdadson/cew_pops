#!/bin/bash
# Rolling calibrate -> forecast runs of the spring seeding scenarios
# (scripts/test_seeding.R), one Slurm array task per scenario:
#   0 = fallspring, 1 = spring, 2 = fltx
# Each task calibrates FIRST..LAST in turn (prior for year t = posterior of t-1)
# and forecasts the year after each one.
#
# Submit with scripts/hpc/submit_seeding.sh, which first builds the shared
# trimmed inputs in one job, so the array tasks never write the same file.
# Outputs: <corn_earworm>/pops_test/east_5km/pops_outputs/seeding/<label>/<scenario>/
#
# Memory: each rpops worker holds ~4.5 GB on the 5 km grid, so --mem should be
# at least ~5 GB x --cpus-per-task.
#
#SBATCH --job-name=cew_seeding
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=0-2
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%x_%A_%a.log
# QOS normal allows up to 4 days; add --qos=long (up to 10) above that.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
# R + packages from the conda env (scripts/hpc/cew_pops_env.yml, install_pops.sh)
source scripts/hpc/r_env.sh

SCENARIOS=(fallspring spring fltx)
SC=${SCENARIOS[$SLURM_ARRAY_TASK_ID]}
export CEW_GENERATION_SIZE=${CEW_GENERATION_SIZE:-100}
export CEW_GENERATIONS=${CEW_GENERATIONS:-5}
export CEW_VALIDATION_RUNS=${CEW_VALIDATION_RUNS:-50}
export CEW_CORES=${SLURM_CPUS_PER_TASK}
export CEW_LATENCY=${CEW_LATENCY:-2}
export CEW_MORTALITY_LAG=${CEW_MORTALITY_LAG:-3}
export CEW_MORTALITY_RATE=${CEW_MORTALITY_RATE:-0.5}
export CEW_TEMP_REF_DD=${CEW_TEMP_REF_DD:-10}
export CEW_SUCCESS_METRIC="${CEW_SUCCESS_METRIC:-mcc and RMSE}"
METRIC_TAG=$(echo "${CEW_SUCCESS_METRIC}" | tr -cd "[:alnum:]" | tr "[:upper:]" "[:lower:]")   # e.g. mccandrmse
export CEW_RUN_LABEL=${CEW_RUN_LABEL:-abc${CEW_GENERATION_SIZE}x${CEW_GENERATIONS}_lat${CEW_LATENCY}_lag${CEW_MORTALITY_LAG}_mort${CEW_MORTALITY_RATE}_ref${CEW_TEMP_REF_DD}_${METRIC_TAG}}

echo "$(date) scenario ${SC}, calibrate ${FIRST:-2008}-${LAST:-2010}, ABC" \
     "${CEW_GENERATION_SIZE} x ${CEW_GENERATIONS}, ${CEW_VALIDATION_RUNS} forecast runs," \
     "${CEW_CORES} cores, latency ${CEW_LATENCY}, mortality ${CEW_MORTALITY_RATE} after" \
     "${CEW_MORTALITY_LAG} weeks, temperature reference ${CEW_TEMP_REF_DD} DD/day," \
     "metric '${CEW_SUCCESS_METRIC}', label ${CEW_RUN_LABEL}"
Rscript scripts/test_seeding.R "${SC}" "${FIRST:-2008}" "${LAST:-2010}"
echo "$(date) done"
