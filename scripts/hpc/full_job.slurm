#!/bin/bash
# One step of the full 1 km pipeline. Submitted by scripts/hpc/submit_full.sh,
# which sets the job name, resources, log file and dependencies on the sbatch line:
#   sbatch [--array=0-N --export=ALL,YEAR0=2008] full_job.slurm <R script> [args]
# In an array task the year (YEAR0 + task id) is passed to the R script.
#
#SBATCH --job-name=cew_full
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.log

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
source scripts/hpc/r_env.sh          # R + packages from the conda env

SCRIPT=$1; shift
if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
  set -- "$(( ${YEAR0:?YEAR0 must be set for array jobs} + SLURM_ARRAY_TASK_ID ))" "$@"
fi
# rpops workers = the cores Slurm gave this job (calibration and forecasts)
export CEW_CORES=${SLURM_CPUS_PER_TASK:-1}
export CEW_VALIDATION_CORES=${SLURM_CPUS_PER_TASK:-1}

echo "$(date '+%F %T') $(hostname) job ${SLURM_JOB_ID} cpus=${CEW_CORES} mem=${SLURM_MEM_PER_NODE:-?}MB:" \
     "Rscript ${SCRIPT} $*"
echo "  label=${CEW_RUN_LABEL:-default} years=${CEW_FIRST_YEAR:-2008}-${CEW_LAST_YEAR:-2021}" \
     "ABC=${CEW_GENERATION_SIZE:-100}x${CEW_GENERATIONS:-7} forecast runs=${CEW_VALIDATION_RUNS:-50}" \
     "treatment efficacy=${CEW_TREATMENT_EFFICACY:-0.6}"
Rscript "${SCRIPT}" "$@"
echo "$(date '+%F %T') done"
