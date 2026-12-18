#!/bin/bash
# Submit the full 1 km calibration -> validation pipeline on Hazel (Slurm).
# Run from a Hazel LOGIN node in the repo root; it only calls sbatch, all R code
# runs inside the jobs:
#   PILOT=1 bash scripts/hpc/submit_full.sh     small test: inputs 2008-2009,
#                                               calibrate 2008 (ABC 10 x 2), forecast 2009
#   bash scripts/hpc/submit_full.sh             everything, 2008-2021
#
# Jobs (each waits for the ones it needs; a failed job cancels nothing else, but
# its dependants never start):
#   cew_hosts    array, one task per year      01_prep_hosts.R        CDL -> 1 km host
#   cew_temp     array, one task per year      01_prep_temperature.R  Daymet -> 1 km coefficient
#   cew_inputs   after both arrays             01_prep_infected.R     infected, starts, references
#   cew_cal_<t>  after cew_inputs / cew_cal_<t-1>   02_calibrate.R t   (chained priors)
#   cew_val_<t+1> after cew_cal_<t>            03_validate.R t        forecast t+1
# Steps whose output files exist skip that work, so the script can be rerun after
# a failure; STEPS=run skips the prep jobs, STEPS=prep submits only them.
#
# Settings (environment variables; defaults in brackets):
#   FIRST, LAST                calibration years [2008, 2021]; forecasts FIRST+1..min(LAST+1, 2021)
#   STEPS                      all | prep | run [all]
#   CEW_GENERATION_SIZE        ABC parameter sets kept per generation [100]
#   CEW_GENERATIONS            ABC generations [7]
#   CEW_VALIDATION_RUNS        stochastic forecast runs [50]
#   CEW_TREATMENT_EFFICACY     share of treated corn earworm removed [0.6]
#   CEW_RUN_LABEL              output folder under pops_outputs/ [full1km_abc<size>x<gens>_trt<eff>]
# Resources are set in the block below; size them from the pilot's seff output.
set -euo pipefail
cd "$(dirname "$0")/../.."
mkdir -p logs
source scripts/hpc/check_env.sh     # fail now, not after the queue, if PoPS is missing

PILOT=${PILOT:-0}
if [ "$PILOT" = "1" ]; then
  FIRST=${FIRST:-2008}; LAST=${LAST:-2008}
  export CEW_GENERATION_SIZE=${CEW_GENERATION_SIZE:-10} CEW_GENERATIONS=${CEW_GENERATIONS:-2}
  export CEW_VALIDATION_RUNS=${CEW_VALIDATION_RUNS:-4}
  export CEW_RUN_LABEL=${CEW_RUN_LABEL:-pilot_abc${CEW_GENERATION_SIZE}x${CEW_GENERATIONS}}
fi
FIRST=${FIRST:-2008}; LAST=${LAST:-2021}; LAST_DATA=2021; STEPS=${STEPS:-all}
export CEW_FIRST_YEAR=$FIRST CEW_LAST_YEAR=$LAST

# --- Resources (per job) ------------------------------------------------------------
# Unmeasured at 1 km: the pilot exists to measure them (seff <jobid>). Calibration
# and forecast memory grow with the number of rpops workers (one R process per core).
HOST_MEM=64G;  HOST_TIME=08:00:00                 # one CDL year, CONUS 30 m
TEMP_MEM=32G;  TEMP_TIME=08:00:00                 # one Daymet year, two variables
INPUT_MEM=64G; INPUT_TIME=1-00:00:00              # all years, 52-week 1 km stacks
if [ "$PILOT" = "1" ]; then
  CAL_CPUS=4;  CAL_MEM=120G; CAL_TIME=2-00:00:00; CAL_QOS=normal
  VAL_CPUS=2;  VAL_MEM=64G;  VAL_TIME=1-00:00:00
else
  CAL_CPUS=16; CAL_MEM=250G; CAL_TIME=4-00:00:00; CAL_QOS=normal   # normal <= 4 days, long <= 10
  VAL_CPUS=8;  VAL_MEM=160G; VAL_TIME=2-00:00:00
fi
# ------------------------------------------------------------------------------------

prep_last=$(( LAST + 1 > LAST_DATA ? LAST_DATA : LAST + 1 ))
n_prep=$(( prep_last - FIRST + 1 ))
JOB=scripts/hpc/full_job.slurm
echo "label ${CEW_RUN_LABEL:-default}: calibrate ${FIRST}-${LAST}, inputs ${FIRST}-${prep_last}, steps ${STEPS}"

dep=""
if [ "$STEPS" != "run" ]; then
  hosts=$(sbatch --parsable --export=ALL,YEAR0=${FIRST} --array=0-$((n_prep - 1)) \
            --job-name=cew_hosts --mem=${HOST_MEM} --time=${HOST_TIME} \
            --output=logs/%x_%A_%a.log ${JOB} scripts/01_prep_hosts.R)
  temp=$(sbatch --parsable --export=ALL,YEAR0=${FIRST} --array=0-$((n_prep - 1)) \
           --job-name=cew_temp --mem=${TEMP_MEM} --time=${TEMP_TIME} \
           --output=logs/%x_%A_%a.log ${JOB} scripts/01_prep_temperature.R)
  inputs=$(sbatch --parsable --export=ALL --dependency=afterok:${hosts}:${temp} \
             --job-name=cew_inputs --mem=${INPUT_MEM} --time=${INPUT_TIME} \
             ${JOB} scripts/01_prep_infected.R $(seq ${FIRST} ${prep_last}))
  echo "prep: hosts ${hosts}, temperature ${temp}, inputs ${inputs}"
  dep="--dependency=afterok:${inputs}"
fi
[ "$STEPS" = "prep" ] && exit 0

for yr in $(seq ${FIRST} ${LAST}); do
  cal=$(sbatch --parsable --export=ALL ${dep} --job-name=cew_cal_${yr} \
          --cpus-per-task=${CAL_CPUS} --mem=${CAL_MEM} --time=${CAL_TIME} --qos=${CAL_QOS} \
          ${JOB} scripts/02_calibrate.R ${yr})
  msg="calibrate ${yr}: ${cal}"
  if [ $(( yr + 1 )) -le ${LAST_DATA} ]; then
    val=$(sbatch --parsable --export=ALL --dependency=afterok:${cal} --job-name=cew_val_$((yr + 1)) \
            --cpus-per-task=${VAL_CPUS} --mem=${VAL_MEM} --time=${VAL_TIME} \
            ${JOB} scripts/03_validate.R ${yr})
    msg="${msg}, forecast $((yr + 1)): ${val}"
  fi
  echo "${msg}"
  dep="--dependency=afterok:${cal}"
done
echo "watch: squeue -u \$USER    logs: logs/cew_*_<jobid>.log"
