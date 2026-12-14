#!/bin/bash
# Builds the trimmed weekly inputs and start rasters that the seeding array tasks
# share (scripts/test_seeding.R "inputs" mode), so they are written once.
#
#SBATCH --job-name=cew_seeding_prep
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.log

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
source scripts/hpc/r_env.sh   # same R setup as seeding.slurm

for SC in fallspring spring fltx; do
  Rscript scripts/test_seeding.R "${SC}" "${FIRST:-2008}" "${LAST:-2010}" inputs
done
