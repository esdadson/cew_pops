#!/bin/bash
# Install PoPS (rpops) into the conda environment, at the commit the project's
# patches (R/fn_rpops_patches.R) were written against. Run on a Hazel LOGIN
# node after creating the environment: compute nodes have no internet. It
# installs software only and runs no analysis.
#   bash scripts/hpc/install_pops.sh
# Override the commit with RPOPS_REF=<sha or tag>.
set -eo pipefail
cd "$(dirname "$0")/../.."
source scripts/hpc/r_env.sh
[ -n "${CONDA_PREFIX:-}" ] || { echo "install_pops.sh: conda env not active" >&2; exit 1; }
export RPOPS_REF=${RPOPS_REF:-05e0747aa68381695c4d7e78048fd0e19968dd2e}   # rpops 3.0.0 used on the laptop
Rscript -e '
lib <- .libPaths()[1]
cat("library:", lib, "\n")
remotes::install_github("ncsu-landscape-dynamics/rpops", ref = Sys.getenv("RPOPS_REF"),
                        upgrade = "never", dependencies = TRUE, lib = lib,
                        repos = "https://cloud.r-project.org")
pk <- c("PoPS", "terra", "sf", "spData", "data.table", "ncdf4", "yaml")
ok <- vapply(pk, requireNamespace, logical(1), quietly = TRUE)
if (!all(ok)) stop("missing: ", paste(pk[!ok], collapse = ", "))
cat("PoPS", as.character(packageVersion("PoPS")), "- terra", as.character(packageVersion("terra")),
    "- all packages available\n")'
