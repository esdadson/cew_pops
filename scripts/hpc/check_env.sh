# Sourced by the submit scripts on the login node before anything is queued:
# stops if the conda env can't load the packages the jobs need, so a missing
# install fails in seconds instead of after days in the queue. It only loads
# packages (allowed on login nodes); no data are read and no model runs.
source scripts/hpc/r_env.sh
if ! Rscript -e 'pk <- c("PoPS", "terra", "data.table", "yaml"); ok <- vapply(pk, requireNamespace, logical(1), quietly = TRUE); if (!all(ok)) { message("missing R packages: ", paste(pk[!ok], collapse = ", ")); quit(status = 1) }; cat("check_env.sh: PoPS", as.character(packageVersion("PoPS")), "found\n")'; then
  echo "check_env.sh: install them first: bash scripts/hpc/install_pops.sh (login node). Nothing was submitted." >&2
  exit 1
fi
