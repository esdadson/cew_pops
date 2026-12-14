# R setup for Hazel, sourced by the job scripts and install_pops.sh.
# R and every package come from the conda environment built from
# scripts/hpc/cew_pops_env.yml (see the comments there).
# Your software folder (Hazel: /usr/local/usrapps/<group>/$USER). If your group
# isn't rkmeente, put `export CEW_APPS=/usr/local/usrapps/<group>/$USER` in ~/.bashrc.
CEW_APPS=${CEW_APPS:-/usr/local/usrapps/rkmeente/$USER}
CONDA_ENV=${CONDA_ENV:-$CEW_APPS/cew_pops_env}
export RENV_CONFIG_AUTOLOADER_ENABLED=FALSE      # keep any project .Rprofile from starting renv

echo "r_env.sh: setting up R (conda)"
# ~/.bashrc and conda's activate scripts must not end a caller running under
# set -e or set -u (the job scripts), so pause both while setting up
case $- in *e*) _errexit=1; set +e ;; *) _errexit= ;; esac
case $- in *u*) _nounset=1; set +u ;; *) _nounset= ;; esac
[ -f ~/.bashrc ] && source ~/.bashrc
module load conda >/dev/null 2>&1                 # Hazel: not together with `module load R`
eval "$(conda shell.bash hook 2>/dev/null)"
unset R_LIBS_USER R_LIBS                          # conda R must not see a personal library
if [ -d "$CONDA_ENV" ]; then
  if conda activate "$CONDA_ENV"; then
    echo "r_env.sh: conda env $CONDA_ENV; R: $(command -v Rscript)"
  else
    echo "r_env.sh: could not activate $CONDA_ENV" >&2
  fi
else
  echo "r_env.sh: no conda env at $CONDA_ENV - create it from scripts/hpc/cew_pops_env.yml" >&2
fi
[ -n "$_nounset" ] && set -u
[ -n "$_errexit" ] && set -e
true
