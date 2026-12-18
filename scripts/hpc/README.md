# Running the PoPS seeding comparison on Hazel

Rule: never run R on a login node. Login nodes are for editing, `git`,
`module`, installing software and `sbatch`/`squeue`/`seff`/`sacct`; every
analysis step below runs inside a Slurm job.

Labels: **[laptop]** your computer, **[Hazel]** a login node
(`ssh <unityID>@login.hpc.ncsu.edu`, then approve the two-factor prompt).

## 1. Push the code [laptop]
```bash
git add -A && git commit -m "..." && git push
```

## 2. Get the code [Hazel]
```bash
git clone <repo URL> cew_pops    # first time; afterwards: cd cew_pops && git pull
cd cew_pops
```

## 3. One-time R setup [Hazel]
R and all packages come from a conda environment in your software folder
(`/usr/local/usrapps/rkmeente/$USER`; set `CEW_APPS` in `~/.bashrc` if your
group differs). Remove any `~/.Renviron` that sets `R_LIBS`.
```bash
module load conda
mkdir -p /share/rkmeente/$USER/conda/pkgs
export CONDA_PKGS_DIRS=/share/rkmeente/$USER/conda/pkgs    # downloads off $HOME
conda env create -f scripts/hpc/cew_pops_env.yml -p /usr/local/usrapps/rkmeente/$USER/cew_pops_env
bash scripts/hpc/install_pops.sh     # PoPS from GitHub at the tested commit (compiles C++)
```
Both run on the login node because compute nodes have no internet; they only
install software. `install_pops.sh` ends by loading the packages as a check.

## 4. Inputs
The jobs read the 5 km inputs in
`/rs1/researchers/c/cmjone25/Data/Raster/USA/pops_casestudies/corn_earworm/pops_test/east_5km/pops_inputs`
(the same folder as `Z:/...` on Windows). Years FIRST-1 to LAST+1 must exist;
2007-2011 were built on the laptop with `scripts/test_small_area.R`.

## 5. Submit [Hazel]
```bash
bash scripts/hpc/submit_seeding.sh          # prep job, then 3 scenario tasks
squeue -u $USER                             # PD waiting, R running
```
Settings (environment variables, defaults in brackets): `FIRST` [2008], `LAST`
[2010], `CEW_GENERATION_SIZE` [100], `CEW_GENERATIONS` [5],
`CEW_VALIDATION_RUNS` [50], `CEW_LATENCY` [2], `CEW_MORTALITY_LAG` [3],
`CEW_MORTALITY_RATE` [0.5; 0 turns mortality off], `CEW_TEMP_REF_DD` [10 degree-days
a day = temperature coefficient 1], `CEW_SUCCESS_METRIC` ["mcc and RMSE"],
`CEW_RUN_LABEL` [abc<size>x<gens>_lat<L>_lag<K>_mort<M>_ref<T>_<metric>, e.g.
abc100x5_lat2_lag3_mort0.5_ref10_mccandrmse]. Quote values with spaces:
`CEW_SUCCESS_METRIC="mcc" bash scripts/hpc/submit_seeding.sh`.
Resources are the `#SBATCH` lines in `seeding.slurm` (16 cores, 96 GB, 2 days;
each rpops worker needs ~4.5 GB on the 5 km grid).

A small first run to measure time and memory:
```bash
LAST=2008 CEW_GENERATION_SIZE=20 CEW_GENERATIONS=3 bash scripts/hpc/submit_seeding.sh
```

## 6. Check [Hazel]
```bash
tail -40 logs/cew_seeding_<jobid>_<task>.log
seff <jobid>_<task>                         # memory and wall time actually used
sacct -u $USER -S today --format=JobName%20,JobID%16,State,Elapsed,MaxRSS
```
Results: `.../pops_test/east_5km/pops_outputs/seeding/<label>/<scenario>/`,
readable from the laptop under `Z:/`.

# Full 1 km runs, 2008-2021

Calibrate each year 2008-2021 on 1 km and forecast the next year (2009-2021),
each year's posterior the next year's prior. Settings live in
`config/pops_settings.R`: runs from week 20 (mid-May) to week 41, spring start
from southern-zone trap catches 1 Jan - mid-May in cells with host, latency 2,
mortality 0.5 a week after 3 weeks, temperature coefficient DD / 10 capped at 1,
northward kernels with calibrated kappas, a treatment of every host cell at
60 % efficacy for the whole run, ABC 100 x 7 on "mcc and RMSE" at transitional
and northern traps in weeks 20-40, and 50 forecast runs.

## 1. Push the code [laptop], pull it [Hazel]
```bash
git push                              # [laptop]
cd ~/cew_pops && git pull             # [Hazel login node]
```
The conda environment from step 3 above already has every package needed.

## 2. Pilot [Hazel login node]
Builds the 1 km inputs for 2008-2009, calibrates 2008 with ABC 10 x 2 and
forecasts 2009 with 4 runs, to measure time and memory at 1 km:
```bash
PILOT=1 bash scripts/hpc/submit_full.sh
squeue -u $USER
```
When it ends:
```bash
seff <jobid>                                      # each job: Memory Utilized, wall time
tail -60 logs/cew_cal_2008_<jobid>.log
sacct -u $USER -S today --format=JobName%20,JobID%16,State,Elapsed,MaxRSS
```
From the pilot, set the resource block in `scripts/hpc/submit_full.sh`
(about 1.5 x measured memory, and time scaled from the pilot's simulations per
hour to 100 x 7 accepted parameter sets) and, if needed, a smaller
`CEW_GENERATION_SIZE`. A calibration year must fit in 4 days on QOS normal
(10 with `CAL_QOS=long`).

## 3. Full run [Hazel login node]
```bash
bash scripts/hpc/submit_full.sh      # builds the 2010-2021 inputs first; years built by the pilot are skipped
```
`submit_full.sh` builds missing inputs (hosts and temperature as one array task
per year, then one inputs job), then submits one calibration job per year, each
waiting for the year before, and one forecast job per year after its
calibration. Rerunning it skips years whose results exist. Results:
`/rs1/.../corn_earworm/pops_outputs/<label>/` (`Z:/` on Windows), with every
forecast year's scores in `validation/validation_by_group_all.csv`.
