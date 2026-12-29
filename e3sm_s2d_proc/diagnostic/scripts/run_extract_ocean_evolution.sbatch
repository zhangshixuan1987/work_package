#!/bin/bash
#SBATCH --job-name=enso_ocn_evol
#SBATCH --qos=regular
#SBATCH --constraint=cpu
#SBATCH --nodes=1
#SBATCH --time=02:00:00
#SBATCH --array=0-7
#SBATCH --output=/pscratch/sd/z/zhan391/temp_run/run_logs/enso_study/ocean_evolution.%A_%a.log
# Step 8 of docs/framework.md: equatorial ocean evolution of every hindcast member run (1,880 runs x 24 native
# MPAS-O monthly history files). Each array task takes every 8th run; finished runs are skipped on resubmission.
# Afterwards (login node): python scripts/extract_ocean_evolution.py <same roots> --work-dir WORK \
#     --output-dir /global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/ocean_evolution --combine
# Submit from anywhere: sbatch scripts/run_extract_ocean_evolution.sbatch
cd /global/cfs/cdirs/m4849/zhan391/work_package/e3sm_s2d_proc/diagnostic
PY=/global/common/software/e3sm/zhan391/e3sm_analysis/bin/python
$PY scripts/extract_ocean_evolution.py \
    --raw-root Reanalysis=/global/cfs/cdirs/e3sm/S2S2D/simulation \
    --raw-root FOSIR=/global/cfs/cdirs/e3smdata/simulations/S2S2D \
    --ic-root /global/cfs/cdirs/e3sm/zhan391/v3.LR.S2D.ENSINT \
    --work-dir /pscratch/sd/z/zhan391/temp_run/run_logs/enso_study/ocean_evolution_work \
    --task ${SLURM_ARRAY_TASK_ID} --ntasks 8 --workers 32
