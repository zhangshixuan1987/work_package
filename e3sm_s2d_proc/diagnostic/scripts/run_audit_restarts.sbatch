#!/bin/bash
#SBATCH --job-name=enso_restarts
#SBATCH --qos=regular
#SBATCH --constraint=cpu
#SBATCH --nodes=1
#SBATCH --time=02:00:00
#SBATCH --array=0-12
#SBATCH --output=/pscratch/sd/z/zhan391/temp_run/run_logs/enso_study_inventory/audit_restarts.%A_%a.log
# Step 2 of docs/framework.md: compare the Reanalysis and FOSIR restarts of every IC date (156 dates, ~47 GB per
# date and set). Each array task takes every 13th date; finished dates are skipped on resubmission.
# Afterwards: python scripts/audit_restarts.py --ic-root ... --output-dir ... --combine
# Submit from anywhere: sbatch scripts/run_audit_restarts.sbatch
cd /global/cfs/cdirs/m4849/zhan391/work_package/e3sm_s2d_proc/diagnostic
PY=/global/common/software/e3sm/zhan391/e3sm_analysis/bin/python
$PY scripts/audit_restarts.py --ic-root /global/cfs/cdirs/e3sm/zhan391/v3.LR.S2D.ENSINT \
    --output-dir /global/cfs/cdirs/e3sm/www/zhan391/E3SMv3_S2D/enso_study/data/restart_check \
    --task ${SLURM_ARRAY_TASK_ID} --ntasks 13 --workers 16
