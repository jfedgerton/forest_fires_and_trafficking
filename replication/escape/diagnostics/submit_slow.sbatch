#!/bin/bash
# =====================================================================
# README: escape_diag_slow  (02_car_coverage.py then 03_scar_diagnostics.py)
# 1. On Roar (login node), first:
#      cd /storage/work/jfe4/forest_fires_and_trafficking
#      git pull --ff-only origin diag/2026-12-10
#      git checkout diag/2026-12-10
#      git rev-parse HEAD     # confirm matches the pushed commit
# 2. Submit (only after approval):
#      sbatch replication/escape/diagnostics/submit_slow.sbatch
# 3. Outputs: replication/escape/diagnostics/output/ (CAR coverage, per-state
#    checkpoints) and replication/escape/diagnostics/output/scars/
#    (per-month scar diagnostics). Logs: logs/escape_diag_slow_<jobid>.out/.err
# 4. Both scripts checkpoint per state / per month and skip finished work,
#    so preemption + --requeue (or a manual resubmit) resumes safely.
#    Caveat: a requeue appends to the same log name only if job id is reused
#    (SLURM keeps the same id on requeue, so the log is overwritten unless
#    --open-mode=append, set below).
# 5. Account/partition: ONE-LINE FLIP below. Default = open account (free,
#    preemptible; safe because of checkpointing). If preempted repeatedly or
#    the 64 GB request queues too long, use:
#      #SBATCH --account=jfe4_cr_default   (keep --partition=basic)
#    and run get_balance first.
# Exit code is nonzero if EITHER step fails (step 3 still runs if step 2 fails).
# =====================================================================
#SBATCH --job-name=escape_diag_slow
#SBATCH --partition=open
# To use the paid allocation instead, replace the line above with these two:
#   #SBATCH --account=jfe4_cr_default
#   #SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=10:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

ROOT=/storage/work/jfe4/forest_fires_and_trafficking
DIAG=replication/escape/diagnostics

export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}

cd "$ROOT" || { echo "cannot cd to $ROOT"; exit 2; }
mkdir -p logs "$DIAG/output" "$DIAG/output/scars"

module purge
module load python/3.12.12 gdal/3.6.4 hdf4/4.2.15 r
source code/escape_classification/venv/bin/activate

echo "============================================"
echo "JOB escape_diag_slow  id=${SLURM_JOB_ID}  node=${SLURM_NODELIST}  restarts=${SLURM_RESTART_COUNT:-0}"
echo "START $(date)"
echo "git HEAD:   $(git rev-parse HEAD)"
echo "git branch: $(git rev-parse --abbrev-ref HEAD)"
git status --short | head -20
echo "--- modules ---"
module list 2>&1
echo "--- python ---"
which python; python --version
python -c "
import importlib
for m in ['numpy','pandas','geopandas','shapely','pyproj','rasterio','fiona','scipy','pyhdf']:
    try:
        mod = importlib.import_module(m); print(m, getattr(mod,'__version__','?'))
    except Exception as e:
        print(m, 'IMPORT FAILED:', e)
"
echo "--- R ---"
which Rscript; R --version | head -1
Rscript -e 'for (p in c("fixest","data.table")) cat(p, as.character(packageVersion(p)), "\n")'
echo "============================================"

RC2=0; RC3=0

echo "[STEP 1] 02_car_coverage.py START $(date)"
python "$DIAG/02_car_coverage.py" --base "$ROOT"
RC2=$?
echo "[STEP 1] 02_car_coverage.py END $(date) exit=${RC2}"

echo "[STEP 2] 03_scar_diagnostics.py START $(date)"
python "$DIAG/03_scar_diagnostics.py" --base "$ROOT"
RC3=$?
echo "[STEP 2] 03_scar_diagnostics.py END $(date) exit=${RC3}"

echo "============================================"
echo "END $(date)  car_coverage_exit=${RC2}  scar_diag_exit=${RC3}"
echo "============================================"

if [ "$RC2" -ne 0 ] || [ "$RC3" -ne 0 ]; then
    exit 1
fi
exit 0
