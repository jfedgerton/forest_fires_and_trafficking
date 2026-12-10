#!/bin/bash
# =====================================================================
# README: escape_diag_fast  (01_geometry.py then 00_diagnostics.R)
# 1. On Roar (login node), first:
#      cd /storage/work/jfe4/forest_fires_and_trafficking
#      git pull --ff-only origin diag/2026-12-10
#      git checkout diag/2026-12-10
#      git rev-parse HEAD     # confirm matches the pushed commit
# 2. Submit (only after approval):
#      sbatch replication/escape/diagnostics/submit_fast.sbatch
# 3. Outputs: replication/escape/diagnostics/output/
#      (muni_adjacency.csv and other geometry files from 01_geometry.py,
#       diagnostics tables + sessionInfo_R.txt from 00_diagnostics.R)
#    Logs: logs/escape_diag_fast_<jobid>.out / .err
# 4. Account/partition: ONE-LINE FLIP below. Default = open account
#    (free, preemptible, --requeue). Job is ~3 h and fully re-runnable
#    (no checkpointing, but a rerun is cheap), so open is recommended.
#    To use allocation instead, swap to:
#      #SBATCH --account=jfe4_cr_default   (keep --partition=basic)
#    and run get_balance first.
# Exit code is nonzero if EITHER step fails (R still runs if Python fails).
# =====================================================================
#SBATCH --job-name=escape_diag_fast
#SBATCH --partition=open
# To use the paid allocation instead, replace the line above with these two:
#   #SBATCH --account=jfe4_cr_default
#   #SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

ROOT=/storage/work/jfe4/forest_fires_and_trafficking
DIAG=replication/escape/diagnostics

export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}

cd "$ROOT" || { echo "cannot cd to $ROOT"; exit 2; }
mkdir -p logs "$DIAG/output"

module purge
module load python/3.12.12 gdal/3.6.4 hdf4/4.2.15 r
source code/escape_classification/venv/bin/activate

echo "============================================"
echo "JOB escape_diag_fast  id=${SLURM_JOB_ID}  node=${SLURM_NODELIST}  restarts=${SLURM_RESTART_COUNT:-0}"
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

PY_RC=0; R_RC=0

echo "[STEP 1] 01_geometry.py START $(date)"
python "$DIAG/01_geometry.py" --base "$ROOT"
PY_RC=$?
echo "[STEP 1] 01_geometry.py END $(date) exit=${PY_RC}"
if [ "$PY_RC" -ne 0 ]; then
    echo "WARNING: 01_geometry.py failed; R step will skip Moran's I if muni_adjacency.csv is missing"
fi
[ -f "$DIAG/output/muni_adjacency.csv" ] && echo "muni_adjacency.csv present" || echo "muni_adjacency.csv MISSING"

echo "[STEP 2] 00_diagnostics.R START $(date)"
Rscript "$DIAG/00_diagnostics.R"
R_RC=$?
echo "[STEP 2] 00_diagnostics.R END $(date) exit=${R_RC}"

echo "============================================"
echo "END $(date)  python_exit=${PY_RC}  R_exit=${R_RC}"
echo "============================================"

if [ "$PY_RC" -ne 0 ] || [ "$R_RC" -ne 0 ]; then
    exit 1
fi
exit 0
