#!/bin/bash
# =====================================================================
# README: escape_national_defs
# After the national classification (code/escape_classification/
# submit_classify_national.sbatch, ESCAPE_DETAIL=1) has written
# output/escape_national/, this job
#   1. builds escape definitions D0-D5 (05_escape_definitions.py) into
#      output/escape_national/definitions/escape_quarterly_<D>.csv
#   2. reruns the separation scripts 05, 06, 07 on each definition, writing
#      to replication/escape/diagnostics/output_national/<D>/ (the main
#      diagnostics output and summary_R.md are not touched).
# Runs from the diag worktree (/storage/work/jfe4/ffat_diag), whose
# analysis_panel.csv.gz and code/escape_classification/{data,output,venv}
# are symlinks to the main copy.
# Submit with a dependency on the classification job, e.g.
#   sbatch --dependency=afterok:<classify_jobid> replication/escape/diagnostics/submit_national_definitions.sbatch
# Open partition: free, preemptible; fully re-runnable (~1 h).
# =====================================================================
#SBATCH --job-name=escape_national_defs
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=logs/%x_%j.out

ROOT=/storage/work/jfe4/ffat_diag
DIAG=replication/escape/diagnostics
ESC=$ROOT/code/escape_classification/output/escape_national
export PYTHONUNBUFFERED=1
export ESCAPE_BASE=$ROOT

cd "$ROOT" || exit 2
mkdir -p logs
module purge
module load python/3.12.12 gdal/3.6.4 hdf4/4.2.15 r
source code/escape_classification/venv/bin/activate
echo "START $(date) HEAD $(git rev-parse --short HEAD) restarts=${SLURM_RESTART_COUNT:-0}"
[ -f "$ESC/fire_escape_classification_monthly.csv" ] || { echo "no national classification output"; exit 3; }

echo "[1] 05_escape_definitions.py $(date)"
python code/escape_classification/05_escape_definitions.py --esc_dir "$ESC" || exit 4

RC=0
for D in D0_base D1_noCA D2_ov1px D3_ovhalfpx D4_date D5_spill; do
  OUT=$ROOT/$DIAG/output_national/$D
  mkdir -p "$OUT"
  export ESCAPE_DIR=$ESC
  export ESCAPE_FILE=$ESC/definitions/escape_quarterly_$D.csv
  export DIAG_OUT_DIR=$OUT
  export SEP_OUT=$OUT
  for S in 05_separation_escape_vs_fire.R 06_separation_followups.R 07_car_states_only.R; do
    echo "[2] $D $S $(date)"
    Rscript "$DIAG/$S" > "$OUT/${S%.R}.log" 2>&1 || { echo "  FAILED: $D $S (see $OUT/${S%.R}.log)"; RC=1; }
  done
done
echo "END $(date) rc=$RC"
exit $RC
