#!/bin/bash
# Association grid on daily (space-time) scar definitions; writes
# output_escape_grid/escape_grid_daily_W$W.csv, then 06 outputs to output/{figures,tables}/daily_W$W.
# Submit: sbatch --export=ALL,W=4 submit_escape_grid_daily.sbatch
#SBATCH --job-name=escape_grid_daily
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=6:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=escape_grid_daily_%j.log
cd /storage/work/jfe4/forest_fires_and_trafficking/replication/escape
module purge
module load r
: "${W:?set W}"
export ESCAPE_GRID_TAG=daily_W$W
export ESCAPE_DEF_DIR=/storage/work/jfe4/forest_fires_and_trafficking/code/escape_classification/output/escape_national_daily_W$W/definitions
echo "Start: $(date)  HEAD: $(git rev-parse --short HEAD)  W=$W"
Rscript 05_escape_grid.R none || exit 5
Rscript 06_escape_grid_outputs.R output_escape_grid/escape_grid_daily_W$W.csv daily_W$W || exit 6
echo "End: $(date)"
