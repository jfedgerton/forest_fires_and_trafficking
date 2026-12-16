#!/bin/bash
#SBATCH --job-name=fire_pct_iv_grid
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=3:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=fire_pct_iv_grid_%j.log

# All fire (percent burned) VPD IV grid: 2 windows x 2 FE x 3 instruments x 6 timings x 13 outcomes.
cd /storage/work/jfe4/forest_fires_and_trafficking/replication/escape
module purge
module load r
echo "Start: $(date)  HEAD: $(git rev-parse --short HEAD)"
Rscript 11_fire_pct_iv_grid.R; rc=$?
echo "End: $(date)  exit: $rc"; exit $rc
