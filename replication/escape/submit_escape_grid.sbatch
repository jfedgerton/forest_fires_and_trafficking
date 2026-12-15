#!/bin/bash
#SBATCH --job-name=escape_grid
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=escape_grid_%j.log

# Association grid: escaped, contained and total fire x definition x form x outcome x timing (incl. lead4 placebo).
cd /storage/work/jfe4/forest_fires_and_trafficking/replication/escape
module purge
module load r
echo "Start: $(date)  HEAD: $(git rev-parse --short HEAD)"
Rscript 05_escape_grid.R none; rc=$?
echo "End: $(date)  exit: $rc"; exit $rc
