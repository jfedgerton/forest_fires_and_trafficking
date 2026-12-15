#!/bin/bash
#SBATCH --job-name=escape_iv_grid
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=8:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=escape_iv_grid_%j.log

# 6,825 2SLS estimates: VPD-instrumented escaped fire x definition x form x instrument x timing x outcome.
cd /storage/work/jfe4/forest_fires_and_trafficking/replication/escape
module purge
module load r
echo "Start: $(date)  HEAD: $(git rev-parse --short HEAD)"
Rscript 07_escape_iv_grid.R none; rc=$?
echo "End: $(date)  exit: $rc"; exit $rc
