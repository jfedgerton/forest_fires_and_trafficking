#!/bin/bash
#SBATCH --job-name=escape_season
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=3:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=escape_season_%j.log

# Salvage option 1: municipality x quarter-of-year FE vs base FE (fire and VPD reduced forms, D2).
cd /storage/work/jfe4/forest_fires_and_trafficking/replication/escape
module purge
module load r
echo "Start: $(date)  HEAD: $(git rev-parse --short HEAD)"
Rscript 08_escape_seasonality.R none; rc=$?
echo "End: $(date)  exit: $rc"; exit $rc
