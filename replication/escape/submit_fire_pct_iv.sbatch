#!/bin/bash
#SBATCH --job-name=fire_pct_iv
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=3:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=fire_pct_iv_%j.log

# Earlier headline IV (percent burned ~ VPD) under base and muni x quarter-of-year FE, 2002-2021 and 2012-2024.
cd /storage/work/jfe4/forest_fires_and_trafficking/replication/escape
module purge
module load r
echo "Start: $(date)  HEAD: $(git rev-parse --short HEAD)"
Rscript 10_fire_pct_iv.R; rc=$?
echo "End: $(date)  exit: $rc"; exit $rc
