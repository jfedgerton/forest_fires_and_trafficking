#!/bin/bash
# Daily vs monthly scars report (06_daily_report.py), after the submit_daily.sbatch jobs.
#   MODE=pilot: Aug 2019, with the escaped-area overlap (--geom)
#   MODE=full : all months + total-area check per municipality-quarter
#SBATCH --job-name=escape_daily_report
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=6:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=logs/%x_%j.out
cd /storage/work/jfe4/ffat_daily/code/escape_classification || exit 2
module purge; module load python/3.12.12 gdal/3.6.4 hdf4/4.2.15
source venv/bin/activate
: "${MODE:?set MODE}"
echo "START $(date) HEAD $(git rev-parse --short HEAD) MODE=$MODE"
if [ "$MODE" = pilot ]; then
  python 06_daily_report.py --monthly output/escape_national \
    --daily output/escape_daily_pilot_W2 output/escape_daily_pilot_W4 output/escape_daily_pilot_W8 \
    --months 2019-08 --geom --out output/escape_daily_pilot_report.csv || exit 5
else
  python 06_daily_report.py --monthly output/escape_national \
    --daily output/escape_national_daily_W2 output/escape_national_daily_W4 output/escape_national_daily_W8 \
    --months all --check_quarterly --out output/escape_daily_full_report.csv || exit 5
fi
echo "END $(date)"
