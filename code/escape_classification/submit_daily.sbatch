#!/bin/bash
# Daily (space-time) burn scars: classification + escape definitions D0-D6.
#   MODE=pilot: Jul-Sep 2019 -> output/escape_daily_pilot_W$W
#   MODE=full : 2012-2024    -> output/escape_national_daily_W$W
# Never writes into output/escape_national (the monthly run).
# Submit: sbatch --export=ALL,W=4,MODE=full submit_daily.sbatch
#SBATCH --job-name=escape_daily
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --output=logs/%x_%j.out
cd /storage/work/jfe4/ffat_daily/code/escape_classification || exit 2
module purge; module load python/3.12.12 gdal/3.6.4 hdf4/4.2.15
source venv/bin/activate
: "${W:?set W}"; : "${MODE:?set MODE}"
if [ "$MODE" = pilot ]; then OUT=output/escape_daily_pilot_W$W; S=2019-07; E=2019-09
elif [ "$MODE" = full ]; then OUT=output/escape_national_daily_W$W; S=2012-01; E=2024-12
else echo "MODE must be pilot or full"; exit 3; fi
case "$OUT" in output/escape_national) echo "refusing to write the monthly run"; exit 4;; esac
mkdir -p logs "$OUT"
echo "START $(date) HEAD $(git rev-parse --short HEAD) W=$W MODE=$MODE OUT=$OUT"
python 03c_classify_daily.py --W "$W" --mcd64_dir data/mcd64a1 --car_dir data/car \
  --muni_shp data/municipios_2022.gpkg --out_dir "$OUT" --start $S --end $E || exit 5
python 05_escape_definitions.py --esc_dir "$OUT" || exit 6
echo "END $(date)"
