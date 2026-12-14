#!/bin/bash
# National re-classification of fire escape (all states with CAR on disk).
# Writes to output/escape_national/ so the current output/escape/ (used by the
# headline pipeline) is NOT overwritten. Run only after CAR for all states is on
# disk. Previous 11-state run: ~3-4 h at 32 GB; national CAR is larger.
#SBATCH --job-name=escape_classify_national
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=48:00:00
#SBATCH --requeue
#SBATCH --output=logs/%x_%j.out
cd /storage/work/jfe4/forest_fires_and_trafficking/code/escape_classification || exit 2
module purge; module load python/3.12.12 gdal/3.6.4 hdf4/4.2.15
source venv/bin/activate
OUT=output/escape_national
mkdir -p "$OUT" logs
echo "START $(date) HEAD $(git rev-parse --short HEAD)"
for UF in AC AL AM AP BA CE DF ES GO MA MG MS MT PA PB PE PI PR RJ RN RO RR RS SC SE SP TO; do
  [ -d "data/car/$UF" ] || { echo "MISSING CAR for $UF - stopping"; exit 3; }
done
python 03_classify_fires.py --mcd64_dir data/mcd64a1 --car_dir data/car \
  --muni_shp data/municipios_2022.gpkg --out_dir "$OUT" --start_year 2012 --end_year 2024 || exit 4
python 04_aggregate_to_panel.py --monthly_csv "$OUT/fire_escape_classification_monthly.csv" --out_dir "$OUT" || exit 5
echo "END $(date)"
