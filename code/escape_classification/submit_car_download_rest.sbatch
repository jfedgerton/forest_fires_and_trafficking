#!/bin/bash
# Download CAR property perimeters (GeoServer WFS) for the 16 states not yet on
# disk, so escape can be classified nationally (2026-12-14: only 11 Amazon/Cerrado
# states had been downloaded, the 02_download_car.py default). Skips states
# already present. Writes data/car/<UF>/CAR_<UF>.gpkg. No classification here.
#SBATCH --job-name=car_download_rest
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%j.out
cd /storage/work/jfe4/forest_fires_and_trafficking/code/escape_classification || exit 2
mkdir -p logs
module purge; module load python/3.12.12 gdal/3.6.4 hdf4/4.2.15
source venv/bin/activate
echo "START $(date) HEAD $(git rev-parse --short HEAD)"
python 02_download_car.py --out_dir data/car \
  --states AL BA CE DF ES MG PB PE PI PR RJ RN RS SC SE SP
echo "END $(date)"
ls -la data/car/*/
