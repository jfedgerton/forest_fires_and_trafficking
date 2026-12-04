#!/bin/bash
# run_pipeline.sh
# End-to-end fire escape classification pipeline
#
# Steps:
#   00. Download municipality boundaries from IBGE
#   01. Download MCD64A1 burned area rasters from NASA
#   02. Download CAR property boundaries from SICAR
#   03. Classify fire scars as escaped vs contained
#   04. Aggregate to quarterly panel
#
# Usage:
#   bash run_pipeline.sh           # full run (2012-2024, all states)
#   bash run_pipeline.sh --sample  # test with one tile, one state

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
DATA_DIR="${SCRIPT_DIR}/data"
OUT_DIR="${SCRIPT_DIR}/output/escape"
SAMPLE_FLAG=""

if [[ "${1:-}" == "--sample" ]]; then
    SAMPLE_FLAG="--sample"
    echo "=== SAMPLE MODE ==="
fi

echo "============================================"
echo "Fire Escape Classification Pipeline"
echo "Data dir: ${DATA_DIR}"
echo "Output dir: ${OUT_DIR}"
echo "============================================"

# Step 00: Municipality boundaries
echo ""
echo "=== Step 00: Download municipality boundaries ==="
python "${SCRIPT_DIR}/00_download_municipios.py" --out_dir "${DATA_DIR}"

# Find the municipality file
MUNI_FILE=$(ls "${DATA_DIR}"/municipios_*.gpkg 2>/dev/null | head -1 || true)
if [[ -z "${MUNI_FILE}" ]]; then
    MUNI_FILE=$(ls "${DATA_DIR}"/municipios_*/*.shp 2>/dev/null | head -1 || true)
fi
if [[ -z "${MUNI_FILE}" ]]; then
    echo "ERROR: No municipality boundary file found"
    exit 1
fi
echo "Municipality file: ${MUNI_FILE}"

# Step 01: Download MCD64A1
echo ""
echo "=== Step 01: Download MCD64A1 burned area data ==="
python "${SCRIPT_DIR}/01_download_mcd64a1.py" \
    --out_dir "${DATA_DIR}/mcd64a1" \
    --start_year 2012 --end_year 2024 \
    ${SAMPLE_FLAG}

# Step 02: Download CAR
echo ""
echo "=== Step 02: Download CAR property boundaries ==="
python "${SCRIPT_DIR}/02_download_car.py" \
    --out_dir "${DATA_DIR}/car" \
    ${SAMPLE_FLAG}

# Step 03: Classify fires
echo ""
echo "=== Step 03: Classify fire scars ==="
python "${SCRIPT_DIR}/03_classify_fires.py" \
    --mcd64_dir "${DATA_DIR}/mcd64a1" \
    --car_dir "${DATA_DIR}/car" \
    --muni_shp "${MUNI_FILE}" \
    --out_dir "${OUT_DIR}" \
    --start_year 2012 --end_year 2024 \
    ${SAMPLE_FLAG}

# Step 04: Aggregate to panel
echo ""
echo "=== Step 04: Aggregate to quarterly panel ==="
# Pass --panel_rds if the panel file exists
PANEL_FLAG=""
PANEL_FILE="${SCRIPT_DIR}/../lag/panel_lag.rds"
if [[ -f "${PANEL_FILE}" ]]; then
    PANEL_FLAG="--panel_rds ${PANEL_FILE}"
    echo "Panel file found: ${PANEL_FILE}"
else
    echo "No panel_lag.rds found — saving quarterly escape data only"
fi
python "${SCRIPT_DIR}/04_aggregate_to_panel.py" \
    --monthly_csv "${OUT_DIR}/fire_escape_classification_monthly.csv" \
    --out_dir "${OUT_DIR}" \
    ${PANEL_FLAG}

echo ""
echo "============================================"
echo "Pipeline complete!"
echo "Outputs in: ${OUT_DIR}"
echo "============================================"
