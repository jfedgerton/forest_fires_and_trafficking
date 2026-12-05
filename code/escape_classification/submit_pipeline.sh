#!/bin/bash
#
# Dual-mode pipeline submission script.
#
# When run directly (no SLURM_JOB_ID), it:
#   1. Pre-downloads CAR data on the submit node (curl works here)
#   2. Submits itself via sbatch to run the full pipeline
#
# When run inside a SLURM job (SLURM_JOB_ID is set), it runs the pipeline.
#
#SBATCH --account=jfe4_cr_default
#SBATCH --partition=basic
#SBATCH --job-name=escape_classify
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32GB
#SBATCH --time=48:00:00
#SBATCH --output=logs/escape_classify_%j.out
#SBATCH --error=logs/escape_classify_%j.err
#SBATCH --requeue

# Force unbuffered Python output for real-time logs
export PYTHONUNBUFFERED=1

# Load required modules
module load python/3.12.12
module load gdal/3.6.4
module load hdf4/4.2.15

# Navigate to project root
cd /storage/work/jfe4/forest_fires_and_trafficking

# Activate virtual environment
source code/escape_classification/venv/bin/activate

# Create logs directory if needed
mkdir -p logs

if [ -z "$SLURM_JOB_ID" ]; then
    # --- SUBMIT NODE MODE ---
    # Pre-download CAR data before submitting the SLURM job
    echo "=== Pre-downloading CAR data on submit node ==="
    echo "Started at $(date)"
    python code/escape_classification/02_download_car.py "$@"
    echo "CAR download finished at $(date)"
    echo ""

    # Now submit the pipeline as a SLURM job
    echo "=== Submitting pipeline to SLURM ==="
    sbatch "$0" "$@"
else
    # --- COMPUTE NODE MODE ---
    # Run the full pipeline (Step 02 will skip already-downloaded states)
    bash code/escape_classification/run_pipeline.sh "$@"
    echo "Pipeline finished at $(date)"
fi
