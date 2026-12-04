#!/bin/bash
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

# Run the pipeline (pass --sample for testing)
bash code/escape_classification/run_pipeline.sh "$@"

echo "Pipeline finished at $(date)"
