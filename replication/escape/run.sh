#!/bin/bash
#SBATCH --job-name=escape_repl
#SBATCH --account=open
#SBATCH --partition=basic
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --requeue
#SBATCH --output=replication_escape_%j.log
#SBATCH --error=replication_escape_%j.err

echo "============================================"
echo "ESCAPE MECHANISM REPLICATION"
echo "Job ID:    ${SLURM_JOB_ID}"
echo "Node:      ${SLURM_NODELIST}"
echo "Start:     $(date)"
echo "Args:      $@"
echo "============================================"

cd /storage/work/jfe4/forest_fires_and_trafficking/replication/escape

module purge
module load r

Rscript master.R "$@"

EXIT_CODE=$?

echo ""
echo "============================================"
echo "End:       $(date)"
echo "Exit code: ${EXIT_CODE}"
echo "============================================"

exit ${EXIT_CODE}
