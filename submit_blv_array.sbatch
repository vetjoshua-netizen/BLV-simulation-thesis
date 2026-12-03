#!/bin/bash
# Submit with an explicit array range, for example:
# sbatch --array=1-741%50 submit_blv_array.sbatch

#SBATCH --job-name=blv-1950
#SBATCH --account=abgc
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=logs/blv-%A_%a.out
#SBATCH --error=logs/blv-%A_%a.err

set -euo pipefail

cd /home/WUR/feng047/BLV-simulation-thesis
mkdir -p logs

source ~/miniconda3/etc/profile.d/conda.sh
conda activate blv-r

# The model itself is single-core. Slurm array tasks provide parallelism.
export OMP_NUM_THREADS=1

Rscript run_hpc_array_task.R "${SLURM_ARRAY_TASK_ID:?Missing Slurm array task ID}"
