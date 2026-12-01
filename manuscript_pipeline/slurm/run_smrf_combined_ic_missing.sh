#!/bin/bash
#SBATCH --job-name=smrf_com_miss
#SBATCH --output=logs/smrf_combined_missing_%A_%a.out
#SBATCH --error=logs/smrf_combined_missing_%A_%a.err
#SBATCH --partition=IllinoisComputes
#SBATCH --account=alipka-ic
#SBATCH --array=1-1
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G

module load R

cd ~/smrf_project
mkdir -p logs

REP_ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" missing_mrf_combined_reps.txt)

echo "SLURM task ID: ${SLURM_ARRAY_TASK_ID}"
echo "Running combined replicate: ${REP_ID}"

Rscript docs/08_run_smrf_replicate_combined.R ${REP_ID} ~/smrf_project
