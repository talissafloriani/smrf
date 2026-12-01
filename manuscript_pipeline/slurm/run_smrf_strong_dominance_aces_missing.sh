#!/bin/bash
#SBATCH --job-name=smrf_sdom_miss
#SBATCH --output=logs/smrf_strong_dominance_missing_aces_%A_%a.out
#SBATCH --error=logs/smrf_strong_dominance_missing_aces_%A_%a.err
#SBATCH --partition=aces
#SBATCH --array=1-1
#SBATCH --time=7-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G

module load R

cd ~/smrf_project
mkdir -p logs

REP_ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" missing_mrf_strong_dominance_reps.txt)

echo "SLURM task ID: ${SLURM_ARRAY_TASK_ID}"
echo "Running strong dominance replicate: ${REP_ID}"

Rscript docs/08_run_smrf_replicate_strong_dominance.R ${REP_ID} ~/smrf_project
