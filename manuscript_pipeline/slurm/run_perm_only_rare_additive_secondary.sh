#!/bin/bash
#SBATCH --job-name=perm_rare
#SBATCH --output=logs/perm_rare_additive_%A_%a.out
#SBATCH --error=logs/perm_rare_additive_%A_%a.err
#SBATCH --partition=secondary
#SBATCH --array=1-99%10
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G

module load R

cd ~/smrf_project

mkdir -p logs

REP_ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" missing_perm_rare_additive_reps.txt)

echo "SLURM task ID: ${SLURM_ARRAY_TASK_ID}"
echo "Running missing permutation replicate: ${REP_ID}"

Rscript docs/09_run_perm_only_rare_additive.R ${REP_ID} ~/smrf_project
