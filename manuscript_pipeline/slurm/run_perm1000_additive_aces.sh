#!/bin/bash
#SBATCH --job-name=perm1000_add
#SBATCH --output=logs/perm1000_additive_%A_%a.out
#SBATCH --error=logs/perm1000_additive_%A_%a.err
#SBATCH --partition=aces
#SBATCH --array=1-100%8
#SBATCH --time=30-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G

module load R

cd ~/smrf_project
mkdir -p logs

REP_ID=${SLURM_ARRAY_TASK_ID}

echo "Running B=1000 permutation for additive replicate ${REP_ID}"
echo "Started at: $(date)"

Rscript docs/09_run_perm_only_1000_generic.R \
${REP_ID} \
~/smrf_project \
additive

echo "Finished at: $(date)"
