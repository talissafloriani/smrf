#!/bin/bash
#SBATCH --job-name=gemma_exrare
#SBATCH --output=logs/gemma_extreme_rare_strong_additive_%A_%a.out
#SBATCH --error=logs/gemma_extreme_rare_strong_additive_%A_%a.err
#SBATCH --partition=secondary
#SBATCH --array=1-100%25
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G

cd ~/smrf_project
mkdir -p logs
mkdir -p gemma_runs/scenario_extreme_rare_strong_additive/output

source ~/miniconda3/etc/profile.d/conda.sh 2>/dev/null || true
conda activate gemma_env

REP_ID=${SLURM_ARRAY_TASK_ID}
REP_PAD=$(printf "%03d" ${REP_ID})

echo "Running GEMMA scenario_extreme_rare_strong_additive replicate ${REP_PAD}"

gemma \
-bfile gemma_runs/scenario_extreme_rare_strong_additive/plink/Ames_panel \
-k gemma_runs/scenario_extreme_rare_strong_additive/output/extreme_rare_strong_additive_kinship.cXX.txt \
-p gemma_runs/scenario_extreme_rare_strong_additive/pheno/rep_${REP_PAD}.phen \
-lmm 4 \
-o extreme_rare_strong_additive_rep_${REP_PAD}

mv output/extreme_rare_strong_additive_rep_${REP_PAD}.* gemma_runs/scenario_extreme_rare_strong_additive/output/ 2>/dev/null

echo "Finished GEMMA scenario_extreme_rare_strong_additive replicate ${REP_PAD}"
