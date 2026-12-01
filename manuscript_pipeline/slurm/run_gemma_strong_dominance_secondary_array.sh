#!/bin/bash
#SBATCH --job-name=gemma_sdom
#SBATCH --output=logs/gemma_strong_dominance_%A_%a.out
#SBATCH --error=logs/gemma_strong_dominance_%A_%a.err
#SBATCH --partition=secondary
#SBATCH --array=1-100%25
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G

cd ~/smrf_project
mkdir -p logs
mkdir -p gemma_runs/scenario_strong_dominance/output

source ~/miniconda3/etc/profile.d/conda.sh 2>/dev/null || true
conda activate gemma_env

REP_ID=${SLURM_ARRAY_TASK_ID}
REP_PAD=$(printf "%03d" ${REP_ID})

echo "Running strong dominance GEMMA replicate ${REP_PAD}"

gemma \
-bfile gemma_runs/scenario_strong_dominance/plink/Ames_panel \
-k gemma_runs/scenario_strong_dominance/output/strong_dominance_kinship.cXX.txt \
-p gemma_runs/scenario_strong_dominance/pheno/rep_${REP_PAD}.phen \
-lmm 4 \
-o strong_dominance_rep_${REP_PAD}

mv output/strong_dominance_rep_${REP_PAD}.* gemma_runs/scenario_strong_dominance/output/ 2>/dev/null

echo "Finished strong dominance GEMMA replicate ${REP_PAD}"
