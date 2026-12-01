#!/bin/bash
#SBATCH --job-name=gemma_comb
#SBATCH --output=logs/gemma_combined_%A_%a.out
#SBATCH --error=logs/gemma_combined_%A_%a.err
#SBATCH --partition=secondary
#SBATCH --array=1-100%25
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G

cd ~/smrf_project
mkdir -p logs
mkdir -p gemma_runs/scenario_combined/output

REP_ID=${SLURM_ARRAY_TASK_ID}
REP_PAD=$(printf "%03d" ${REP_ID})

echo "Running combined GEMMA replicate ${REP_PAD}"

gemma \
-bfile gemma_runs/scenario_combined/plink/Ames_panel \
-k gemma_runs/scenario_combined/output/combined_kinship.cXX.txt \
-p gemma_runs/scenario_combined/pheno/rep_${REP_PAD}.phen \
-lmm 4 \
-o combined_rep_${REP_PAD}

mv output/combined_rep_${REP_PAD}.* gemma_runs/scenario_combined/output/ 2>/dev/null

echo "Finished combined GEMMA replicate ${REP_PAD}"
