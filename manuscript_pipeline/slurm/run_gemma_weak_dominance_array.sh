#!/bin/bash
#SBATCH --job-name=gemma_wdom
#SBATCH --output=logs/gemma_weak_dominance_%A_%a.out
#SBATCH --error=logs/gemma_weak_dominance_%A_%a.err
#SBATCH --partition=ic-express
#SBATCH --array=1-100%10
#SBATCH --time=8:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G

set -euo pipefail

cd ~/smrf_project

mkdir -p logs

source ~/miniconda3/etc/profile.d/conda.sh
conda activate gemma_env

REP_ID=${SLURM_ARRAY_TASK_ID}
REP_PAD=$(printf "%03d" ${REP_ID})

PLINK_PREFIX=~/smrf_project/gemma_runs/scenario_weak_dominance/plink/Ames_panel
PHENO_FILE=~/smrf_project/gemma_runs/scenario_weak_dominance/pheno/rep_${REP_PAD}.phen
KINSHIP_FILE=~/smrf_project/gemma_runs/scenario_weak_dominance/output/weak_dominance_kinship.cXX.txt

OUT_PREFIX=weak_dominance_rep_${REP_PAD}

echo "Running GEMMA weak dominance"
echo "Replicate: ${REP_ID}"
echo "PLINK prefix: ${PLINK_PREFIX}"
echo "Phenotype file: ${PHENO_FILE}"
echo "Kinship file: ${KINSHIP_FILE}"
echo "Output prefix: ${OUT_PREFIX}"
echo "GEMMA path: $(which gemma)"

if [ ! -f "${PHENO_FILE}" ]; then
  echo "Missing phenotype file: ${PHENO_FILE}"
  exit 1
fi

if [ ! -f "${KINSHIP_FILE}" ]; then
  echo "Missing kinship file: ${KINSHIP_FILE}"
  exit 1
fi

cd ~/smrf_project/gemma_runs/scenario_weak_dominance

gemma \
-bfile ${PLINK_PREFIX} \
-k ${KINSHIP_FILE} \
-lmm 4 \
-p ${PHENO_FILE} \
-o ${OUT_PREFIX}
