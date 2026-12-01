#!/bin/bash
#SBATCH --job-name=gemma_cass_MAF005plus
#SBATCH --partition=secondary
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --array=1-100%10
#SBATCH --output=/u/talissa2/smrf_project/logs/gemma_MAF005plus_%x_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/gemma_MAF005plus_%x_%A_%a.err

set -euo pipefail

cd /u/talissa2/smrf_project

source ~/miniconda3/etc/profile.d/conda.sh 2>/dev/null || true
conda activate gemma_env

echo "SCENARIO: ${SCENARIO}"
echo "REP: ${SLURM_ARRAY_TASK_ID}"
echo "Started: $(date)"
echo "Host: $(hostname)"

bash docs/11_run_gemma_cassava_MAF005plus_matched_replicate.sh \
  ${SCENARIO} ${SLURM_ARRAY_TASK_ID}

echo "Finished: $(date)"
