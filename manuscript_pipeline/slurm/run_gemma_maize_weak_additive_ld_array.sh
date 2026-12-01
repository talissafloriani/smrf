#!/bin/bash
#SBATCH --job-name=gemma_maize_wa_ld
#SBATCH --partition=IllinoisComputes
#SBATCH --account=alipka-ic
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --array=1-100%10
#SBATCH --output=/u/talissa2/smrf_project/logs/gemma_maize_wa_ld_%x_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/gemma_maize_wa_ld_%x_%A_%a.err

cd /u/talissa2/smrf_project

source ~/miniconda3/etc/profile.d/conda.sh 2>/dev/null || true
conda activate gemma_env

echo "Job ID: ${SLURM_JOB_ID}"
echo "Array task ID: ${SLURM_ARRAY_TASK_ID}"
echo "LD_TAG: ${LD_TAG}"
echo "Started: $(date)"
echo "Host: $(hostname)"

bash docs/05_run_gemma_maize_weak_additive_ld_replicate.sh ${LD_TAG} ${SLURM_ARRAY_TASK_ID}

echo "Finished: $(date)"
