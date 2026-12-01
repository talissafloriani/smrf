#!/bin/bash
#SBATCH --job-name=gemma_cass_global_ld
#SBATCH --partition=secondary
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --array=1-100%10
#SBATCH --output=/u/talissa2/smrf_project/logs/gemma_cassava_global_ld_%x_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/gemma_cassava_global_ld_%x_%A_%a.err

cd /u/talissa2/smrf_project

source ~/miniconda3/etc/profile.d/conda.sh 2>/dev/null || true
conda activate gemma_env

echo "Job ID: ${SLURM_JOB_ID}"
echo "Array task ID: ${SLURM_ARRAY_TASK_ID}"
echo "ARCH: ${ARCH}"
echo "LD_TAG: ${LD_TAG}"
echo "Started: $(date)"
echo "Host: $(hostname)"

bash docs/03_run_gemma_cassava_global_ld_replicate.sh ${ARCH} ${LD_TAG} ${SLURM_ARRAY_TASK_ID}

echo "Finished: $(date)"
