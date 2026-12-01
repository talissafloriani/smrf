#!/bin/bash
#SBATCH --job-name=gemma_null
#SBATCH --partition=scavenger
#SBATCH --array=2-100%30
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=/u/talissa2/smrf_project/logs/gemma_null_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/gemma_null_%A_%a.err

set -euo pipefail

cd /u/talissa2/smrf_project

bash docs/14_run_gemma_cassava_MAF005plus_null_replicate.sh ${SLURM_ARRAY_TASK_ID}
