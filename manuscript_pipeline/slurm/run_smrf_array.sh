#!/bin/bash
#SBATCH --job-name=smrf_add
#SBATCH --output=logs/smrf_add_%A_%a.out
#SBATCH --error=logs/smrf_add_%A_%a.err
#SBATCH --partition=secondary
#SBATCH --array=1-100%10
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G

module load R

cd ~/smrf_project

Rscript docs/08_run_smrf_replicate.R ${SLURM_ARRAY_TASK_ID} ~/smrf_project
