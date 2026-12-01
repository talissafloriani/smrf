#!/bin/bash
#SBATCH --job-name=smrf_wdom_sec
#SBATCH --output=logs/smrf_weak_dominance_secondary_%A_%a.out
#SBATCH --error=logs/smrf_weak_dominance_secondary_%A_%a.err
#SBATCH --partition=secondary
#SBATCH --array=1-100%10
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G

module load R

cd ~/smrf_project

mkdir -p logs 

Rscript docs/08_run_smrf_replicate_secondary.R ${SLURM_ARRAY_TASK_ID} ~/smrf_project
