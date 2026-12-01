#!/bin/bash
#SBATCH --job-name=smrf_sec_test
#SBATCH --output=logs/smrf_sec_test_%j.out
#SBATCH --error=logs/smrf_sec_test_%j.err
#SBATCH --partition=secondary
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G

module load R

cd ~/smrf_project

Rscript docs/08_run_smrf_replicate_secondary_test.R 10 ~/smrf_project
