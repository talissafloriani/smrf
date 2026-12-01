#!/bin/bash
#SBATCH --job-name=null_FPR_Alex
#SBATCH --partition=scavenger
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --output=/u/talissa2/smrf_project/logs/null_FPR_Alex_%j.out
#SBATCH --error=/u/talissa2/smrf_project/logs/null_FPR_Alex_%j.err

set -euo pipefail

cd /u/talissa2/smrf_project

echo "HOST: $(hostname)"
echo "DATE: $(date)"

Rscript docs/12_run_cassava_MAF005plus_null_FPR_Alex.R

echo "DONE DATE: $(date)"
