#!/bin/bash
#SBATCH --job-name=smrf_pilot
#SBATCH --output=logs/pilot_%x_%A_%a.out
#SBATCH --error=logs/pilot_%x_%A_%a.err
#SBATCH --partition=secondary
#SBATCH --array=1-20%10
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#
# Pilot runs. Submit once per scenario and variant, for example:
#   sbatch revision/pilot/run_pilot_array.sh epistasis baseline
#   sbatch revision/pilot/run_pilot_array.sh epistasis weighted
#   sbatch revision/pilot/run_pilot_array.sh epistasis gaussian
#   sbatch revision/pilot/run_pilot_array.sh epistasis both
#   sbatch --array=1-100%20 revision/pilot/run_pilot_array.sh null baseline   (repeat per variant)
# Run from ~/smrf_project with the SMRF repository cloned at ~/smrf_project/SMRF.

module load R
cd ~/smrf_project
mkdir -p logs

SCENARIO=$1
VARIANT=$2

echo "Started: $(date '+%Y-%m-%d %H:%M:%S') scenario=${SCENARIO} variant=${VARIANT} rep=${SLURM_ARRAY_TASK_ID}"
Rscript SMRF/revision/pilot/run_pilot_replicate.R "${SCENARIO}" "${SLURM_ARRAY_TASK_ID}" "${VARIANT}" ~/smrf_project
echo "Finished: $(date '+%Y-%m-%d %H:%M:%S')"
