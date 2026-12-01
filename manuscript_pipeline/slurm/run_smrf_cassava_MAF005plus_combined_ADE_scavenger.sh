#!/bin/bash
#SBATCH --job-name=smrf_combined_scav
#SBATCH --partition=scavenger
#SBATCH --array=1-100%30
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --output=/u/talissa2/smrf_project/logs/smrf_combined_scav_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/smrf_combined_scav_%A_%a.err

set -euo pipefail

cd /u/talissa2/smrf_project

SCENARIO="cassava_MAF005plus_matched_combined_ADE"
REP=$(printf "%03d" ${SLURM_ARRAY_TASK_ID})

OUTDIR="cassava_project/results/${SCENARIO}/rep_${REP}"
LOCKDIR="cassava_project/results/${SCENARIO}/rep_${REP}.lock"

mkdir -p "cassava_project/results/${SCENARIO}"

if [ -f "${OUTDIR}/DONE.txt" ]; then
  echo "Already completed: ${SCENARIO} rep_${REP}"
  exit 0
fi

if ! mkdir "${LOCKDIR}" 2>/dev/null; then
  echo "Another job already locked: ${SCENARIO} rep_${REP}"
  exit 0
fi

trap 'rm -rf "${LOCKDIR}"' EXIT

echo "SCENARIO: ${SCENARIO}"
echo "REP: ${SLURM_ARRAY_TASK_ID}"
echo "HOST: $(hostname)"
echo "DATE: $(date)"

Rscript docs/08_run_smrf_cassava_MAF005plus_matched_replicate_combined_ADE.R \
  ${SCENARIO} ${SLURM_ARRAY_TASK_ID}

echo "DONE DATE: $(date)"
