#!/bin/bash
#SBATCH --job-name=smrf_cass_MAF005_maizeparams
#SBATCH --partition=IllinoisComputes
#SBATCH --account=alipka-ic
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --array=1-100%10
#SBATCH --output=/u/talissa2/smrf_project/logs/smrf_MAF005_maizeparams_%x_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/smrf_MAF005_maizeparams_%x_%A_%a.err

set -euo pipefail

cd /u/talissa2/smrf_project

if [ -z "${SCENARIO:-}" ]; then
  echo "ERROR: SCENARIO env var is missing."
  exit 1
fi

REP_PAD=$(printf "%03d" ${SLURM_ARRAY_TASK_ID})
OUTDIR="cassava_project/results/${SCENARIO}/rep_${REP_PAD}"
LOCKDIR="cassava_project/results/${SCENARIO}/rep_${REP_PAD}.lock"

echo "SCENARIO: ${SCENARIO}"
echo "REP: ${SLURM_ARRAY_TASK_ID}"
echo "OUTDIR: ${OUTDIR}"
echo "LOCKDIR: ${LOCKDIR}"
echo "Started: $(date)"
echo "Host: $(hostname)"
echo "SLURM_JOB_ID: ${SLURM_JOB_ID}"
echo "SLURM_CPUS_PER_TASK: ${SLURM_CPUS_PER_TASK:-NA}"

if [ -f "${OUTDIR}/DONE.txt" ]; then
  echo "Already completed: ${OUTDIR}/DONE.txt"
  exit 0
fi

mkdir -p "cassava_project/results/${SCENARIO}"

if ! mkdir "${LOCKDIR}" 2>/dev/null; then
  echo "Another job already locked this replicate: ${LOCKDIR}"
  exit 0
fi

cleanup_lock() {
  rm -rf "${LOCKDIR}"
}
trap cleanup_lock EXIT

Rscript docs/08_run_smrf_cassava_MAF005plus_matched_replicate_maizeparams.R \
  ${SCENARIO} ${SLURM_ARRAY_TASK_ID}

echo "Finished: $(date)"
