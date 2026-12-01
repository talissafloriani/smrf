#!/bin/bash
#SBATCH --job-name=smrf_cass_global_ld
#SBATCH --partition=secondary
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --array=1-100%10
#SBATCH --output=/u/talissa2/smrf_project/logs/smrf_cassava_global_ld_%x_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/smrf_cassava_global_ld_%x_%A_%a.err

cd /u/talissa2/smrf_project

echo "Job ID: ${SLURM_JOB_ID}"
echo "Array task ID: ${SLURM_ARRAY_TASK_ID}"
echo "ARCH: ${ARCH}"
echo "LD_TAG: ${LD_TAG}"
echo "Started: $(date)"
echo "Host: $(hostname)"

SCENARIO="cassava_${ARCH}_global_ld_r2_${LD_TAG}"
SCRIPT="docs/08_run_smrf_cassava_${ARCH}_global_ld_r2_${LD_TAG}.R"

REP_PAD=$(printf "%03d" ${SLURM_ARRAY_TASK_ID})
OUTDIR="cassava_project/results/${SCENARIO}/rep_${REP_PAD}"

if [ -f "${OUTDIR}/DONE.txt" ]; then
  echo "Already completed: ${OUTDIR}/DONE.txt"
  exit 0
fi

echo "Scenario: ${SCENARIO}"
echo "Script: ${SCRIPT}"
echo "Output dir: ${OUTDIR}"

Rscript ${SCRIPT} ${SCENARIO} ${SLURM_ARRAY_TASK_ID}

echo "Finished: $(date)"
