#!/bin/bash
#SBATCH --job-name=smrf_ames_weak_ld
#SBATCH --output=logs/smrf_ames_weak_ld_%A_%a.out
#SBATCH --error=logs/smrf_ames_weak_ld_%A_%a.err
#SBATCH --partition=secondary
#SBATCH --array=1-300%20
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G

module load R

cd ~/smrf_project
mkdir -p logs

TASK_ID=${SLURM_ARRAY_TASK_ID}

if [ "$TASK_ID" -le 100 ]; then
  LD_LABEL="r2_0p3"
  REP_ID=$TASK_ID
elif [ "$TASK_ID" -le 200 ]; then
  LD_LABEL="r2_0p5"
  REP_ID=$((TASK_ID - 100))
else
  LD_LABEL="r2_0p7"
  REP_ID=$((TASK_ID - 200))
fi

OUTDIR="results/scenario_weak_additive_global_ld_${LD_LABEL}/rep_$(printf "%03d" ${REP_ID})"

if [ -f "${OUTDIR}/DONE.txt" ] && [ -f "${OUTDIR}/feature_importance.csv" ]; then
  echo "Already complete: ${OUTDIR}"
  exit 0
fi

echo "Running Ames weak additive global LD"
echo "TASK_ID=${TASK_ID}"
echo "LD_LABEL=${LD_LABEL}"
echo "REP_ID=${REP_ID}"
echo "OUTDIR=${OUTDIR}"

Rscript docs/08_run_smrf_replicate_weak_additive_global_ld_auto.R ${REP_ID} ${LD_LABEL}
