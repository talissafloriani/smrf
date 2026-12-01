#!/bin/bash
#SBATCH --job-name=gemma_sa_ld
#SBATCH --output=/u/talissa2/smrf_project/logs/gemma_sa_ld_%A_%a.out
#SBATCH --error=/u/talissa2/smrf_project/logs/gemma_sa_ld_%A_%a.err
#SBATCH --partition=secondary
#SBATCH --array=1-500%40
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G

cd ~/smrf_project
mkdir -p logs

source ~/miniconda3/etc/profile.d/conda.sh 2>/dev/null || true
conda activate gemma_env

TASK_ID=${SLURM_ARRAY_TASK_ID}

CONFIG_INDEX=$(( (TASK_ID - 1) / 100 + 1 ))
REP_ID=$(( (TASK_ID - 1) % 100 + 1 ))
REP_PAD=$(printf "%03d" ${REP_ID})

CONFIG_FILE="configs/strong_additive_ld_configs.tsv"

LINE=$(awk -v id="$CONFIG_INDEX" 'BEGIN{FS="\t"} NR>1 && $1==id {print}' "$CONFIG_FILE")

if [ -z "$LINE" ]; then
  echo "No config found for CONFIG_INDEX=$CONFIG_INDEX"
  exit 1
fi

config_id=$(echo "$LINE" | awk -F'\t' '{print $1}')
r2_label=$(echo "$LINE" | awk -F'\t' '{print $2}')
ld_file=$(echo "$LINE" | awk -F'\t' '{print $3}')
extract_file=$(echo "$LINE" | awk -F'\t' '{print $4}')
results_subdir=$(echo "$LINE" | awk -F'\t' '{print $5}')
gemma_subdir=$(echo "$LINE" | awk -F'\t' '{print $6}')

echo "TASK_ID=$TASK_ID"
echo "CONFIG_INDEX=$CONFIG_INDEX"
echo "REP_ID=$REP_ID"
echo "REP_PAD=$REP_PAD"
echo "r2_label=$r2_label"
echo "gemma_subdir=$gemma_subdir"
echo "Started at: $(date)"

mkdir -p gemma_runs/${gemma_subdir}/output

gemma \
  -bfile gemma_runs/${gemma_subdir}/plink/Ames_panel \
  -k gemma_runs/${gemma_subdir}/output/${gemma_subdir}_kinship.cXX.txt \
  -p gemma_runs/${gemma_subdir}/pheno/rep_${REP_PAD}.phen \
  -lmm 4 \
  -o ${gemma_subdir}_rep_${REP_PAD}

mv output/${gemma_subdir}_rep_${REP_PAD}.* gemma_runs/${gemma_subdir}/output/ 2>/dev/null

echo "Finished at: $(date)"
