#!/bin/bash

set -euo pipefail

LD_TAG=$1
REP=$2

SCENARIO_OUT="cassava_strong_additive_ld_r2_${LD_TAG}"
PHENO_SCENARIO="cassava_strong_additive"

BFILE="gemma_runs/cassava/plink_ld/cassava_strong_additive_ld_r2_${LD_TAG}"
KFILE="gemma_runs/cassava/kinship/cassava_rare_MAF005_05_kinship.cXX.txt"
PHENO=$(printf "gemma_runs/cassava/phenotypes/%s/%s_rep_%03d.phen" "$PHENO_SCENARIO" "$PHENO_SCENARIO" "$REP")

OUTDIR="gemma_runs/cassava/output_ld_strong_additive/${SCENARIO_OUT}"
mkdir -p "$OUTDIR"

OUTNAME=$(printf "%s_rep_%03d" "$SCENARIO_OUT" "$REP")

echo "===================================="
echo "Running GEMMA cassava strong additive LD GWAS"
echo "LD_TAG: $LD_TAG"
echo "Scenario out: $SCENARIO_OUT"
echo "Rep: $REP"
echo "BFILE: $BFILE"
echo "KFILE: $KFILE"
echo "PHENO: $PHENO"
echo "OUTDIR: $OUTDIR"
echo "OUTNAME: $OUTNAME"
echo "===================================="

if [ ! -f "${BFILE}.bed" ]; then
  echo "Missing BED file: ${BFILE}.bed"
  exit 1
fi

if [ ! -f "$KFILE" ]; then
  echo "Missing kinship file: $KFILE"
  exit 1
fi

if [ ! -f "$PHENO" ]; then
  echo "Missing phenotype file: $PHENO"
  exit 1
fi

gemma \
  -bfile "$BFILE" \
  -k "$KFILE" \
  -p "$PHENO" \
  -lmm 4 \
  -o "$OUTNAME"

mv "output/${OUTNAME}.assoc.txt" "$OUTDIR/"
mv "output/${OUTNAME}.log.txt" "$OUTDIR/" 2>/dev/null || true

echo "GEMMA LD GWAS completed successfully."
