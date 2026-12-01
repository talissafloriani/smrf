#!/bin/bash
set -euo pipefail

SCENARIO=$1
REP=$2

BFILE="gemma_runs/cassava/plink_MAF005plus/cassava_Iragaba_MAF005plus_missing50"
KFILE="gemma_runs/cassava/kinship_MAF005plus/cassava_Iragaba_MAF005plus_missing50_kinship.cXX.txt"
PHENO=$(printf "gemma_runs/cassava/phenotypes_MAF005plus_matched/%s/%s_rep_%03d.phen" "$SCENARIO" "$SCENARIO" "$REP")

OUTDIR="gemma_runs/cassava/output_MAF005plus_matched/${SCENARIO}"
mkdir -p "$OUTDIR"

OUTNAME=$(printf "%s_rep_%03d" "$SCENARIO" "$REP")

echo "SCENARIO: $SCENARIO"
echo "REP: $REP"
echo "PHENO: $PHENO"
echo "OUTDIR: $OUTDIR"

if [ -f "${OUTDIR}/${OUTNAME}.assoc.txt" ]; then
  echo "Already completed: ${OUTDIR}/${OUTNAME}.assoc.txt"
  exit 0
fi

gemma \
  -bfile "$BFILE" \
  -k "$KFILE" \
  -p "$PHENO" \
  -lmm 4 \
  -maf 0.005 \
  -miss 0.5 \
  -o "$OUTNAME"

mv "output/${OUTNAME}.assoc.txt" "$OUTDIR/"
mv "output/${OUTNAME}.log.txt" "$OUTDIR/" 2>/dev/null || true
