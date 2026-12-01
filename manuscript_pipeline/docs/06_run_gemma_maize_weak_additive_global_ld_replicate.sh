#!/bin/bash

set -euo pipefail

LD_TAG=$1
REP=$2

SCENARIO_BASE="scenario_weak_additive"
SCENARIO_OUT="scenario_weak_additive_global_ld_r2_${LD_TAG}"

BFILE="gemma_runs/${SCENARIO_OUT}/plink/Ames_panel_global_r2_${LD_TAG}"
KFILE="gemma_runs/${SCENARIO_BASE}/kinship/scenario_weak_additive_kinship.cXX.txt"
PHENO=$(printf "gemma_runs/%s/phenotypes/%s_rep_%03d.phen" "$SCENARIO_BASE" "$SCENARIO_BASE" "$REP")

OUTDIR="gemma_runs/${SCENARIO_OUT}/output"
mkdir -p "$OUTDIR"

OUTNAME=$(printf "%s_rep_%03d" "$SCENARIO_OUT" "$REP")

echo "===================================="
echo "Running GEMMA maize weak additive global LD"
echo "LD_TAG: $LD_TAG"
echo "REP: $REP"
echo "SCENARIO_OUT: $SCENARIO_OUT"
echo "BFILE: $BFILE"
echo "KFILE: $KFILE"
echo "PHENO: $PHENO"
echo "OUTDIR: $OUTDIR"
echo "OUTNAME: $OUTNAME"
echo "===================================="

if [ ! -f "${BFILE}.bed" ]; then
  echo "Missing BED: ${BFILE}.bed"
  exit 1
fi

if [ ! -f "$KFILE" ]; then
  echo "Missing KFILE: $KFILE"
  exit 1
fi

if [ ! -f "$PHENO" ]; then
  echo "Missing PHENO: $PHENO"
  exit 1
fi

if [ -f "${OUTDIR}/${OUTNAME}.assoc.txt" ]; then
  echo "Already completed: ${OUTDIR}/${OUTNAME}.assoc.txt"
  exit 0
fi

gemma \
  -bfile "$BFILE" \
  -k "$KFILE" \
  -p "$PHENO" \
  -lmm 4 \
  -maf 0.0001 \
  -miss 0.5 \
  -o "$OUTNAME"

mv "output/${OUTNAME}.assoc.txt" "$OUTDIR/"
mv "output/${OUTNAME}.log.txt" "$OUTDIR/" 2>/dev/null || true

echo "Finished GEMMA maize weak additive global LD."
