#!/usr/bin/env bash
# Step 20: phenotype preparation (edu, height, bmi) - one small job.
# Usage: bash dx/20_phenotypes.sh
. "$(dirname "$0")/lib.sh"
INSTANCE="${INSTANCE:-mem1_ssd1_v2_x4}"; COST="${COST:-2}"; DEST="$OUT_ROOT/pheno"
require_login
require_outputs "dx/10_sample_qc_pca.sh" "$OUT_ROOT/samples/idmap.tsv" \
    "$OUT_ROOT/samples/$ANCESTRY.keep" "$OUT_ROOT/samples/MCPS_pcs.tsv"
guard_dest "$DEST" "vQTL\.pheno|descStats"
confirm "Step 20: phenotype preparation
  one job on $INSTANCE, cost limit \$$COST
  reads the baseline CSV and step-10 outputs
  writes $DEST: MCPS.vQTL.pheno, MCPS_descStats.csv, MCPS_covars.txt, report"
start_jobs vqtl-20-phenotypes "$INSTANCE" "$COST" "$DEST" 20_phenotypes.sh
follow "$LAST_JOBS"
