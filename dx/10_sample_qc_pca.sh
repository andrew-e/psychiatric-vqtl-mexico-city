#!/usr/bin/env bash
# Step 10: sample QC, AMR selection, genetic PCs, relatedness pairs (one job).
# Usage: bash dx/10_sample_qc_pca.sh
. "$(dirname "$0")/lib.sh"
INSTANCE="${INSTANCE:-mem2_ssd1_v2_x16}"; COST="${COST:-15}"; DEST="$OUT_ROOT/samples"
require_login
guard_dest "$DEST" "\.keep$|MCPS_pcs|\.pairs$"
confirm "Step 10: sample QC + PCA + relatedness pairs
  one job on $INSTANCE, cost limit \$$COST (stopped if reached)
  reads the GSA array (23 GB), baseline CSV, TOPMed psam, exome relationship files
  writes $DEST: AMR.keep, MCPS_pcs.tsv, MCPS.pairs, sex files, exclusions, report"
start_jobs vqtl-10-sample-qc "$INSTANCE" "$COST" "$DEST" 10_sample_qc_pca.sh
follow "$LAST_JOBS"
