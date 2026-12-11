#!/usr/bin/env bash
# Step 50: format results for the consortium and write the QC report (one job).
# Formats whatever chromosomes are present, so it also runs after the chr22 pilot.
# Usage: bash dx/50_format.sh
. "$(dirname "$0")/lib.sh"
INSTANCE="${INSTANCE:-mem2_ssd1_v2_x4}"; COST="${COST:-3}"; DEST="$OUT_ROOT/results"
require_login
require_folder "dx/40_vqtl.sh" "$OUT_ROOT/vqtl"
guard_dest "$DEST" "vqtl\.txt\.gz$"
confirm "Step 50: format results (consortium 3_FormatResults.R layout) and QC report
  one job on $INSTANCE, cost limit \$$COST
  writes $DEST: ${COHORT}_<pheno>_${ANCESTRY}.vqtl.txt.gz (+ X_females/X_males), results_report.md
  Results stay in the project until MCPS confirms how summary statistics may be exported."
start_jobs vqtl-50-format "$INSTANCE" "$COST" "$DEST" 50_format.sh
follow "$LAST_JOBS"
