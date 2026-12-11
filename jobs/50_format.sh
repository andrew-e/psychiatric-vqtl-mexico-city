#!/usr/bin/env bash
# =============================================================================
# Job 50: format results for the consortium (scripts/3_FormatResults.R logic)
# =============================================================================
# Inputs: /analysis/vqtl (DRM files), /analysis/genotypes (.hardy/.hardy.x),
#         /analysis/variants (INFO_chr*.txt)
# Outputs (uploaded to /analysis/results):
#   MCPS_<pheno>_AMR.vqtl.txt.gz, MCPS_<pheno>_AMR.X_females/.X_males.vqtl.txt.gz,
#   results_report.md (lambda, counts, top variants, FTO check)
# Formats whatever chromosomes are present, so it also works on the chr22 pilot.
# =============================================================================
. "$(dirname "$0")/common.sh"

report_init results
need "$(p "$OUT_ROOT/vqtl")" "$(p "$OUT_ROOT/genotypes")" "$(p "$OUT_ROOT/variants")"
"$PY" "$JOBS_DIR/lib/format_results.py" \
    --vqtl-dir "$(p "$OUT_ROOT/vqtl")" --geno-dir "$(p "$OUT_ROOT/genotypes")" \
    --variants-dir "$(p "$OUT_ROOT/variants")" --cohort "$COHORT" --ancestry "$ANCESTRY" \
    --phenos "$PHENOS" --chroms "$CHROMS_ALL" --fto "$FTO_REGION" --out-dir "$OUT" | tee -a "$REPORT"
report "Finished $(date -u +%Y-%m-%dT%H:%M:%SZ)."
