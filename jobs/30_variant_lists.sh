#!/usr/bin/env bash
# =============================================================================
# Job 30: variant lists from snpstats (one pass over the 51 GB file)
# =============================================================================
# Outputs (uploaded to /analysis/variants): chrC.extract, INFO_chrC.txt for each
# chromosome, variant_lists_report.md. Variant-level only.
# =============================================================================
. "$(dirname "$0")/common.sh"

report_init variant_lists
need "$(p "$SNPSTATS")"
"$PY" "$JOBS_DIR/lib/variant_lists.py" "$(p "$SNPSTATS")" "$OUT" \
    --info-min "$INFO_MIN" --maf-min "$MAF_MIN" --multiallelic "$MULTIALLELIC" | tee -a "$REPORT"
report "Finished $(date -u +%Y-%m-%dT%H:%M:%SZ)."
