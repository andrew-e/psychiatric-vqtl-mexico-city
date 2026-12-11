#!/usr/bin/env bash
# =============================================================================
# Job 20: phenotype preparation (edu, height, bmi)
# =============================================================================
# Inputs: baseline CSV; /analysis/samples/{idmap.tsv, <ANC>.keep, MCPS_pcs.tsv}
# Outputs (uploaded to /analysis/pheno):
#   MCPS.vQTL.pheno, MCPS_descStats.csv, MCPS_covars.txt, MCPS_pheno_covar.txt,
#   phenotype_counts.tsv, phenotype_report.md (aggregate only)
# =============================================================================
. "$(dirname "$0")/common.sh"

report_init phenotype
S="$OUT_ROOT/samples"
need "$(p "$BASELINE_CSV")" "$(p "$S/idmap.tsv")" "$(p "$S/$ANCESTRY.keep")" "$(p "$S/MCPS_pcs.tsv")"

export COHORT PHENOS PCA_COVAR_N HEIGHT_MIN HEIGHT_MAX WEIGHT_MIN WEIGHT_MAX BMI_MIN BMI_MAX EDU_MAP
run_logged prepare_pheno Rscript "$BUNDLE_DIR/R/prepare_pheno.R" "$(p "$BASELINE_CSV")" \
    "$(p "$S/idmap.tsv")" "$(p "$S/$ANCESTRY.keep")" "$(p "$S/MCPS_pcs.tsv")" "$OUT"

report "## Exclusions and counts"
report ""
report "Rules: height rounded to cm, kept if $HEIGHT_MIN-$HEIGHT_MAX; weight rounded to kg, BMI needs"
report "weight $WEIGHT_MIN-$WEIGHT_MAX and BMI $BMI_MIN-$BMI_MAX; education EDUGP -> US years ($EDU_MAP)."
report ""
report "| Item | Samples |"
report "|---|---|"
tail -n +2 "$OUT/phenotype_counts.tsv" | while IFS="$(printf '\t')" read -r item n; do report "| $item | $n |"; done
report ""
report "## Descriptive statistics (MCPS_descStats.csv)"
report ""
report '```'
while IFS= read -r line; do report "$line"; done < "$OUT/${COHORT}_descStats.csv"
report '```'
report ""
report "Finished $(date -u +%Y-%m-%dT%H:%M:%SZ)."
