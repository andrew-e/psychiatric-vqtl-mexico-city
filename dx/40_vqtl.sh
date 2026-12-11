#!/usr/bin/env bash
# Step 40: LDAK DRM vQTL GWAS, one job per chromosome.
# Usage: bash dx/40_vqtl.sh                     # pilot: chromosome 22, BMI only
#        bash dx/40_vqtl.sh 22 "edu height bmi" # chromosome 22, all three phenotypes
#        bash dx/40_vqtl.sh all                 # 1-22 and X, all phenotypes
. "$(dirname "$0")/lib.sh"
CHROMS="$(expand_chroms "${1:-22}")"
if [ -n "${2:-}" ]; then PH="$2"; elif [ "${1:-}" = "" ]; then PH="bmi"; else PH="$PHENOS"; fi
INSTANCE="${INSTANCE:-mem2_ssd1_v2_x16}"; COST="${COST:-10}"; DEST="$OUT_ROOT/vqtl"
require_login
require_outputs "dx/35_upload_ldak.sh" "$LDAK_PATH"
require_outputs "dx/10_sample_qc_pca.sh" "$OUT_ROOT/samples/$COHORT.pairs" "$OUT_ROOT/samples/$ANCESTRY.keep"
require_outputs "dx/20_phenotypes.sh" "$OUT_ROOT/pheno/$COHORT.vQTL.pheno" "$OUT_ROOT/pheno/${COHORT}_covars.txt"
n=0
for c in $CHROMS; do
    require_outputs "dx/31_genotypes.sh $c" "$OUT_ROOT/genotypes/${COHORT}_chr$c.bed"
    for ph in $PH; do guard_dest "$DEST" "^${COHORT}_${ph}_${ANCESTRY}_chr$c\.DRM"; done
    n=$((n + 1))
done
confirm "Step 40: LDAK DRM for chromosome(s): $CHROMS; phenotype(s): $PH
  $n job(s) on $INSTANCE, cost limit \$$COST each (total cap \$$((n * COST)))
  writes $DEST: ${COHORT}_<pheno>_${ANCESTRY}_chr<C>.DRM.all (chrX: .DRM.males/.females)"
EXTRA_ARG="$PH" start_jobs vqtl-40-drm "$INSTANCE" "$COST" "$DEST" 40_vqtl.sh $CHROMS
if [ "$n" -eq 1 ]; then follow "${LAST_JOBS# }"; else
    echo "Check progress with: bash dx/status.sh   Collect a report with: bash dx/collect.sh <job-id>"; fi
