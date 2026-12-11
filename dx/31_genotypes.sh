#!/usr/bin/env bash
# Step 31: per-chromosome genotype files (one job per chromosome).
# Usage: bash dx/31_genotypes.sh            # pilot: chromosome 22 only
#        bash dx/31_genotypes.sh "1 2 3"    # chosen chromosomes
#        bash dx/31_genotypes.sh all        # 1-22 and X
. "$(dirname "$0")/lib.sh"
CHROMS="$(expand_chroms "${1:-22}")"
INSTANCE="${INSTANCE:-mem2_ssd1_v2_x8}"; COST="${COST:-6}"; DEST="$OUT_ROOT/genotypes"
require_login
require_outputs "dx/10_sample_qc_pca.sh" "$OUT_ROOT/samples/$ANCESTRY.keep" "$OUT_ROOT/samples/MCPS_sex.plink.txt"
n=0
for c in $CHROMS; do
    require_outputs "dx/30_variant_lists.sh" "$OUT_ROOT/variants/chr$c.extract"
    guard_dest "$DEST" "^${COHORT}_chr$c\.(bed|bim|fam)$"
    n=$((n + 1))
done
confirm "Step 31: genotype files for chromosome(s): $CHROMS
  $n job(s) on $INSTANCE, cost limit \$$COST each (total cap \$$((n * COST)))
  reads the TOPMed GT pgen through the project mount
  writes $DEST: ${COHORT}_chr<C>.bed/bim/fam and .hardy per chromosome"
start_jobs vqtl-31-geno "$INSTANCE" "$COST" "$DEST" 31_genotypes.sh $CHROMS
if [ "$n" -eq 1 ]; then follow "${LAST_JOBS# }"; else
    echo "Check progress with: bash dx/status.sh   Collect a report with: bash dx/collect.sh <job-id>"; fi
