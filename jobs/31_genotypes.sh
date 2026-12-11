#!/usr/bin/env bash
# =============================================================================
# Job 31 <chrom>: hard-call genotypes for one chromosome, QC'd ancestry sample
# =============================================================================
# Reads the genome-wide TOPMed GT pgen through the project mount (plink2 seeks
# to the chromosome), keeps the job-30 variant list and the job-10 sample list,
# fills sex (blank in the delivered psam; needed for chrX), applies
# --geno and --maf in this sample, writes PLINK 1 .bed and HWE mid-p.
# Outputs (uploaded to /analysis/genotypes):
#   MCPS_chr<C>.bed/.bim/.fam, MCPS_chr<C>.hardy (.hardy.x for chrX, females),
#   genotypes_chr<C>_report.md
# =============================================================================
. "$(dirname "$0")/common.sh"

CHR="${1:?usage: 31_genotypes.sh <chromosome>}"
report_init "genotypes_chr$CHR"
S="$OUT_ROOT/samples"; V="$OUT_ROOT/variants"
EXTRACT="$(p "$V/chr$CHR.extract")"
need "$(p "$TOPMED_PGEN")" "$(p "$TOPMED_PVAR")" "$(p "$TOPMED_PSAM")" "$EXTRACT" \
     "$(p "$S/$ANCESTRY.keep")" "$(p "$S/MCPS_sex.plink.txt")"

OUTP="$OUT/${COHORT}_chr$CHR"
run_logged convert "$PLINK2" \
    --pgen "$(p "$TOPMED_PGEN")" --pvar "$(p "$TOPMED_PVAR")" --psam "$(p "$TOPMED_PSAM")" \
    --chr "$CHR" --extract "$EXTRACT" --keep "$(p "$S/$ANCESTRY.keep")" \
    --update-sex "$(p "$S/MCPS_sex.plink.txt")" \
    --geno "$GENO_MAX" --maf "$MAF_MIN" \
    --make-bed --threads "$THREADS" --memory "$MEM_MB" --out "$OUTP"
cp "$OUTP.log" "$SCRATCH/convert_plink.log"

listed=$(nlines "$EXTRACT")
written=$(nlines "$OUTP.bim")
[ "$written" -gt 0 ] || { echo "ERROR: no variants written; check that IDs in $EXTRACT match the pvar" >&2; exit 4; }
report "| Step | Count |"
report "|---|---|"
report "| Variants in the job-30 list | $listed |"
report "| Variants written after --geno $GENO_MAX and --maf $MAF_MIN in $ANCESTRY | $written |"
report "| Samples written | $(nlines "$OUTP.fam") |"
report ""
report "plink2: $(plink_log_line "$OUTP.log" 'variants remaining after main filters')"
report "plink2: $(plink_log_line "$OUTP.log" 'removed due to missing genotype data')"
report "plink2: $(plink_log_line "$OUTP.log" 'removed due to allele frequency threshold')"
report ""

run_logged hardy "$PLINK2" --bfile "$OUTP" --hardy midp --threads "$THREADS" --memory "$MEM_MB" \
    --out "$OUTP"
for f in "$OUTP.hardy" "$OUTP.hardy.x"; do
    [ -f "$f" ] && report "HWE file $(basename "$f"): $(nlines "$f" header) variants."
done
rm -f "$OUTP.log"
report "Finished $(date -u +%Y-%m-%dT%H:%M:%SZ)."
