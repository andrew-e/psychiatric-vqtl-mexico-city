#!/usr/bin/env bash
# =============================================================================
# Job 40 <chrom> [phenos]: LDAK DRM vQTL GWAS for one chromosome
# =============================================================================
# Mirrors the consortium's scripts/2_vQTL_GWAS.sh, per chromosome, with two
# fixes: --split-par is hg38 (MCPS is GRCh38), and the chrX command has no
# comment after a line continuation (in the consortium script that comment
# ends the command early, so chrX would run without --relatives).
# Outputs (uploaded to /analysis/vqtl):
#   MCPS_<pheno>_AMR_chr<C>.DRM.all            (autosomes)
#   MCPS_<pheno>_AMR_chrX.DRM.males / .females (chrX)
#   vqtl_chr<C>_report.md
# =============================================================================
. "$(dirname "$0")/common.sh"

CHR="${1:?usage: 40_vqtl.sh <chromosome> [\"phenos\"]}"
PHENO_LIST="${2:-$PHENOS}"
report_init "vqtl_chr$CHR"
S="$OUT_ROOT/samples"; P="$OUT_ROOT/pheno"; G="$OUT_ROOT/genotypes"
BFILE_SRC="$(p "$G/${COHORT}_chr$CHR")"
need "$(p "$LDAK_PATH")" "$BFILE_SRC.bed" "$BFILE_SRC.bim" "$BFILE_SRC.fam" \
     "$(p "$P/$COHORT.vQTL.pheno")" "$(p "$P/${COHORT}_covars.txt")" \
     "$(p "$S/$COHORT.pairs")" "$(p "$S/$ANCESTRY.keep")"

LDAK="$SCRATCH/ldak"
cp "$(p "$LDAK_PATH")" "$LDAK"; chmod +x "$LDAK"
BFILE="$SCRATCH/${COHORT}_chr$CHR"
for ext in bed bim fam; do cp "$BFILE_SRC.$ext" "$BFILE.$ext"; done
grep -v '^#' "$(p "$S/$ANCESTRY.keep")" > "$SCRATCH/keep.txt"      # LDAK ID lists take no header

LDAK_NTHREADS="${LDAK_THREADS:-$THREADS}"
report "LDAK threads: $LDAK_NTHREADS of $(nproc) CPUs."
COVARS_FILE="$(p "$P/${COHORT}_covars.txt")"
COVAR_ARGS=()
if [ -n "${LDAK_COVAR_NUMBERS:-}" ]; then
    # LDAK counts covariate columns after FID and IID: "1-12" means columns 3-14
    COVAR_ARGS=(--covar "$COVARS_FILE" --covar-numbers "$LDAK_COVAR_NUMBERS")
    names="$(head -n 1 "$COVARS_FILE" | awk -v r="$LDAK_COVAR_NUMBERS" \
        '{n = split(r, a, "-"); lo = a[1]; hi = (n > 1 ? a[2] : a[1]); s = "";
          for (i = lo + 2; i <= hi + 2 && i <= NF; i++) s = s (s == "" ? "" : " ") $i; print s}')"
    report "LDAK covariates (--covar-numbers $LDAK_COVAR_NUMBERS of ${COHORT}_covars.txt): $names."
else
    report "LDAK covariates: none (phenotypes are pre-residualised, as in the consortium script)."
fi
report ""
report "| Phenotype | Analysis | Predictors in output | Seconds |"
report "|---|---|---|---|"
for PH in $PHENO_LIST; do
    OUTP="$OUT/${COHORT}_${PH}_${ANCESTRY}_chr$CHR"
    START=$(date +%s)
    if [ "$CHR" = "X" ]; then
        run_logged "ldak_$PH" "$LDAK" \
            --linear "$OUTP" \
            --bfile "$BFILE" \
            --keep "$SCRATCH/keep.txt" \
            --pheno "$(p "$P/$COHORT.vQTL.pheno")" \
            --sexfile "$(p "$P/${COHORT}_covars.txt")" \
            --pheno-name "$PH" \
            --DRM CHRX \
            --split-par "$SPLIT_PAR" \
            --max-threads "$LDAK_NTHREADS" \
            --exclude-long-alleles YES \
            --relatives "$(p "$S/$COHORT.pairs")" \
            ${COVAR_ARGS[@]+"${COVAR_ARGS[@]}"}
        for part in males females; do
            f="$OUTP.DRM.$part"
            [ -f "$f" ] || { echo "ERROR: LDAK did not write $f" >&2; exit 5; }
            report "| $PH | chrX $part | $(nlines "$f" header) | $(( $(date +%s) - START )) |"
        done
    else
        run_logged "ldak_$PH" "$LDAK" \
            --linear "$OUTP" \
            --bfile "$BFILE" \
            --keep "$SCRATCH/keep.txt" \
            --pheno "$(p "$P/$COHORT.vQTL.pheno")" \
            --pheno-name "$PH" \
            --DRM AUTOSOMES \
            --max-threads "$LDAK_NTHREADS" \
            --exclude-long-alleles YES \
            --relatives "$(p "$S/$COHORT.pairs")" \
            ${COVAR_ARGS[@]+"${COVAR_ARGS[@]}"}
        f="$OUTP.DRM.all"
        [ -f "$f" ] || { echo "ERROR: LDAK did not write $f" >&2; exit 5; }
        report "| $PH | autosomal | $(nlines "$f" header) | $(( $(date +%s) - START )) |"
    fi
done
report ""
report "Variants in the input .bim: $(nlines "$BFILE.bim")."
report "Finished $(date -u +%Y-%m-%dT%H:%M:%SZ)."
