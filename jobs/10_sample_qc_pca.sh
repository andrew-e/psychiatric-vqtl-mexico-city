#!/usr/bin/env bash
# =============================================================================
# Job 10: sample QC, AMR selection, genetic PCs, relatedness pairs
# =============================================================================
# Inputs (project mount): GSA array bed/bim/fam, TOPMed psam, baseline CSV,
#   exome ancestry classes, exome PI_HAT pairs and unrelated list.
# Outputs (uploaded to /analysis/samples):
#   idmap.tsv               genetic sample name -> PATID
#   <ANC>.keep              QC-passed samples in the ancestry cluster (#FID IID)
#   sample_exclusions.tsv   every excluded sample with its reason
#   MCPS_sex.txt            FID IID Sex (1 male, 2 female) for LDAK --sexfile
#   MCPS_sex.plink.txt      #FID IID SEX for plink2 --update-sex
#   unrelated.keep          unrelated subset used to compute PCs
#   MCPS_pcs.tsv            FID IID PC1..PC20 (projected for every kept sample)
#   MCPS.pairs              LDAK relatives file: FID1 IID1 FID2 IID2 relatedness
#   pca.eigenval, pca.eigenvec.allele, prune.in   (variant-level PCA files)
#   sample_qc_report.md     aggregate counts only
# =============================================================================
. "$(dirname "$0")/common.sh"

report_init sample_qc
GSA="$SCRATCH/gsa"
need "$(p "$GSA_PREFIX").bed" "$(p "$GSA_PREFIX").bim" "$(p "$GSA_PREFIX").fam" \
     "$(p "$TOPMED_PSAM")" "$(p "$BASELINE_CSV")" "$(p "$WES_ANCESTRY")" \
     "$(p "$WES_GENOME")" "$(p "$WES_UNRELATED")"

# --- 1. link genotyped samples to baseline PATIDs ------------------------------------
"$PY" "$JOBS_DIR/lib/sample_qc.py" idmap --psam "$(p "$TOPMED_PSAM")" \
    --baseline "$(p "$BASELINE_CSV")" --out "$OUT/idmap.tsv" | tee -a "$REPORT"

# --- 2. array call rate and genetic sex ------------------------------------------------
report "Copying the array genotypes to local disk."
for ext in bed bim fam; do cp "$(p "$GSA_PREFIX").$ext" "$GSA.$ext"; done

run_logged missing "$PLINK2" --bfile "$GSA" --missing sample-only \
    --threads "$THREADS" --memory "$MEM_MB" --out "$SCRATCH/gsa_miss"
# chrX only: the array already codes one PAR SNP as XY, and --split-x refuses data with an XY region
run_logged chrx "$PLINK1" --bfile "$GSA" --chr X --make-bed --out "$SCRATCH/gsa_x"
run_logged splitx "$PLINK1" --bfile "$SCRATCH/gsa_x" --split-x b38 no-fail --make-bed --out "$SCRATCH/gsa_xs"
run_logged sexcheck "$PLINK1" --bfile "$SCRATCH/gsa_xs" --check-sex "$SEXCHECK_F_FEMALE_MAX" "$SEXCHECK_F_MALE_MIN" \
    --out "$SCRATCH/sexcheck"
report "chrX variants used for the sex check: $(nlines "$SCRATCH/gsa_xs.bim")."
report ""

# --- 3. QC waterfall and ancestry --------------------------------------------------------
"$PY" "$JOBS_DIR/lib/sample_qc.py" select \
    --idmap "$OUT/idmap.tsv" --smiss "$SCRATCH/gsa_miss.smiss" --sexcheck "$SCRATCH/sexcheck.sexcheck" \
    --baseline "$(p "$BASELINE_CSV")" --ancestry "$(p "$WES_ANCESTRY")" --genome "$(p "$WES_GENOME")" \
    --ancestry-class "$ANCESTRY" --max-missing "$SAMPLE_MAX_MISSING" \
    --female-max "$SEXCHECK_F_FEMALE_MAX" --male-min "$SEXCHECK_F_MALE_MIN" --dup-pihat "$DUPLICATE_PIHAT" \
    --keep-out "$OUT/$ANCESTRY.keep" --exclusions-out "$OUT/sample_exclusions.tsv" \
    --sex-out "$OUT/MCPS_sex.txt" --sex-plink-out "$OUT/MCPS_sex.plink.txt" | tee -a "$REPORT"

"$PY" "$JOBS_DIR/lib/sample_qc.py" unrelated --keep "$OUT/$ANCESTRY.keep" \
    --unrelated "$(p "$WES_UNRELATED")" --out "$OUT/unrelated.keep" | tee -a "$REPORT"

# --- 4. PCs within MCPS: prune on unrelated, compute, project everyone ---------------------
read -r PR_WIN PR_STEP PR_R2 <<< "$PCA_PRUNE"
run_logged prune "$PLINK2" --bfile "$GSA" --keep "$OUT/unrelated.keep" --autosome \
    --snps-only just-acgt --max-alleles 2 --maf "$PCA_MAF" --geno "$PCA_GENO" --hwe "$PCA_HWE" \
    --exclude range "$BUNDLE_DIR/config/long_range_ld_hg38.txt" \
    --indep-pairwise "$PR_WIN" "$PR_STEP" "$PR_R2" \
    --threads "$THREADS" --memory "$MEM_MB" --out "$SCRATCH/prune"
cp "$SCRATCH/prune.prune.in" "$OUT/prune.in"
report "SNPs kept for PCA after pruning: $(nlines "$OUT/prune.in")."

PCA_ARGS=(allele-wts "$PCA_N")
[ "$PCA_MODE" = "approx" ] && PCA_ARGS+=(approx)
run_logged pca "$PLINK2" --bfile "$GSA" --keep "$OUT/unrelated.keep" --extract "$OUT/prune.in" \
    --freq counts --pca "${PCA_ARGS[@]}" vcols=chrom,ref,alt \
    --threads "$THREADS" --memory "$MEM_MB" --out "$SCRATCH/pca"
cp "$SCRATCH/pca.eigenval" "$SCRATCH/pca.eigenvec.allele" "$OUT/"

# .eigenvec.allele columns with vcols=chrom,ref,alt: #CHROM ID REF ALT A1 PC1..PCn
LAST_COL=$((5 + PCA_N))
run_logged project "$PLINK2" --bfile "$GSA" --keep "$OUT/$ANCESTRY.keep" --extract "$OUT/prune.in" \
    --read-freq "$SCRATCH/pca.acount" \
    --score "$SCRATCH/pca.eigenvec.allele" 2 5 header-read no-mean-imputation variance-standardize \
    --score-col-nums "6-$LAST_COL" \
    --threads "$THREADS" --memory "$MEM_MB" --out "$SCRATCH/proj"
"$PY" "$JOBS_DIR/lib/sample_qc.py" pcs --sscore "$SCRATCH/proj.sscore" --eigenvec "$SCRATCH/pca.eigenvec" \
    --eigenval "$SCRATCH/pca.eigenval" --n "$PCA_N" --out "$OUT/MCPS_pcs.tsv" | tee -a "$REPORT"

# --- 5. LDAK relatives file ------------------------------------------------------------
"$PY" "$JOBS_DIR/lib/sample_qc.py" pairs --genome "$(p "$WES_GENOME")" --keep "$OUT/$ANCESTRY.keep" \
    --min "$RELATEDNESS_MIN" --out "$OUT/MCPS.pairs" | tee -a "$REPORT"

report "Finished $(date -u +%Y-%m-%dT%H:%M:%SZ)."
