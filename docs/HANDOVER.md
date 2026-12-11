# MCPS vQTL GWAS: handover notes

Draft notes to send with the MCPS results to Elham Assary (cc Neil, Gibran).
Numbers marked *final run* are filled in from the step-50 report once the full
analysis has run. Every cutoff and its reasoning is in [DECISIONS.md](DECISIONS.md).

## Analysis

| Item | MCPS |
|---|---|
| Cohort | Mexico City Prospective Study, baseline survey |
| Ancestry | AMR (exome-based ancestry class) |
| Phenotypes | `edu`, `height`, `bmi` (MCPS has no psychiatric, personality or wellbeing measures) |
| Genotypes | TOPMed-imputed hard calls, GRCh38 |
| Software | LDAK `ldak6.2.drm` (consortium build), DRM with `--relatives`; chrX with `--DRM CHRX --split-par hg38` |
| Samples | 137,082 after QC (44,682 male, 92,400 female); analysed: edu 137,004, height 135,358, BMI 135,345 |
| Variants | SNPs with INFO ≥ 0.1 and MAF ≥ 1%: 8,219,025 before the AMR frequency filter (chrX 245,126); 8,003,142 in the results (autosomes 7,768,994, chrX 234,148) |

## Files

| File | Contents |
|---|---|
| `MCPS_<pheno>_AMR.vqtl.txt.gz` | Autosomes, in the `3_FormatResults.R` layout: `SNP`, the LDAK DRM columns, `HWE` (mid-p in the AMR sample), `INFO` |
| `MCPS_<pheno>_AMR.X_females.vqtl.txt.gz` | chrX, women, with `HWE` |
| `MCPS_<pheno>_AMR.X_males.vqtl.txt.gz` | chrX, men, no `HWE` (as in the consortium script) |
| `MCPS_descStats.csv` | Descriptive statistics, as from `1_PreparePheno.R` |
| `MCPS_AMR.multiallelic_snps.txt` | One column, `SNP`: SNPs at split multi-allelic sites (below) |

SNP IDs are `chr<C>:<position>:<ref>:<alt>` on GRCh38.

## Results summary (job-JGJK2X003Pvbp1qX86Qxf3gb, 10 December 2026)

| Phenotype | Lambda: autosomes | chrX women | chrX men | SNPs at P < 5e-8 | Smallest P |
|---|---|---|---|---|---|
| Education | 1.117 | 1.165 | 1.263 | 1 | 3.3e-8 (chr11:7,979,467) |
| Height | 1.022 | 1.048 | 1.060 | 0 | 1.1e-7 (chr10:25,361,638) |
| BMI | 1.137 | 1.010 | 0.957 | 102 | 9.6e-15 (chr11:2,837,210) |

- BMI: the top signal is at chr11:2.82-2.84 Mb (11p15.5, the KCNQ1 type 2 diabetes
  locus). FTO, the expected BMI variance locus, reaches P = 8.3e-8.
- Education's inflation is higher than height's, most of all on chrX in men; see point 5.

## SNPs at split multi-allelic sites

Where a site has more than two alleles, the imputed data hold one row per
alternative allele. We kept these SNPs, filtering each row on its own, rather
than dropping the whole site; this adds 206,475 SNPs before the AMR frequency
filter (2.5%).
`MCPS_AMR.multiallelic_snps.txt` lists every one of them in the results files
(200,318 SNPs).

Please use the list rather than repeated positions to find them: after the
INFO and MAF filters usually only one row per site remains, so most of these
SNPs look like ordinary two-allele SNPs. To remove them, for example in R with
`data.table`:

```r
multi <- data.table::fread("MCPS_AMR.multiallelic_snps.txt")$SNP
res <- res[!SNP %in% multi]
```

Why they might be removed: in a split row, carriers of the other alternative
allele are usually counted with the reference group, which a variance test can
read as extra variance (normally tiny, as the other allele is mostly rare).

## Differences from the SOP and the consortium scripts

| Item | MCPS | Reason |
|---|---|---|
| Variant QC | INFO ≥ 0.1 and MAF ≥ 1% (GitHub instructions), not MAC ≥ 20 (SOP) | GitHub taken as the current version |
| Sex check | Women F < 0.5 (PLINK default 0.2); men F > 0.8 | The default flagged 2.7% of women, a smooth tail consistent with Native American ancestry and related parents; 2,414 women kept |
| Relatedness | Exome PI_HAT pairs ≥ 0.1, not KING kinship > 0.05 on HapMap3 | Pairs already computed; the HapMap3 list is GRCh37 rsIDs |
| PCs | 20 PCs computed within MCPS AMR (unrelated samples, projected to all); 10 used | The delivered exome PCs are projections onto HapMap3 axes, not within-MCPS PCs |
| Phenotypes | Implausible values set missing (height 120–210 cm, weight 30–250 kg, BMI 12–70) | Data errors |
| Education | Raw US years from `EDUGP` (SOP Table 1); a third of participants at 1 year | As the SOP asks |
| chrX | `--split-par hg38`; the comment after a line continuation in `2_vQTL_GWAS.sh` removed | MCPS is GRCh38; the comment ends the command early |
| LDAK covariates | Phenotypes residualised as in step 1, **and** `--covar` with Sex, age, PC1-PC10 in LDAK | chr22 BMI pilot: lambda 3.60 without them, 1.08 with them. Residualising removes ancestry effects on the phenotype's mean but not on its spread, which matters in an admixed sample. Adjusting inside LDAK matches the SOP's stated aim ("covariate-variance association") and the DRM model it quotes |

## Points to confirm

1. LDAK covariates: the script runs DRM without `--covar` although the
   instructions mention `--covar-numbers`. For MCPS chr22 BMI, lambda was 3.60
   without covariates and 1.08 with Sex, age and PC1-PC10 passed to LDAK. Is that
   acceptable, and should other admixed cohorts do the same?
2. Variant QC: GitHub rule (MAF ≥ 1%) as used, or the SOP's MAC ≥ 20?
3. SNPs at split multi-allelic sites: keep, or remove with the list?
4. Sex check: female cutoff F < 0.5 acceptable?
5. Education: raw years used; a third of MCPS is at the floor. Lambda is 1.12
   (chrX men 1.26), against 1.02 for height; the lumpy distribution may affect the
   median-based DRM. Transform?
6. Outliers: are the MCPS phenotype cutoffs in line with other cohorts? After
   adjustment, height still runs from −7.2 to +9.2 SD.
7. Relatedness: exome PI_HAT pairs acceptable instead of KING at 0.05?
8. Ancestry: AMR only, or also the small EUR, AFR and EAS clusters?
9. LDAK: is `ldak6.2.drm` still the build to use?
10. Cohort information document template.
