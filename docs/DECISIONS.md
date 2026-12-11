# MCPS vQTL GWAS: analysis decisions

Record of every analysis choice for the MCPS contribution, for the steering
committee (Elham Assary; cc Neil, Gibran). Values are set in `config/mcps.env`;
each job's report gives the exact counts affected. Decisions dated 9 December
2026 unless stated. Items marked **confirm** are awaiting Elham's view.

## Scope

| Item | Decision | Notes |
|---|---|---|
| Phenotypes | `edu`, `height`, `bmi` | MCPS has no psychiatric, personality or wellbeing measures (baseline and resurvey data dictionaries). The consortium wants these three regardless. |
| Ancestry | `AMR` only | Exome-based ancestry classes: AMR 140,226; EUR 264; AFR 241; EAS 212; unknown 103 (of 141,046). The small clusters pass the SOP minimum of 150 but are not analysed. **confirm** |
| Genome build | GRCh38 | `--split-par hg38` for chrX (the consortium script defaults to hg19). |
| Variant IDs | `chr<chrom>:<pos>:<ref>:<alt>` | As in the TOPMed pvar. |

## Variant QC (GitHub instructions, not the SOP)

| Rule | Value | Notes |
|---|---|---|
| Variant type | SNPs (single-base alleles); SNPs at split multi-allelic sites kept and flagged | Decided 9 December 2026; see below. 26.6M rows sit at 13.0M positions with more than one row. Each row is filtered on its own; an ID that appears twice at a position is dropped. `MULTIALLELIC` in `config/mcps.env`. |
| Imputation quality | `impute_info` ≥ 0.1 | From the delivered qctool snpstats file. |
| Minor allele frequency | ≥ 1% | Applied to snpstats (all 140,831 samples), then again by plink2 in the AMR analysis sample. |
| Variant missingness | ≤ 5% | plink2 `--geno 0.05` on the hard calls, in the AMR sample. |
| HWE | Not filtered | HWE mid-p reported per variant in the AMR sample (autosomes; chrX females). |
| Effect | 8,219,025 SNPs before AMR-specific filters (chrX 245,126), of which 206,475 flagged as at split multi-allelic sites (step 30, job-JGGk52j03PvyVKj4vGPbpQ05) | The first step-30 run, which dropped multi-allelic sites, kept 8,012,550 (chrX 237,306). 1,064,312 rows repeat an allele pair already at their position and are dropped; none of them would have passed as SNPs (the total equals the earlier estimate, which counted every row). The SOP rule (INFO ≥ 0.1 and MAC ≥ 20, no MAF filter) would keep 57,124,594 SNPs. **confirm** which rule applies. |

Genotypes are the delivered TOPMed hard calls (`GT.pgen`), converted per
chromosome to PLINK 1 `.bed` for LDAK.

### SNPs at split multi-allelic sites (decided 9 December 2026)

At a site with more than two alleles, the imputed data hold one row per
alternative allele. The first step-30 run dropped every row at such sites,
removing 206,475 SNPs that pass INFO and MAF. They are now kept, each row filtered
on its own, and listed so they can be removed later:

- step 30 writes `multiallelic_chr<C>.txt` and reports how many kept SNPs are flagged;
- step 50 writes `MCPS_AMR.multiallelic_snps.txt`, the flagged SNPs present in the
  results, delivered with the results files (see HANDOVER.md).

The list is needed because after filtering usually only one row per site
remains, so these SNPs look like ordinary two-allele SNPs in the results.
Possible concerns: in a split row, carriers of the other alternative allele are
usually counted with the reference group, which a variance test can read as
extra variance (normally tiny, as the other allele is mostly rare); and two rows
at one position can trip tools that match on position rather than on
`chr:pos:ref:alt`. LDAK only warns about SNPs sharing a position (checked in the
6.2 source). Cost: about 2.6% more SNPs. **confirm** with Elham whether to keep
or remove them.

## Sample QC (SOP 4.1)

Applied in this order; each job-10 report has the counts.

| Step | Rule |
|---|---|
| Linkage | Genotyped sample names embed the baseline `PATID`; samples whose name holds no PATID in the baseline file are dropped. |
| Call rate | GSA array sample call rate ≥ 95%. |
| Sex check | PLINK 1.9 `--check-sex` on array chrX (non-PAR after `--split-x b38`): F < 0.5 female, F > 0.8 male. Excluded if genetic sex differs from baseline reported sex, or F is between 0.5 and 0.8 (ambiguous). The female cutoff is relaxed from PLINK's default of 0.2; see below. **confirm** |
| Duplicates | Same `PATID` twice, or exome PI_HAT > 0.9: keep the sample with the better call rate. |
| Ancestry | Must have an exome ancestry class, and it must be AMR. Genotyped samples with no exome record (370) are therefore excluded. |

### Sex-check cutoff for women (decided 9 December 2026, after the first step-10 run)

The first run used PLINK's defaults (female F < 0.2, male F > 0.8). Of the samples
passing the call-rate filter, 2,465 reported women (2.7% of women) had F between
0.2 and 0.8 and were excluded as "ambiguous", against 28 reported men. Only 60
samples had a genetic sex opposite to the reported one.

The asymmetry points to the cutoff, not to sample problems. chrX F measures
excess homozygosity against allele frequencies estimated from the whole sample.
Women with high Native American ancestry, or whose parents are related, have
more homozygous X chromosomes, so their F is higher than in a homogeneous
European sample, without any doubt about their sex. Men are unaffected
(hemizygous X gives F close to 1).

Decision: female F < 0.5; male cutoff unchanged at F > 0.8. Clear mismatches are
still excluded. Women with F from 0.5 to 0.8 remain excluded as ambiguous.

| Run | Cutoffs | Ambiguous, reported women | Ambiguous, reported men | Mismatch | Final AMR sample |
|---|---|---|---|---|---|
| First (9 Dec 2026) | 0.2 / 0.8 | 2,465 | 28 | 60 | 134,712 (44,682 male, 90,030 female) |
| Rerun (9 Dec 2026, job-JGGZkgj03PvbJ8349fXFB5q0) | 0.5 / 0.8 | 51 | 21 | 67 | 137,082 (44,682 male, 92,400 female) |

The step-10 report now shows the F distribution by reported sex (counts in 0.1
bands and percentiles) and how many women are kept only because of the relaxed
cutoff. **confirm** with Elham.

Rerun result: 2,414 women with F from 0.2 to 0.5 are now kept (2.6% of the 93,209
reported women passing the call-rate filter). Women's F tails off smoothly rather
than forming a separate group, which fits ancestry or relatedness rather than
sample problems:

| chrX F | Reported women | Reported men |
|---|---|---|
| < 0.2 | 90,717 | 33 |
| 0.2 to < 0.3 | 2,090 | 3 |
| 0.3 to < 0.4 | 237 | 3 |
| 0.4 to < 0.5 | 87 | 1 |
| 0.5 to < 0.8 (ambiguous, excluded) | 51 | 21 |
| >= 0.8 | 27 | 45,063 |

Women's F percentiles: 1% −0.218, 50% 0.011, 99% 0.240. Mismatches rose from 60
to 67 because 7 reported men with F from 0.2 to 0.5, ambiguous in the first run,
now count as genetically female.

## Genetic principal components (computed within MCPS)

The exome PCs delivered with the data are projected on HapMap3 continental
axes, so PCs were computed within MCPS instead.

| Setting | Value |
|---|---|
| Genotypes | GSA array, autosomes, biallelic A/C/G/T SNPs |
| SNP filters (in unrelated AMR) | MAF ≥ 5%, missingness ≤ 2%, HWE p ≥ 1e-6 |
| Excluded regions (approximate, GRCh38) | MHC chr6:25-35 Mb; 8p23 inversion chr8:7-13 Mb; 17q21 inversion chr17:44-48 Mb; LCT chr2:133-138 Mb; chr11:45-58 Mb |
| LD pruning | `--indep-pairwise 200 50 0.1` |
| Samples used to compute | AMR samples in the exome "2nd-degree unrelated" list (no 1st- or 2nd-degree relatives) |
| Method | plink2 `--pca 20 approx allele-wts`; every AMR sample (unrelated and relatives) scored with `--score ... variance-standardize`, so all samples share one scale |
| Covariates | PC1 to PC10 |

## Relatedness (LDAK `--relatives`)

| Setting | Value |
|---|---|
| Source | Exome PLINK IBD file `MCPS_Freeze_150.NF.pVCF.genome.FILTERED.genome` (PI_HAT) |
| Pairs kept | PI_HAT ≥ 0.1 with both samples in the analysis set; written as FID1 IID1 FID2 IID2 relatedness |
| Coverage | Complete to 2nd degree; 3rd degree partial (computed within ancestry at PI_HAT ≥ 0.1875, plus pedigree-refined pairs inside first-degree networks) |
| Consortium script | KING kinship > 0.05 on HapMap3 SNPs (equivalent relatedness > 0.1). Using the exome pairs avoids a large KING job. **confirm** |

## Phenotypes

| Phenotype | Definition | Exclusions |
|---|---|---|
| `height` | Baseline measured height (`HEIGHT`), rounded to the nearest cm (half up), as the SOP asks | < 120 cm or > 210 cm set missing. In the full baseline file 100 participants are below 120 cm; none above 210. |
| `bmi` | Baseline `WEIGHT` rounded to the nearest kg, divided by squared rounded height in metres (SOP) | Missing if height is excluded, weight < 30 or > 250 kg (12 in the full baseline file), or BMI < 12 or > 70 (31 in the full baseline file). |
| `edu` | `EDUGP` mapped to US years of schooling (SOP Table 1); raw years, not transformed | None. Mapping below. |

| EDUGP code | Meaning | ISCED | US years |
|---|---|---|---|
| 1, 2, 3 | Illiterate; reads; reads and writes | 0 | 1 |
| 4 | Incomplete elementary | 0 | 1 |
| 5 | Complete elementary | 1 | 7 |
| 6 | Technical studies with complete elementary | 1 | 7 |
| 7 | Incomplete middle school | 1 | 7 |
| 8 | Complete middle school | 2 | 10 |
| 9 | Technical studies with complete middle school | 2 | 10 |
| 10 | High school | 3 | 13 |
| 11 | Technical studies with complete high school | 4 | 15 |
| 12 | Incomplete university | 3 | 13 |
| 13 | Complete university | 5 (first stage) | 19 |
| 14 | Postgraduate (master's or doctorate, not separable) | 5 or 6 | 20 |

In the full baseline file this gives 1 year: 33.7%; 7: 31.7%; 10: 19.2%;
13: 7.0%; 15: 1.4%; 19: 6.4%; 20: 0.5%. A third of participants sit at the
floor and there are seven values, so a variance test may partly reflect mean
effects. Analysed as raw years per the SOP; flagged for Elham.

## Model and covariates

- Residualisation exactly as `scripts/1_PreparePheno.R`:
  `pheno ~ Sex * (age + age^2) + PC1 + ... + PC10`, residuals standardised.
  Implemented in base R (`R/prepare_pheno.R`) because the job image may lack
  `data.table` and `psych`; outputs and descriptive-statistics columns match.
- `Sex`: baseline `MALE` (1 = male → 1; 0 = female → 2).
- `age`: baseline self-reported age in years (`AGE`; date of birth was not asked).

## vQTL analysis

- LDAK DRM per chromosome, mixed model with `--relatives`, `--exclude-long-alleles YES`, as `scripts/2_vQTL_GWAS.sh`.
- chrX: `--DRM CHRX --sexfile --split-par hg38`, males and females separately.
- Results formatted as `scripts/3_FormatResults.R`: `MCPS_<pheno>_AMR.vqtl.txt.gz` (+ `X_females`, `X_males`), with HWE mid-p and INFO.
- The variance test is LDAK's `P_LIN`: for each SNP, the absolute deviation from the
  genotype-specific median, regressed on the SNP (1 df) in the relatives mixed model
  (`singleh.c`). `P_ADD`, `P_DOM` and `P_GEN` are the 2-df additive and dominance model.

### Covariates in the LDAK run (decided 9 December 2026)

The consortium script runs LDAK without `--covar`: the phenotypes are residualised
for sex, age and PC1-10 beforehand (step 20). Its comments and the step-2
instructions do mention `--covar-numbers`, so covariates may have been intended.

The chr22 BMI pilot without covariates gave **lambda 3.60** (102,713 SNPs; 82 at
P < 5e-8, the top 5 in chr22:40.5-41.2 Mb; job-JGGjz8003Pvpg04B72Qy0V39). Likely cause:
residualising removes ancestry effects on the *mean* of BMI but not on its
*spread*. If the spread differs with Native American vs European ancestry, every
SNP whose frequency differs between those ancestries looks like a vQTL. In an
admixed sample of 137,082 that affects most SNPs; the relatives model only covers
close relatives, not ancestry. With `--covar`, LDAK regresses the covariates out of
each SNP's absolute-deviation phenotype and out of the genotypes.

Test: the chr22 BMI pilot was rerun with `LDAK_COVAR_NUMBERS="1-12"` (Sex, age,
PC1-PC10 from `MCPS_covars.txt`). Lambda fell from 3.60 to 1.08 and the chr22:40.5-41.2 Mb
signals disappeared, consistent with the inflation coming from ancestry rather than biology.

**Decision (Andrew Elmore, 9 December 2026): keep both adjustments.** The full run
residualises the phenotypes as the consortium does (step 20) *and* passes Sex, age and
PC1-PC10 to LDAK. **confirm** with Elham.

The two steps do different jobs, so this adds to the consortium method rather than
replacing it:

| | Residualising before LDAK (consortium, kept) | Covariates inside LDAK (added) |
|---|---|---|
| Adjusts | The phenotype's mean for sex, age and PCs | Each SNP's absolute-deviation phenotype, and the genotypes, for the same covariates |
| Removes | Differences in level by sex, age or ancestry (without it every deviation is inflated) | Differences in spread by covariate; with PCs, by ancestry |
| Sufficient alone? | When spread is similar across ancestries, roughly true in homogeneous European cohorts | No; it relies on the residualising |

Why this fits the consortium's own materials:

1. The SOP (section 3, p. 6) gives the purpose of residualising as accounting for
   "covariate-variance association with phenotype". Residualising adjusts only the mean;
   adjusting inside LDAK is what removes covariate-variance associations.
2. The DRM model quoted in the SOP (section 6, p. 9, from Marderstein et al.) includes a
   covariate term: Z = b0 + bG G + bC' C + e.
3. `2_vQTL_GWAS.sh` and the step-2 instructions tell users to set `--covar-numbers`,
   although the command itself has no `--covar`.

The PCs are what remove the inflation: sex and age are not related to genotype, so they
cannot inflate test statistics genome-wide; including them only reduces noise.

Limits of the evidence: one chromosome and one phenotype; a PCs-only run (which would
show directly that ancestry is the cause) has not been done. Check lambda for every
phenotype after the full run, and an LD score regression intercept, to separate
polygenic signal from leftover bias.

Full run with covariates (10 December 2026): lambda for autosomes 1.117 (education),
1.022 (height), 1.137 (BMI); chrX 0.96-1.26 (highest for education in men). Table in
HANDOVER.md, "Results summary".

| Pilot (chr22, BMI) | LDAK covariates | Lambda | P < 5e-8 |
|---|---|---|---|
| job-JGGg09Q03PvbJ8349fXFBjzq | none (consortium script) | 3.60 | 82 |
| job-JGGp58Q03Pvz5K5vbPXQZFg2 (format: job-JGGq9pj03Pvb2v66KjyKFZ7X) | Sex, age, PC1-PC10 | 1.08 (1.076) | 0 (min P 5.5e-5) |

The rerun also included the SNPs at split multi-allelic sites: 106,407 SNPs, of which
3,694 flagged.

### LDAK executable

| Build | Where | Size (bytes) | `--DRM`, `--sexfile`, `--split-par` | Variant column in `.DRM.*` |
|---|---|---|---|---|
| `ldak6.2.drm` (consortium) | From Elham; copy in OneDrive "033 - vQTL Psychiatric Traits" | 22,765,424 | Yes (consortium scripts) | `Predictor` (what `3_FormatResults.R` expects) |
| `ldak6.2.linux` (public) | `github.com/dougspeed/LDAK`, `Old_Executables/` | 22,984,552 | Yes (checked in `Old_Source_Code/Source_ldak6.2.zip`) | `Predictor` |
| `ldak7.01.linux` (public, current) | `github.com/dougspeed/LDAK`, repo root | not checked | Yes (checked in `Source_Code/`) | `SNP` |

- Using the consortium build. The public 6.2 build is a different file (sizes differ), so it is only a fallback. **confirm** with Elham that `ldak6.2.drm` is still the version to use.
- `format_results.py` accepts either `Predictor` or `SNP` and uses `P_LIN` for the QC summary.
- LDAK 6.2 refuses `--chr` with `--DRM CHRX` and reads `--sexfile` by a `Sex` column coded 1 = male, 2 = female. `MCPS_covars.txt` meets both.

## Issues found in the consortium scripts

1. `2_vQTL_GWAS.sh`, chrX block: `--split-par hg19 \  ### specify as hg19 or hg38` puts a comment after the line continuation, so the command ends there; LDAK runs without `--max-threads`, `--exclude-long-alleles` or `--relatives`, and the next line fails. Reproduced.
2. The chrX block defaults to hg19.
3. The HapMap3 SNP list for KING is rsID-based (GRCh37); it would not match `chr:pos:ref:alt` IDs on GRCh38.
4. `conda create` runs on every call although the `ldak6.2.drm` binary is used.
5. SOP and GitHub instructions disagree on variant QC (MAC ≥ 20 with no MAF filter vs MAF ≥ 1%).
