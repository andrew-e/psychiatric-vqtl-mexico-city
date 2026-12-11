# MCPS vQTL GWAS: action plan

How to run the MCPS contribution (edu, height, BMI; AMR) on DNAnexus project
`2025-087_GibranHemani`. Decisions and cutoffs: [DECISIONS.md](DECISIONS.md).

Every launcher in `dx/` shows what it will start and its cost cap, then asks
`Launch? [y/N]`. Each job has a hard `--cost-limit`, reads data through the
project mount, and writes to a fixed folder under `/analysis/`. Jobs print only
aggregate reports (counts, summaries, variant-level rows), which each launcher
saves to `runs/<job-id>.log`. Participant-level files never leave the project.

## Before the first run

- [ ] `dx login` (check with `dx whoami`).
- [ ] Get `ldak6.2.drm` offline from OneDrive ("Always keep on this device"), then
      `bash dx/35_upload_ldak.sh "<path>/ldak6.2.drm"` (no compute cost).
- [ ] Optional: `python3 -m unittest discover -s tests -v` (the end-to-end test
      runs only where plink2, PLINK 1.9 and R are installed; it was run in
      Claude's workspace).

## Run order

Steps 10 and 30 are independent and can run at the same time.

| Step | Command | Jobs, instance, cost cap | Writes to | Check in the report |
|---|---|---|---|---|
| 10 Sample QC, PCs, relatedness | `bash dx/10_sample_qc_pca.sh` | 1 × mem2_ssd1_v2_x16, $15 | `/analysis/samples` | QC waterfall; chrX F table by reported sex; projection r close to ±1 for PC1-10; pairs written |
| 20 Phenotypes | `bash dx/20_phenotypes.sh` | 1 × mem1_ssd1_v2_x4, $2 | `/analysis/pheno` | Exclusion counts; N per phenotype; descriptive statistics |
| 30 Variant lists | `bash dx/30_variant_lists.sh` | 1 × mem1_ssd1_v2_x2, $3 | `/analysis/variants` | About 8.2M SNPs kept, chrX about 245k; about 206k flagged as multi-allelic sites (first run, which dropped them: 8,012,550) |
| 31 Genotypes, **pilot** | `bash dx/31_genotypes.sh` (chr22) | 1 × mem2_ssd1_v2_x8, $6 | `/analysis/genotypes` | Variants listed vs written; run time and cost |
| 40 vQTL, **pilot** | `bash dx/40_vqtl.sh` (chr22, BMI) | 1 × mem2_ssd1_v2_x16, $10 | `/analysis/vqtl` | LDAK finished; predictors tested; run time and cost |
| 50 Format, **pilot** | `bash dx/50_format.sh` | 1 × mem2_ssd1_v2_x4, $3 | `/analysis/results` | Columns, HWE/INFO present, lambda, multi-allelic flag count |
| 31 Genotypes, all | `bash dx/31_genotypes.sh all` | 23 jobs, $6 each | `/analysis/genotypes` | As pilot |
| 40 vQTL, all | `bash dx/archive.sh /analysis/vqtl` then `INSTANCE=mem2_ssd1_v2_x8 bash dx/40_vqtl.sh all` | 23 jobs, $10 each | `/analysis/vqtl` | As pilot |
| 50 Format, final | `bash dx/archive.sh /analysis/results` then `bash dx/50_format.sh` | 1 job, $3 | `/analysis/results` | Lambda per phenotype; FTO variance signal for BMI |

Pilot results (9 December 2026):

| Step | Result | Time | Cost |
|---|---|---|---|
| 31 chr22 | 102,713 of 105,117 SNPs written (2,404 below MAF 1% in AMR); 137,082 samples | about 1 min of work after a 27 min wait for an instance | $0.04 |
| 40 chr22, BMI | LDAK finished; 102,713 predictors in output | 761 s with 8 LDAK threads on 16 CPUs | $0.27 |
| 50 chr22, BMI | Columns, HWE and INFO fine; **lambda 3.60**, 82 SNPs at P < 5e-8 (top 5 in chr22:40.5-41.2 Mb) | 10 s | $0.02 |
| 40 + 50 chr22, BMI, with LDAK covariates (Sex, age, PC1-PC10) | 106,407 SNPs (3,694 flagged multi-allelic); **lambda 1.08**, none at P < 5e-8 | 820 s with 16 LDAK threads on 16 CPUs | |
| 31 all chromosomes | 8,003,142 SNPs written (autosomes 7,768,994, chrX 234,148); 137,082 samples in every file | 1.5-4.5 min per chromosome | about $1 |

Passing the covariates to LDAK removed the inflation (DECISIONS.md, "Covariates in
the LDAK run"); the full run uses them.

Scaling the covariate pilot (7.7 ms per SNP per phenotype): all chromosomes for three
phenotypes is about 51 instance-hours; the longest job (chromosome 2) about 4.1 hours.
16 threads were no faster than 8 (7.7 vs 7.4 ms per SNP), so mem2_ssd1_v2_x8 instances
are recommended for the full run: about $30 in total, against about $59 on x16. If a job
runs out of memory on x8, rerun that chromosome on x16.

Full run (9-10 December 2026, 23 jobs on mem2_ssd1_v2_x8, LDAK covariates Sex, age,
PC1-PC10): every job finished and every output has all SNPs of its chromosome
(8,003,142 in total; chrX males and females 234,148 each). Cost **$45.97**; longest job
chromosome 2, 6.4 hours. Slower than estimated: about 10.4 ms per SNP for BMI and 12-13 ms
for education and height on x8, against 7.7 ms for BMI in the 16-thread pilot, so 16 threads
did help somewhat. Final formatting (step 50, job-JGJK2X003Pvbp1qX86Qxf3gb): $0.14, 28 min.
All jobs to date: $48.75. Results summary in HANDOVER.md.

Cost caps are ceilings, not estimates. The chr22 pilot (about 1.35% of
variants) measures real run time and cost; scale-up decisions use those
numbers. Re-running a step: move its old outputs aside with
`bash dx/archive.sh <folder>` (a move, nothing is deleted); launchers refuse to
write over existing outputs because DNAnexus keeps duplicate file names.

Useful while jobs run:

- `bash dx/status.sh`: state and cost of every job launched from this repo
- `bash dx/collect.sh <job-id>`: save a job's report to `runs/<job-id>.log`

## After the full run

- [ ] Check lambda and the FTO BMI signal in `results_report.md`.
- [ ] Storage: `/analysis/genotypes` will be about 290 GB (about $7 a month);
      move or delete it once results are agreed.
- [ ] Ask the MCPS access team how summary statistics may leave the project:
      genetic files carry a `prohibitExternalDownload` policy, and outputs may
      inherit it.
- [ ] Complete the consortium's cohort information document (template from Elham).
- [ ] Upload `MCPS_<pheno>_AMR.vqtl.txt.gz` (+ chrX files), `MCPS_descStats.csv` and
      `MCPS_AMR.multiallelic_snps.txt` through the KCL link once export is approved,
      with the notes in [HANDOVER.md](HANDOVER.md).

## Open questions for Elham

Listed in [HANDOVER.md](HANDOVER.md), "Points to confirm".

## What was tested offline

`tests/` runs without DNAnexus access:

- the inventory and peek scripts against a stub `dx`
- every launcher against a stub `dx` (prompting, cost caps, prerequisites,
  overwrite guard, chromosome fan-out, argument quoting)
- an end-to-end run of jobs 10-50 on a simulated MCPS-like project with real
  plink2, PLINK 1.9 and R (and a stand-in LDAK that validates its arguments).
  It checks the QC waterfall against planted problems, compares residuals with
  an independent least-squares fit, and checks that no participant ID appears in
  any report.

Not testable offline: LDAK itself (needs the binary), reading the 248 GB pgen
through the project mount at scale, and the Swiss Army Knife environment. The
chr22 pilot exists to check those cheaply.
