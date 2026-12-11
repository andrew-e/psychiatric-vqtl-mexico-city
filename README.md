# psychiatric-vqtl-mexico-city
Variance-QTL GWAS of psychiatric and neurodevelopmental traits: Mexico City Cohort

Mexico City Prospective Study (MCPS) contribution to the vQTL GWAS meta-analysis
(SOP `vQTL_GWAS_SOP_0926`; consortium pipeline at
[Elham-Assary/Psychiatric_vQTL](https://github.com/Elham-Assary/Psychiatric_vQTL)).
Analysis runs on DNAnexus, project `2025-087_GibranHemani`.

## Start here

- [docs/ACTION_PLAN.md](docs/ACTION_PLAN.md): run order, commands, cost caps, checks
- [docs/DECISIONS.md](docs/DECISIONS.md): every analysis decision and cutoff, for the steering committee
- [config/mcps.env](config/mcps.env): the settings themselves

## Layout

| Path | Purpose |
|---|---|
| `config/mcps.env` | Paths, file locations and every analysis setting |
| `dx/10_sample_qc_pca.sh` ... `dx/50_format.sh` | Launchers, run on your machine: confirm, cost cap, start Swiss Army Knife job(s), save the report |
| `dx/lib.sh` | Shared launcher helpers |
| `dx/status.sh`, `dx/collect.sh`, `dx/archive.sh` | Job status, fetch a report, move old outputs aside |
| `jobs/` | Scripts that run inside the DNAnexus jobs (uploaded as a bundle at each launch) |
| `R/prepare_pheno.R` | Phenotype preparation, consortium model in base R |
| `dx/00_inventory.sh`, `dx/01_peek_formats.py`, `dx/02_platform_peek.sh` | One-off project inventory (done 7 December 2026) |
| `tests/` | Offline tests: stub `dx`, simulated MCPS-like project, stand-in LDAK |
| `inventory/`, `runs/` | Inventory outputs and job logs (git-ignored) |

## Tests

```bash
python3 -m unittest discover -s tests -v
```

The end-to-end pipeline test needs plink2, PLINK 1.9 and R; it is skipped otherwise.
