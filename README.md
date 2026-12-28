# Ancestry-Related Gaps in Oncology Pharmacogenomic Variant Coverage Across 807,162 Individuals and International Regulatory Knowledgebase and Drug-Label Annotations

Reproducible Python 3.10 and R 4.5.3 analysis pipeline, cross-language arithmetic verification (91/91 sentinel estimands), vector figure-generation scripts, and frozen summary outputs calibrating cross-ancestry oncology pharmacogenomic variant coverage in gnomAD v4.1 (N = 807,162 individuals across eight genetic ancestries) alongside dual-coded five-authority ClinPGx knowledgebase and openFDA Structured Product Labeling (SPL) audits. All primary data sources are openly accessible.

## Repository Structure

### `code/`
- `code/01_download_public_data.py` — Downloads frozen primary archives from gnomAD v4.1 GraphQL, CPIC API, ClinPGx/PharmGKB `drugLabels.zip`, and openFDA SPL API into `data/`.
- `code/02_analyze_pgx_audit.py` — Runs the complete Pillar 1 (47 strict QC-PASS variants across six core pharmacogenes including *NUDT15*\*4; 329 observed allele-level Fisher tests; coupled 10,000-draw bootstrap CIs; *DPYD* CPIC Activity Score; same-cohort pure WGS-only *UGT1A1*; M01–M14 multiverse) and Pillar 2 (dual-coded primary systemic pre-treatment vs unmodified ClinPGx concordance across all 10 authority pairs; openFDA SPL unlinked stratification) analyses.
- `code/02b_r_crossverify.R` — Independent R 4.5.3 cross-language verification across 91 Pillar 1 and Pillar 2 sentinel estimands (`max |diff| = 4.44e-16`).
- `code/03_make_figures.py` — Generates publication-ready TrueType Arial vector PDFs and 300-DPI PNGs (`Figures 1–3`) into `figures/`.
- `code/04_reproduce_from_frozen_results.py` — Zero-download one-click verification script validating SHA-256 checksums, frozen metrics, R cross-verification, and optional figure regeneration directly from `results/`.

### `results/`
- `results/master_results.json` — Complete structured statistical outputs for Pillar 1, Pillar 2, and M01–M14 sensitivities.
- `results/gnomad_variants_qcpass.csv` — Primary 47-variant QC-PASS allele-frequency summary across eight ancestries with Wilson 95% CIs and 329 `q_bh` values.
- `results/gnomad_variants_per_layer_qcpass.csv` — Complete per-layer (`primary`, `exome`, `genome`; 141 rows) AC, AN, observed homozygotes, Wilson 95% CIs, and 329 exact Fisher `p` / `q_bh` values.
- `results/clinpgx_21pair_agency_matrix.csv` — Dual-coded (primary systemic pre-treatment and unmodified archive) five-authority ClinPGx annotation matrix across 21 core CPIC Level A pairs.
- `results/multiverse_sensitivity.csv` — Fourteen-specification genomic multiverse sensitivity table (`M01–M14`).
- `results/r_crossverify.json` — Independent R 4.5.3 cross-verification audit log (91/91 PASS).

### `environment/`
- `environment/manifest_sha256.json` — SHA-256 checksums for all tracked scripts and frozen result tables.
- `environment/python_environment.txt` — Core Python 3.10 package versions.
- `environment/r_session_info.txt` — R 4.5.3 session metadata.

## Quick Verification (Zero-Download From Repository Root)

```bash
python3 code/04_reproduce_from_frozen_results.py
# To also regenerate vector PDFs and PNGs into figures/:
python3 code/04_reproduce_from_frozen_results.py --with-figures
```

## Full End-to-End Reproduction From Raw Public APIs

```bash
python3 code/01_download_public_data.py
python3 code/02_analyze_pgx_audit.py
python3 code/03_make_figures.py
```

## License

Released under the MIT License (see `LICENSE`).
