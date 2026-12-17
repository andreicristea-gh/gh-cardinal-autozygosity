# Autozygosity, rare variants and gene expression in Genes & Health

Analysis code for the PhD thesis *[thesis title]* (Andrei Cristea, [university], 2026).

The analyses use data from **Genes & Health** (British Bangladeshi and British Pakistani
volunteers) and the **Cardinal** single-cell study of blood immune cells. They
cover three parts of the thesis:

- **Chapter II**: runs of homozygosity (ROH) and autozygosity (FROH), population structure, and enrichment of rare coding variants inside ROHs
- **Chapter III**: effects of rare predicted loss-of-function (pLoF) and homozygous missense variants on cell-type gene expression, using single-variant and gene-burden models
- **Chapter IV**: health-record phenotypes of carriers of variants in loss-of-function-intolerant genes, with replication in non-Cardinal participants

Individual-level data can only be analysed inside the Genes & Health Trusted Research
Environment (TRE). For this reason, the repository contains code only and no data or results.

## Repository layout

```
config.R          all file paths (the only file to edit)
R/utils.R         shared helper (gnomAD pLI per gene)
R/01-16_*.R       analysis scripts, numbered in run order
```

| Script | What it does | Thesis |
|---|---|---|
| `01_donor_table.R` | Builds the donor-level ROH table (FROH, ROH counts and lengths, age, sex, ethnicity) | 2.2 |
| `02_cohort_description.R` | Describes the cohort: age, sex, ethnicity and recruitment year | 2.3.1 |
| `03_roh_descriptives.R` | Summarises ROHs per donor and per segment, with correlations, adjusted models, chromosome size and Bangladeshi vs Pakistani comparisons | 2.3.2–2.3.4 |
| `04_population_structure.R` | Relates FROH and PHET to the genome-wide PCs. Sensitivity analysis excluding ethnicity-discordant donors | 2.3.5, S.2 |
| `05_variant_tables.R` | Builds the pLoF and homozygous missense tables for Cardinal donors: genotypes, zygosity, and ROH status of each carrier | 3.2.1–3.2.2 |
| `06_reference_ancestry.R` | Compares genetic ancestry with self-report, projects donors onto 1000 Genomes and HGDP, and relates Pakistani reference groups to FROH | 2.2.2, 2.3.5, Fig S.6 |
| `07_rare_variant_enrichment.R` | Tests whether rare coding variants fall inside the carrier's own ROHs more often than expected (callable target) | 2.2.6, 2.3.6 |
| `08_single_variant_models.R` | Fits the single-variant expression models: the main row-per-observation model and the per-donor sensitivity model | 3.2.3, 3.3.1–3.3.2 |
| `09_burden_models.R` | Fits the gene-level burden models, plus a sensitivity analysis adjusting for genetic ancestry | 3.2.4, 3.3.3 |
| `10_calibration_and_convergence.R` | Checks genomic inflation by MAF and carrier count, compares het vs hom effects, and finds convergent genes | 3.3.1–3.3.4, Fig S.4 |
| `11_ehr_overview.R` | Gives an overview of the health-record phenotypes | 4.2.1, Fig S.1 |
| `12_candidates_and_discovery.R` | Selects pLI = 1 candidates, counts carriers in all of Genes & Health, runs the discovery tests and the permutation null, and compiles the summary of revised results | 4.2.2–4.2.3, S.10 |
| `13_replication.R` | Runs Firth replication in non-Cardinal participants and assigns the three tiers. Follow-up of REST (relatedness) and NUMA1 | 4.2.4–4.3.3 |
| `14_ld_and_frequency_tables.R` | Computes LD with GWAS lead variants, frequencies vs gnomAD, and zygosity and ROH status of carriers | 4.3.4, S.5, S.6 |
| `15_figures_chapter3.R` | Chapter III figures and tables | 3.3 |
| `16_figures_chapter4_and_2.R` | Chapter IV figures and tables, plus the Chapter II enrichment figure | 4.2–4.3, 2.3.5 |

Each script lists its inputs and outputs in its header. Intermediate results are written to
`OUT_DIR` as `.rds` / `.csv` files and figures to `FIG_DIR` (both set in `config.R`).
Scripts 08 and 09 save a checkpoint per cell type, so they can be restarted.

## Running

1. Edit the paths in `config.R`.
2. Run the scripts in numbered order from the repository root, for example:
   ```
   Rscript R/01_donor_table.R
   ```
   Scripts 01–04 depend only on the ROH and array files. Scripts 05 onwards depend on the
   outputs of the earlier scripts, as listed in each header.

### Inputs prepared in the TRE (code not included)

These inputs were produced in the TRE by steps that are not part of this repository:

| Input | Description |
|---|---|
| PLINK `--homozyg` output (`cfg$plink_roh_*`) | ROH calls on the genotyping array, with the parameters given in thesis section 2.2 |
| `cfg$array_pca_eigenvec` | Genome-wide PCA of the LD-pruned array data (PLINK `--pca`) |
| `cfg$lof_produced_genotypes` | pLoF genotypes called in-house with plink2 |
| `OUT_DIR/r2_rare_coding.tsv`, `OUT_DIR/r2_lowMQ_sites.tsv` | Rare coding variants of the analysed genes and low-mapping-quality sites, extracted from the INFO fields of the 54k exome `.pvar` |
| `OUT_DIR/r2_model_inputs_lof.rds` | Pseudobulk expression per cell type and model inputs: `expr`, `donors`, `obs`, `covars`, `gene_carriers`, `roh_at`, `roh_ok` |
| `OUT_DIR/r2_ehr_phenotypes_clean.rds` | Donor × phenotype matrix (0/1/NA) from the Genes & Health curated phenotypes, with sex |

Not included in this repository:

- The immune cell-count model of thesis section 2.3.6
- ROH results from UK Biobank and Moli-sani (Figures 2.3.2-5 and 2.3.2-6), which collaborators provided

## Requirements

- R ≥ 4.2, with the packages data.table, dplyr, tidyr, ggplot2, patchwork, ggrepel, scales, lubridate, broom, gridExtra, MASS, sandwich, lmtest, logistf and bigsnpr
- plink2 on the PATH (or set `cfg$plink2`)

## Data access

Genes & Health data are available to approved researchers through the Genes & Health TRE
(https://www.genesandhealth.org). Cardinal data are available through the Cardinal
consortium. Researchers must follow the TRE rules for exporting results. All exported
results must be aggregate counts.

## License

MIT (see `LICENSE`).
