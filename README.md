# GMMAT GWAS / MR Analysis Scripts

R and shell scripts for running genome-wide association studies (GWAS), rare variant burden tests, transcriptome-wide association studies (TWAS), and Mendelian randomization (MR) analyses. These scripts were used in the analyses described in **[manuscript title and citation — update before publishing]**.

---
  
  ## Scripts
  
  | Script | Description |
  |---|---|
  | `descriptive_figures.Rmd` | cohort descriptive figures |
  | `gmmat_gwas.R` | Genome-wide score test across all variants using `glmmkin` + `glmm.score` |
  | `gmmat_wald.R` | Targeted Wald test on a pre-specified SNP list using `glmmkin` + `glmm.wald` |
  | `smmat.R` | Gene-based rare variant aggregation tests using `glmmkin` + `SMMAT` (O and E tests) |
  | `run_grex.sh` | Predicts genetically regulated gene expression (GReX) per tissue using PrediXcan |
  | `gmmat_twas.R` | TWAS score test against PrediXcan-predicted expression using `glmmkin` + `glmm.score` |
  | `MR_analysis.R` | Full MR pipeline: two-sample MR (IVW, MR Egger, Weighted Median), single-SNP scatter plots, MR-PRESSO, heterogeneity and pleiotropy tests |
  | `stratification_heatmap.Rmd` | Population stratification analysis to evaluate inverse trends in AFR population |
  
  
  All GWAS/TWAS/SMMAT scripts fit a null GLMM that accounts for population structure and cryptic relatedness via a genomic relatedness matrix (GRM). MR scripts depend on harmonised data objects produced by `mr_analysis.R`.

---
  
  ## Dependencies
  
  ### R packages
  
  - R (≥ 4.0 recommended)
- [GMMAT](https://github.com/hanchenphd/GMMAT): `devtools::install_github("hanchenphd/GMMAT")`
- [TwoSampleMR](https://github.com/MRCIEU/TwoSampleMR): `remotes::install_github("MRCIEU/TwoSampleMR")`
- Matrix, dplyr, tidyverse, ggplot2, ggrepel, forcats

```r
install.packages(c("devtools", "remotes", "Matrix", "dplyr",
                   "tidyverse", "ggplot2", "ggrepel", "forcats"))
devtools::install_github("hanchenphd/GMMAT")
remotes::install_github("MRCIEU/TwoSampleMR")

# Optional (required if using GDS genotype files)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("SeqArray", "SeqVarTools"))
```

### Shell / Python (for TWAS only)

- Python 3 with [PrediXcan (MetaXcan)](https://github.com/hakyimlab/MetaXcan)
- Conda environment with required Python packages
- Tissue-specific elastic net model databases (.db files)

---
  
  ## Usage
  
  ### GWAS, Wald, and SMMAT
  
  All three R scripts are run from the command line with two positional arguments:
  
  ```bash
Rscript gmmat_gwas.R <pop> <pheno>
  Rscript gmmat_wald.R <pop> <pheno>
  Rscript smmat.R      <pop> <pheno>
  ```

| Argument | Description |
  |---|---|
  | `<pop>` | Population label (e.g., `AFR`, `EUR`, `AFR3`, `EUR3`) |
  | `<pheno>` | Phenotype column name from the phenotype file. Names containing `VE` or `HYPERLIPIDEMIA` use a binary logistic model; all others use a Gaussian (linear) model. |
  
  **Example:**
  ```bash
Rscript gmmat_gwas.R EUR logIL.1b
Rscript gmmat_wald.R AFR VE_ANALYSIS_ATHERO
Rscript smmat.R      EUR logIL.1b
```

### WGS variant calling

The `Snakefile` defines the full variant calling pipeline that produced the input VCFs for all downstream analyses. It is run with Snakemake and coordinates the following steps. Reference genome: GRCh38 full analysis set + decoy + HLA.

```bash
snakemake --cores <N> --resources mem_mb=<MB>
  ```

Update the path variables at the top of the `Snakefile` before running.

**Step 1 — FastQC (raw reads)**
  Quality assessment of raw reads: base quality, GC content, duplication levels, adapter contamination.

**Step 2 — Adapter trimming (Trimmomatic v0.39, paired-end mode)**
  - `ILLUMINACLIP:TruSeq3-PE.fa:2:30:10:2:True`
- `LEADING:3`, `TRAILING:3`, `MINLEN:36`
- Only paired trimmed reads retained for downstream analysis.

**Step 3 — FastQC (trimmed reads)**
  Re-evaluation after trimming to confirm adapter removal and acceptable base quality.

**Step 4 — Alignment (BWA-MEM)**
  - Reference: GRCh38_full_analysis_set_plus_decoy_hla
- Key flags: `-K 100000000 -Y -t <threads>`
- Illumina read group information added (ID, LB, PL, PU, SM)
- Output BAMs sorted and indexed with SAMtools.

**Step 5 — Duplicate marking (GATK MarkDuplicatesSpark)**
  PCR duplicates marked; duplication metrics retained.

**Step 6 — Base Quality Score Recalibration (GATK BaseRecalibrator + ApplyBQSR)**
  Known variant resources:
  - dbSNP138
- Mills and 1000G gold standard indels
- Homo_sapiens_assembly38 known indels

**Step 7 — Per-sample variant calling (GATK HaplotypeCaller, GVCF mode)**
  Standard annotations; one GVCF per sample.

**Step 8 — GVCF reblocking (GATK ReblockGVCF)**
  GQ bins: 10, 20, 30, 40, 50, 60.

**Step 9 — Joint genotyping (GATK GenomicsDBImport + GenotypeGVCFs)**
  Parallelised across 50 genomic intervals.

**Step 10 — Variant Quality Score Recalibration (GATK VQSR)**
  Applied separately for SNPs and indels at **99.9% truth sensitivity**.

| | SNPs | Indels |
  |---|---|---|
  | Training resources | HapMap 3.3, 1000G Omni 2.5, 1000G Phase 1 high-confidence SNPs | Mills & 1000G gold standard indels, dbSNP |
  | Annotations | QD, MQ, MQRankSum, ReadPosRankSum, FS, SOR | QD, MQRankSum, ReadPosRankSum, FS, SOR, DP |
  
  **Step 11 — Post-VCF filtering (BCFtools + PLINK2)**
  Applied to generate the final analysis-ready dataset:
  - Autosomal SNPs only
- Minor allele frequency ≥ 1%
- Variant missingness ≤ 5%
- Hardy–Weinberg equilibrium p > 1×10⁻⁶
- Individual missingness ≤ 5%

The final output (`indel.SNP.recalibrated_99.9.vcf.gz`) is the cohort-level joint-called VCF used as input for all subsequent steps.

### Pre-processing workflow

Before running any GWAS or association scripts, three preparation steps are required:
  
  **Step 1 — Ancestry assignment**: Study samples were projected onto principal components computed jointly with 1000 Genomes reference populations. PCs were computed from a joint VCF using PLINK, and samples were assigned to ancestry groups (EUR, AFR) based on their position in PC space. This step was performed interactively and is documented in the notebook for reproducibility.

**Step 2 — Phenotype/covariate file generation**: Builds the per-population tab-separated phenotype and covariate file required by all GMMAT R scripts. Merges clinical data, batch-corrected cytokine measurements, genotype-derived PCs, and optionally sex inferred from genotype data and vascular event outcomes.

**Step 3 — GRM computation** (`genesis_kinship.R`): Computes the genomic relatedness matrix using the GENESIS pipeline (KING → PC-AiR → PC-Relate). The output RDS file is used as the `kins` argument in all GMMAT association scripts.

```bash
Rscript genesis_kinship.R --population <pop>
  # e.g.: Rscript genesis_kinship.R --population EUR5
  ```

### GWAS post-processing

After running `gmmat_gwas.R`, results are processed with `process_gmmat_gwas_results.py`, which applies MAF filtering, generates QQ and Manhattan plots annotated with the nearest protein-coding gene, and LD-clumps genome-wide significant variants using PLINK.

```bash
python process_gmmat_gwas_results.py <pop> <pheno> [<suffix>]
# e.g.: python process_gmmat_gwas_results.py EUR5 logIL.1b 6.25.genesisgrm.5pcs.hwecall.snps.auto.noslope.clinicalindiv.
```

### TWAS workflow

TWAS is a three-step process:
  
  **Step 1** — Predict gene expression with `run_grex.sh`:
  ```bash
bash run_grex.sh <tissue> <pop>
  # e.g.: bash run_grex.sh Whole_Blood EUR
  ```
This calls PrediXcan's `Predict.py` and outputs a predicted expression file per tissue/population. See the script header for path configuration.

**Step 2** — Reformat predicted expression for GMMAT input:

The predicted expression matrix from PrediXcan must be transposed and reformatted into a GMMAT-compatible format before running `gmmat_twas.R`. Specifically, the matrix is transposed so that genes are rows and samples are columns, placeholder allele columns are added (`Allele1 = A`, `Allele2 = T`), and expression values are min-max scaled to [0, 2] to approximate a dosage-like scale. Samples are also subset and ordered to match the phenotype file. This preprocessing step was performed using a custom Python script (not included in this repository) and produced the `<pop>_<tissue>__predict_gmmat.txt` files used as input to `gmmat_twas.R`.

**Step 3** — Run TWAS association test with `gmmat_twas.R`:
```bash
Rscript gmmat_twas.R <tissue> <pop> <pheno>
# e.g.: Rscript gmmat_twas.R Whole_Blood EUR IL1B_LEVEL
```

### MR workflow

MR analysis is a two-step process:

**Step 1** — Run `MR_analysis.R`:

This script reads GWAS score test results (`gmmat_gwas.R` output) and Wald test results (`gmmat_wald.R` output), harmonises exposure and outcome data, and runs IVW, MR Egger, Weighted Median, and MR-PRESSO. It also runs heterogeneity and pleiotropy tests and produces forest plots. Run this script first — it populates the `harmonised.data.*` objects needed by `mr_singlesnp.R`.

Update the `prefix`, `suffix`, `prefix.wald`, `suffix.wald`, and `output_dir` path variables at the top of the script before running.
```r
source("MR_analysis.R")
```

---

## Required Input Files

Update the path variables at the top of each script before running.

| Variable | Description |
|---|---|
| `data_dir` | Directory containing phenotype/covariate TSV files and GRM RDS |
| `basedir` | Base directory for GEMMA/sparse GRM files (if applicable) |
| `results_dir` | Directory where GWAS/SMMAT output files will be written |
| `wald_dir` | (`gmmat_wald.R`) Directory containing per-population SNP list files |
| `predixcan_dir` | (`run_grex.sh`, `gmmat_twas.R`) Directory for PrediXcan input/output files |
| `prefix` / `suffix` | (`MR_analysis.R`) Path prefix and suffix for GWAS score test result files |
| `prefix.wald` / `suffix.wald` | (`MR_analysis.R`) Path prefix and suffix for Wald test result files |
| `output_dir` | (`MR_analysis.R`) Directory for SNP list outputs |

### Phenotype / covariate file

Tab-separated file with a header row. Expected columns include:

- `IID` — individual identifier
- `[phenotype]` — the phenotype column (name passed as `<pheno>`)
- `AGE_AT_SAMPLE` — age at sample collection
- `GENDER` / `sex` — biological sex
- `PC1`–`PC10` — genotype principal components

### GRM file

The default GRM format is a GENESIS kinship RDS file (`<pop>_kinship_genesis.rds`). GEMMA dense matrix and sparse Matrix Market (MTX) formats are also supported — set the corresponding flag in the script.

### Genotype file

Variant calls in GDS or PLINK format. The file prefix is constructed automatically from the population label and filter flags.

### SNP list (`gmmat_wald.R` only)

A tab-separated file with a column named `x` containing the variant IDs to test:

```
x
rs1234567
rs7654321
```

### Variant annotation / group file (`smmat.R` only)

A file mapping variants to genes or regions for aggregation testing.

### Clumped instrument files (`MR_analysis.R` only)

LD-pruned instrument files generated by PLINK clumping at p < 1×10⁻⁵, expected at `<prefix><pop>_<cytokine><suffix>.1e-5.clumped`.

---

## Model Parameters

Key model parameters are defined as boolean flags near the top of each GWAS/TWAS/SMMAT script. The defaults reflect the settings used in the published analysis.

| Parameter | Default | Description |
|---|---|---|
| `genesisgrm` | `TRUE` | Use GENESIS kinship matrix |
| `pcs` | `5` | Number of PCs included as fixed-effect covariates |
| `hwecall` | `TRUE` | Restrict to variants passing HWE filter |
| `snpsonly` | `TRUE` | Exclude indels; use SNPs only |
| `auto` | `TRUE` | Restrict to autosomes |
| `noslope` | `TRUE` | Fit intercept-only random effect (no random slope for age) |
| `clinicalindiv` | `TRUE` | Restrict to individuals in the clinical analysis subset |
| `ranknorm` | `FALSE` | Direct rank-based inverse normal transformation of phenotype |
| `indirectinvnorm` | `FALSE` | Regress out covariates, then inverse-normal transform residuals |

Note: `hwecall`, `snpsonly`, and `auto` are set to `FALSE` in `gmmat_twas.R` and `smmat.R` as these filters are not applicable to expression-based or genome-wide burden inputs respectively.

---

## Output

**`gmmat_gwas.R`** — tab-separated GWAS score test results:
```
glmm.score.<suffix><pop>_<pheno>.txt
```

**`gmmat_wald.R`** — CSV with Wald test statistics and effect sizes:
```
glmm.score.<suffix><pop>_<pheno>_wald.csv
```

**`smmat.R`** — CSV with gene-based rare variant test results (O and E tests):
```
smmat/glmm.6.25.<suffix><pop>_<pheno>.txt
```

**`gmmat_twas.R`** — tab-separated TWAS score test results:
```
glmm.score.<suffix><pop>_<tissue>_<pheno>.txt
```

**`MR_analysis.R`** — combined MR results across all methods, populations, cytokines, and outcomes and one annotated scatter plot per cytokine-outcome-population combination::
```
MR_nopriorVE_result.csv
scatter_plot_ssnps_<pop>_<cytokine>_<outcome>.png
```

The `<suffix>` in GWAS/TWAS/SMMAT output filenames encodes the model parameters used (e.g., `genesisgrm.5pcs.hwecall.snps.auto.noslope.clinicalindiv.`).

---

## Citation

If you use these scripts, please cite:

> [Full manuscript citation — update before publishing]

---

### Mendelian Randomization workflow

`MR_analysis.R` is a single script covering the full MR pipeline in four parts:

- **Part 1** — Two-sample MR using GWAS score test results with LD-clumped instruments. Also extracts unique SNP lists per cytokine/outcome/population and saves them for use with `gmmat_wald.R`.
- **Part 2** — MR using Wald test results (direct effect size estimates). Produces IVW and MR Egger forest plots.
- **Part 3** — Single-SNP MR scatter plots with significant instruments highlighted.
- **Part 4** — Sensitivity analyses: MR-PRESSO outlier detection, heterogeneity, and pleiotropy tests.

**Note:** Part 2 requires Wald test results generated by `gmmat_wald.R` using the SNP lists saved in Part 1.

**`mr_analysis.R`** outputs:
```
MR_nopriorVE_result.csv                           : all MR results (IVW, MR Egger, Weighted Median, MR-PRESSO)
significant_ssnp_nopriorve_all.csv                : significant single-SNP MR results
scatter_plot_ssnps_<pop>_<cytokine>_<outcome>.png : one scatter plot per combination
<pop>_<snplist>.txt                               : SNP lists for Wald testing
```
