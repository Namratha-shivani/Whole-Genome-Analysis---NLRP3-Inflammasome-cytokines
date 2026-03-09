# =============================================================================
# gmmat_wald.R
#
# Description:
#   Wald test for a pre-specified list of variants using the GMMAT package
#   (glmmkin + glmm.wald). Fits the same null GLMM as gmmat_gwas.R but runs
#   a Wald test only on a targeted SNP list, allowing effect size estimates
#   and standard errors for follow-up variants of interest.
#
# Usage:
#   Rscript gmmat_wald.R <pop> <pheno>
#
#   <pop>   : Population label (e.g., AFR, EUR)
#   <pheno> : Phenotype column name in the phenotype file.
#             Names containing "VE" or "HYPERLIPIDEMIA" trigger a binary
#             (case/control) model; all others are treated as continuous.
#
# Input files (update paths in the "File paths" section below):
#   - SNP list file: single-column text file of variant IDs to test
#     (expected at <wald_dir>/<pop>_<pheno>.txt)
#   - Phenotype/covariate file: tab-separated with header
#   - GRM: GENESIS kinship RDS, GEMMA dense matrix, or sparse GRM MTX
#   - Genotype file: GDS or PLINK-format prefix
#
# Output:
#   - CSV file with Wald test statistics, effect sizes, and p-values
#
# Dependencies:
#   Matrix, GMMAT
#   Install GMMAT: devtools::install_github('hanchenphd/GMMAT')
#   Optional:      BiocManager::install(c('SeqArray', 'SeqVarTools'))
# =============================================================================

library(Matrix)
library(GMMAT)

# -----------------------------------------------------------------------------
# Command-line arguments
# -----------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Two arguments must be supplied: <pop> <pheno>", call. = FALSE)
}

pop       <- args[1]
phenotype <- args[2]

# Map versioned population labels to their predecessor (used for legacy files)
if (pop == "AFR3") {
  oldpop <- "AFR2"
} else if (pop == "EUR3") {
  oldpop <- "EUR2"
} else {
  oldpop <- pop
}

# -----------------------------------------------------------------------------
# File paths  —  update these to match your directory structure
# -----------------------------------------------------------------------------
basedir     <- "/path/to/base/"
data_dir    <- "/path/to/data/"
results_dir <- "/path/to/results/"
wald_dir    <- "/path/to/wald/"

# -----------------------------------------------------------------------------
# Load targeted SNP list
# -----------------------------------------------------------------------------
records <- read.delim(paste0(wald_dir, pop, "_", phenotype, ".txt"))
snp     <- records$x   # vector of variant IDs to test

# -----------------------------------------------------------------------------
# Model parameters  (must match gmmat_gwas.R for consistency)
# -----------------------------------------------------------------------------
ranknorm        <- FALSE  # Apply rank-based inverse normal transformation directly
regout_covars   <- FALSE  # Regress out covariates before GLMM (residual approach)
indirectinvnorm <- FALSE  # Regress out covariates then inverse-normal transform residuals
gemmagrm        <- FALSE  # Use GEMMA-derived kinship matrix
genesisgrm      <- TRUE   # Use GENESIS-derived kinship matrix (default)
pcs             <- 5      # Number of principal components to include as covariates
alton_covars    <- FALSE  # Include additional clinical covariates
nosex           <- FALSE  # Exclude sex from the model
hwecall         <- TRUE   # Use HWE-filtered variant set
snpsonly        <- TRUE   # Restrict to SNPs only (exclude indels)
auto            <- TRUE   # Restrict to autosomes
noslope         <- TRUE   # Fit intercept-only random effect (no random slope for age)
clinicalindiv   <- TRUE   # Restrict to individuals included in the clinical analysis

# Determine whether to use a binary (case/control) or continuous model
casecontrol <- grepl("VE", phenotype) | grepl("HYPERLIPIDEMIA", phenotype)
message("Case/control phenotype: ", casecontrol)
message("Indirect inverse-normal transform: ", indirectinvnorm)

# -----------------------------------------------------------------------------
# Build output file suffix from model parameters
# -----------------------------------------------------------------------------
clinicalsuff <- if (clinicalindiv) "clinicalindiv." else ""
suffix       <- ""

if (gemmagrm) {
  suffix <- paste0(suffix, "gemmagrm.")
} else if (genesisgrm) {
  suffix <- paste0(suffix, "genesisgrm.")
}
if (regout_covars && !indirectinvnorm) {
  suffix <- paste0(suffix, "regcovars2.")
}
if (ranknorm) {
  suffix <- paste0(suffix, "ranknorm.")
} else if (indirectinvnorm) {
  suffix <- paste0(suffix, "indirectranknorm.")
}
if (pcs == 0) {
  suffix <- paste0(suffix, "nopcs.")
} else {
  suffix <- paste0(suffix, pcs, "pcs.")
}
if (nosex)        suffix <- paste0(suffix, "nosex.")
if (alton_covars) suffix <- paste0(suffix, "altoncovars.")

# File tag fragments derived from filter flags
hwe    <- if (hwecall)  ".hwecall"  else ""
snps   <- if (snpsonly) ".snps"     else ""
autos  <- if (auto)     ".auto"     else ""
autos01 <- if (auto)    ".auto.01"  else ""

if (hwecall)  suffix <- paste0(suffix, "hwecall.")
if (snpsonly) suffix <- paste0(suffix, "snps.")
if (auto)     suffix <- paste0(suffix, "auto.")
if (noslope)  suffix <- paste0(suffix, "noslope.")
suffix <- paste0(suffix, clinicalsuff)

outfile <- paste0(results_dir, "glmm.score.", suffix, pop, "_", phenotype, "_wald.csv")
message("Output file: ", outfile)

# -----------------------------------------------------------------------------
# Load phenotype / covariate data
# -----------------------------------------------------------------------------
if (casecontrol) {
  pheno.file <- paste0(data_dir, "merged_pheno_covars.ve.sex.batchcorr.multimeasure.VE.",
                       clinicalsuff, pop, ".tsv")
} else {
  pheno.file <- paste0(data_dir, "merged_pheno_covars.ve.sex.batchcorr.multimeasure.",
                       clinicalsuff, pop, ".tsv")
}

pheno <- read.table(pheno.file, header = TRUE, sep = "\t", comment.char = "!")

# Rename the target phenotype column to a generic name for downstream use
names(pheno)[names(pheno) == phenotype] <- "phenotype"

# Convert string TRUE/FALSE to 1/0 for binary VE traits
if (grepl("VE", phenotype)) {
  pheno$phenotype <- as.numeric(pheno$phenotype == "True")
}

# Standardize principal components (mean = 0, sd = 1)
pc_cols <- paste0("PC", 1:10)
pheno[pc_cols] <- lapply(pheno[pc_cols], scale)

# Rank-normalize phenotype if requested
if (ranknorm) {
  pheno$phenotype <- qnorm(
    (rank(pheno$phenotype, na.last = "keep") - 0.5) / sum(!is.na(pheno$phenotype))
  )
}

# Min-max normalize age covariate to [0, 1]
normalize_column <- function(x) (x - min(x)) / (max(x) - min(x))
pheno["AGE_AT_SAMPLE"] <- lapply(pheno["AGE_AT_SAMPLE"], normalize_column)

pheno$GENDER <- as.factor(pheno$GENDER)
pheno$sex    <- as.factor(pheno$sex)

# Remove individuals with missing phenotype
pheno <- pheno[!is.na(pheno[["phenotype"]]), ]
message("Phenotype data dimensions: ", paste(dim(pheno), collapse = " x "))

# -----------------------------------------------------------------------------
# Load Genomic Relatedness Matrix (GRM)
# -----------------------------------------------------------------------------
if (gemmagrm) {
  # GEMMA-format dense kinship matrix
  GRM.file <- paste0(basedir, "output/indel.SNP.trim.dp.recalibrated_99.9.vep.pass.reheader.",
                     pop, snps, hwe, autos01, ".gemma.kinship.cXX.txt")
  GRM      <- as.matrix(read.table(GRM.file, check.names = FALSE))
  ids.file <- paste0(basedir, "results/saige/sparseGRM.", pop, snps, hwe, autos,
                     "_relatednessCutoff_0_2000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt")
  ids      <- readLines(ids.file)
  rownames(GRM) <- colnames(GRM) <- ids
  
} else if (genesisgrm) {
  # GENESIS-format kinship RDS (default)
  GRM <- readRDS(paste0(data_dir, pop, "_kinship_genesis.rds"))
  
} else {
  # Sparse GRM in Matrix Market format
  GRM.file <- paste0(basedir, "results/saige/sparseGRM.", pop, snps, hwe, autos,
                     "_relatednessCutoff_0_2000_randomMarkersUsed.sparseGRM.mtx")
  GRM  <- Matrix::readMM(GRM.file)
  ids  <- readLines(paste0(GRM.file, ".sampleIDs.txt"))
  rownames(GRM) <- colnames(GRM) <- ids
}

# Genotype file prefix (GDS or PLINK)
geno.file <- paste0(data_dir, "indel.SNP.trim.dp.recalibrated_99.9.vep.pass.reheader.",
                    pop, snps, hwe, autos)

# -----------------------------------------------------------------------------
# Build model formula
# -----------------------------------------------------------------------------

# PC terms
pc_formula <- if (pcs > 0) paste0(" + ", paste(paste0("PC", 1:pcs), collapse = " + ")) else ""

# Optional additional clinical covariates
add_covars <- if (alton_covars) " + DIABETES + VE_BEFORE_SAMPLE + HYPERLIPIDEMIA" else ""

# Select sex variable: newer cohort versions (>3) use 'sex'; older use 'GENDER'
sexgender <- if ((grepl("^AFR", pop) || grepl("^EUR", pop)) &&
                 as.numeric(sub(".*?(\\d+)$", "\\1", pop)) > 3) "sex" else "GENDER"

if (nosex) {
  sex_formula <- ""
} else {
  sex_formula <- if (regout_covars || indirectinvnorm) sexgender else paste0("+ ", sexgender)
}

formula_str <- paste("phenotype ~ AGE_AT_SAMPLE", sex_formula, pc_formula, add_covars)

# Covariate regression-out approach: fit OLS, extract residuals, then run GLMM
if (regout_covars || indirectinvnorm) {
  covariate_formula <- as.formula(
    paste("phenotype ~ AGE_AT_SAMPLE +", sex_formula, pc_formula, add_covars)
  )
  covariate_model    <- lm(covariate_formula, data = pheno)
  pheno["phenotype"] <- resid(covariate_model)
  formula_str        <- "phenotype ~ 1"
}

# Inverse-normal transform residuals if requested
if (indirectinvnorm) {
  pheno["phenotype"] <- qnorm(
    (rank(pheno["phenotype"], na.last = "keep") - 0.5) / sum(!is.na(pheno["phenotype"]))
  )
}

model_formula <- as.formula(formula_str)
message("GWAS model formula: ", formula_str)

# -----------------------------------------------------------------------------
# Fit null GLMM with glmmkin
# -----------------------------------------------------------------------------
family <- if (casecontrol) binomial(link = "logit") else gaussian(link = "identity")

if (noslope) {
  # Intercept-only random effect (recommended for large samples)
  res <- glmm.wald(
    fixed   = model_formula,
    data    = pheno,
    kins    = GRM,
    id      = "IID",
    family  = family,
    verbose = TRUE,
    tol     = 1e-2,
    snps    = snp,
    infile  = geno.file
  )
} else {
  # Random slope for age
  res <- glmm.wald(
    fixed        = model_formula,
    data         = pheno,
    kins         = GRM,
    id           = "IID",
    family       = family,
    verbose      = TRUE,
    random.slope = "AGE_AT_SAMPLE",
    snps         = snp,
    infile       = geno.file
  )
}

# -----------------------------------------------------------------------------
# Write Wald test results
# -----------------------------------------------------------------------------
write.csv(res, outfile)
