# =============================================================================
# smmat_gwas.R
#
# Description:
#   Sequence kernel association test using the SMMAT (Score-based Mixed Model
#   Association Test) framework from the GMMAT package. Fits a null GLMM with
#   a genomic relatedness matrix (GRM) to account for population structure and
#   relatedness, then performs gene- or region-based aggregation tests across
#   rare variants.
#
# Usage:
#   Rscript smmat.R <pop> <pheno>
#
#   <pop>   : Population label (e.g., AFR, EUR, AFR4, EUR4, AFR5, EUR5)
#   <pheno> : Phenotype column name in the phenotype file.
#             All phenotypes are treated as continuous (Gaussian model).
#
# Input files (update paths in the "File paths" section below):
#   - Phenotype/covariate file: tab-separated with header
#   - GRM: GENESIS kinship RDS, GEMMA dense matrix, or sparse GRM MTX
#   - Genotype file: GDS format (converted from PLINK)
#   - Group/annotation file: variant-to-gene mapping for aggregation tests
#
# Output:
#   - CSV file with SMMAT gene-based test results (O and E tests)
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

# -----------------------------------------------------------------------------
# File paths  —  update these to match your directory structure
# -----------------------------------------------------------------------------
basedir     <- "/path/to/base/"
data_dir    <- "/path/to/data/"
results_dir <- "/path/to/results/"

# -----------------------------------------------------------------------------
# Model parameters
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
snpsonly        <- FALSE  # Restrict to SNPs only (FALSE = include indels for burden)
auto            <- FALSE  # Restrict to autosomes (FALSE = include all chromosomes)
noslope         <- TRUE   # Fit intercept-only random effect (no random slope for age)
allvariants     <- TRUE   # Include all variants (not just a filtered subset)

message("Indirect inverse-normal transform: ", indirectinvnorm)

# -----------------------------------------------------------------------------
# Build output file suffix from model parameters
# -----------------------------------------------------------------------------
suffix <- ""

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
hwe    <- if (hwecall)  ".hwecall" else ""
snps   <- if (snpsonly) ".snps"    else ""
autos  <- if (auto)     ".auto"    else ""
autos01 <- if (auto)    ".auto.01" else ""

if (hwecall)     suffix <- paste0(suffix, "hwecall.")
if (snpsonly)    suffix <- paste0(suffix, "snps.")
if (auto)        suffix <- paste0(suffix, "auto.")
if (noslope)     suffix <- paste0(suffix, "noslope.")
if (allvariants) suffix <- paste0(suffix, "allvariants.")

output_file <- paste0(results_dir, "smmat/glmm.6.25.", suffix, pop, "_", phenotype, ".txt")
message("Output file: ", output_file)

# -----------------------------------------------------------------------------
# Load phenotype / covariate data
# -----------------------------------------------------------------------------
pheno.file <- paste0(data_dir, "merged_pheno_covars.ve.sex.batchcorr.multimeasure.6_25.", pop, ".tsv")
pheno      <- read.table(pheno.file, header = TRUE, sep = "\t", comment.char = "!")

# Rename the target phenotype column to a generic name for downstream use
names(pheno)[names(pheno) == phenotype] <- "phenotype"

# Standardize principal components (mean = 0, sd = 1)
pc_cols <- paste0("PC", 1:10)
pheno[pc_cols] <- lapply(pheno[pc_cols], scale)

# Rank-normalize phenotype if requested
if (ranknorm) {
  pheno["phenotype"] <- qnorm(
    (rank(pheno["phenotype"], na.last = "keep") - 0.5) / sum(!is.na(pheno["phenotype"]))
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

# Genotype file prefix (GDS format required for SMMAT)
geno.file <- paste0(data_dir, "indel.SNP.trim.dp.recalibrated_99.9.vep.pass.reheader.",
                    pop, snps, hwe, autos)

# -----------------------------------------------------------------------------
# Build model formula
# -----------------------------------------------------------------------------

# PC terms
pc_formula <- if (pcs > 0) paste0(" + ", paste(paste0("PC", 1:pcs), collapse = " + ")) else ""

# Optional additional clinical covariates
add_covars <- if (alton_covars) " + DIABETES + VE_BEFORE_SAMPLE + HYPERLIPIDEMIA" else ""

# Select sex variable: cohort versions 4 and 5 use 'sex'; older use 'GENDER'
sexgender <- if (pop %in% c("AFR4", "EUR4", "EUR5", "AFR5")) "sex" else "GENDER"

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
message("SMMAT model formula: ", formula_str)

# -----------------------------------------------------------------------------
# Fit null GLMM with glmmkin
# -----------------------------------------------------------------------------
if (noslope) {
  # Intercept-only random effect (recommended for large samples)
  model1 <- glmmkin(
    fixed   = model_formula,
    data    = pheno,
    kins    = GRM,
    id      = "IID",
    family  = gaussian(link = "identity"),
    verbose = TRUE
  )
} else {
  # Random slope for age
  model1 <- glmmkin(
    fixed        = model_formula,
    data         = pheno,
    kins         = GRM,
    id           = "IID",
    family       = gaussian(link = "identity"),
    verbose      = TRUE,
    random.slope = "AGE_AT_SAMPLE"
  )
}

# -----------------------------------------------------------------------------
# Load variant group / annotation file for aggregation tests
# -----------------------------------------------------------------------------
if (allvariants) {
  group.file <- paste0(basedir, "results/burden/indel.SNP.trim.dp.recalibrated_99.9.vep.pass.reheader.hwecall.",
                       pop, ".variantanno.smmat.txt")
} else {
  group.file <- paste0(basedir, "results/burden/indel.SNP.trim.dp.recalibrated_99.9.vep.pass.reheader.variantanno.smmat.txt")
}

# -----------------------------------------------------------------------------
# Run SMMAT gene-based rare variant association tests and write results
#
# MAF.range:        restrict to rare variants (MAF < 5%)
# tests = c("O","E"): run both the omnibus (O) and efficient (E) tests
# MAF.weights.beta: Beta(1, 25) weights upweight rarer variants
# -----------------------------------------------------------------------------
result <- SMMAT(
  model1,
  group.file      = group.file,
  geno.file       = paste0(geno.file, ".gds"),
  MAF.range       = c(1e-7, 0.05),
  miss.cutoff     = 1,
  method          = "davies",
  tests           = c("O", "E"),
  use.minor.allele = TRUE,
  MAF.weights.beta = c(1, 25),
  ncores          = 8,
  verbose         = TRUE
)

write.csv(result, file = output_file, row.names = FALSE)