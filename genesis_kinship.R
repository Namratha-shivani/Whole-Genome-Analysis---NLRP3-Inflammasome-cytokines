#!/usr/bin/env Rscript
# =============================================================================
# genesis_kinship.R
#
# Description:
#   Computes a genomic relatedness matrix (GRM) for a given population using
#   the GENESIS pipeline. The workflow:
#     1. Converts a filtered VCF to GDS format
#     2. Estimates initial kinship using KING-robust
#     3. Runs PC-AiR to compute ancestry-representative PCs
#     4. Runs PC-Relate to estimate kinship accounting for population structure
#     5. Saves a kinship diagnostic plot and the final GRM as an RDS file
#
#   The output RDS file is used as the GRM input for all GMMAT association
#   scripts (gmmat_gwas.R, gmmat_wald.R, smmat.R, gmmat_twas.R).
#
# Usage:
#   Rscript genesis_kinship.R --population <pop>
#
#   <pop> : Population label (e.g., AFR, EUR, AFR4)
#           Default: AFR6
#
# Input:
#   - HWE-filtered, SNP-only, autosomal VCF for the specified population
#     (update vcf_dir below)
#
# Output:
#   - <pop>_kinship.pdf          : kinship diagnostic scatter plot
#   - <pop>_kinship_genesis.rds  : GRM saved to output_dir
#
# Dependencies:
#   SeqArray, GENESIS, SNPRelate, SeqVarTools, ggplot2, optparse
#   Install: BiocManager::install(c("SeqArray","GENESIS","SNPRelate","SeqVarTools"))
# =============================================================================

library(SeqArray)
library(GENESIS)
library(SNPRelate)
library(SeqVarTools)
library(ggplot2)
library(optparse)

# -----------------------------------------------------------------------------
# Command-line arguments
# -----------------------------------------------------------------------------
option_list <- list(
  make_option(c("-p", "--population"), type = "character", default = "AFR6",
              help = "Population identifier [default: AFR6]", metavar = "character")
)

opt_parser <- OptionParser(option_list = option_list)
opt        <- parse_args(opt_parser)
population <- opt$population

# -----------------------------------------------------------------------------
# File paths  —  update these to match your directory structure
# -----------------------------------------------------------------------------
vcf_dir    <- "/path/to/vcf/"
output_dir <- "/path/to/output/"

vcffile <- file.path(vcf_dir,
                     sprintf("indel.SNP.trim.dp.recalibrated_99.9.vep.pass.reheader.%s.hwecall.snps.auto.01.vcf",
                             population))

# Use a temporary file for the intermediate GDS (not needed after this session)
gdsfile <- tempfile(fileext = ".gds")

# -----------------------------------------------------------------------------
# Step 1: Convert VCF to GDS format
# -----------------------------------------------------------------------------
seqVCF2GDS(vcffile, gdsfile, verbose = FALSE)
gds     <- seqOpen(gdsfile)
seqData <- SeqVarData(gds)

# -----------------------------------------------------------------------------
# Step 2: Estimate initial kinship with KING-robust
# KING is used here only to identify unrelated individuals for PC-AiR;
# the final GRM is estimated by PC-Relate in Step 4.
# -----------------------------------------------------------------------------
king    <- snpgdsIBDKING(gds)
kingMat <- king$kinship
dimnames(kingMat) <- list(king$sample.id, king$sample.id)

# -----------------------------------------------------------------------------
# Step 3: PC-AiR — PCA robust to related individuals
# kin.thresh  = 2^(-9/2): kinship threshold for related pairs
# div.thresh  = -2^(-9/2): divergence threshold for ancestry-divergent pairs
# -----------------------------------------------------------------------------
pcs <- pcair(seqData,
             kinobj    = kingMat, kin.thresh =  2^(-9/2),
             divobj    = kingMat, div.thresh = -2^(-9/2))

# -----------------------------------------------------------------------------
# Step 4: PC-Relate — kinship estimation adjusting for population structure
# Uses the first 2 PCs from PC-AiR; training set restricted to unrelated samples
# -----------------------------------------------------------------------------
iterator <- SeqVarBlockIterator(seqData, variantBlock = 20000, verbose = FALSE)
pcrel    <- pcrelate(iterator,
                     pcs          = pcs$vectors[, 1:2],
                     training.set = pcs$unrels,
                     BPPARAM      = BiocParallel::SerialParam())

# -----------------------------------------------------------------------------
# Step 5: Save kinship diagnostic plot
# Horizontal dashed lines mark expected kinship levels for
# 1st (0.25), 2nd (0.125), and 3rd (0.0625) degree relatives
# -----------------------------------------------------------------------------
kinship   <- pcrel$kinBtwn
plot_file <- file.path(output_dir, sprintf("%s_kinship.pdf", population))

ggplot(kinship, aes(k0, kin)) +
  geom_hline(yintercept = 2^(-seq(3, 9, 2) / 2),
             linetype = "dashed", color = "grey") +
  geom_point(alpha = 0.5) +
  ylab("Kinship Estimate") +
  theme_bw()
ggsave(plot_file)
cat(sprintf("Kinship plot saved: %s\n", plot_file))

# -----------------------------------------------------------------------------
# Step 6: Convert PC-Relate output to a dense GRM and save
# scaleKin=2 scales the matrix to resemble a standard GRM (diagonal ~ 1)
# -----------------------------------------------------------------------------
grm        <- pcrelateToMatrix(pcrel, scaleKin = 2)
output_rds <- file.path(output_dir, sprintf("%s_kinship_genesis.rds", population))
saveRDS(grm, file = output_rds)
cat(sprintf("Kinship matrix saved: %s\n", output_rds))