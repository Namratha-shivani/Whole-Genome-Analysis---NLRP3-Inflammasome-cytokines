#!/usr/bin/env bash
# =============================================================================
# run_grex.sh
#
# Description:
#   Predicts genetically regulated gene expression (GReX) using PrediXcan's
#   Predict.py script and tissue-specific elastic net models. Output files
#   are used as input to gmmat_twas.R for the TWAS analysis.
#
# Usage:
#   bash run_grex.sh <tissue> <pop>
#
#   <tissue> : Tissue name matching the elastic net model filename
#              (e.g., Whole_Blood → en_Whole_Blood.db)
#   <pop>    : Population label used to select the input VCF
#              (e.g., AFR, EUR, AFR4)
#
# Output:
#   - <pop>_<tissue>__predict.txt   : predicted expression values per sample
#   - <pop>_<tissue>__summary.txt   : prediction summary statistics
#
# Dependencies:
#   - Python 3 with PrediXcan (MetaXcan) installed
#   - Conda environment with required Python packages
#   - Tissue-specific elastic net model databases (.db files)
#
# Update the path variables below before running.
# =============================================================================

source ~/.bashrc

# -----------------------------------------------------------------------------
# Path configuration  —  update these to match your directory structure
# -----------------------------------------------------------------------------
METAXCAN="/path/to/MetaXcan/software"
DATA="/path/to/elastic_net_models"
RESULTS="/path/to/predixcan/results"
GENO_DIR="/path/to/genotype/vcf"
CONDA_ENV="/path/to/conda/env"

# -----------------------------------------------------------------------------
# Parse arguments
# -----------------------------------------------------------------------------
tiss=$1
pop=$2

# Activate conda environment
conda activate "$CONDA_ENV"

# -----------------------------------------------------------------------------
# Run PrediXcan expression prediction
#
# --model_db_snp_key varID:              use varID as the SNP key in the model DB
# --on_the_fly_mapping METADATA ..._b38: map VCF variants to model variants on
#                                        the fly using GRCh38 naming convention
# --vcf_mode genotyped:                  input is hard-called genotypes (not dosages)
# --verbosity 9:                         maximum log verbosity
# -----------------------------------------------------------------------------
python3 "$METAXCAN/Predict.py" \
--model_db_path "$DATA/en_${tiss}.db" \
--model_db_snp_key varID \
--on_the_fly_mapping METADATA "chr{}_{}_{}_{}_b38" \
--vcf_genotypes "$GENO_DIR/indel.SNP.trim.dp.recalibrated_99.9.vep.pass.reheader.${pop}.vcf" \
--vcf_mode genotyped \
--prediction_output "$RESULTS/${pop}_${tiss}__predict.txt" \
--prediction_summary_output "$RESULTS/${pop}_${tiss}__summary.txt" \
--verbosity 9