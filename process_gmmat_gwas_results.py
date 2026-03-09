"""
process_gmmat_gwas_results.py

Description:
    Post-processing and visualization of GMMAT GWAS score test results.
    For a given population and phenotype, this script:
      1. Loads and filters results by minor allele frequency (MAF)
      2. Generates a QQ plot to assess genomic inflation
      3. Annotates variants with their nearest protein-coding gene
      4. Generates a Manhattan plot
      5. LD-clumps genome-wide significant variants using PLINK
      6. Appends a summary row (genomic inflation, signal stats) to a results file

Usage:
    python process_gmmat_gwas_results.py <pop> <pheno> [<suffix>]

    <pop>    : Population label (e.g., AFR, EUR, AFR5)
    <pheno>  : Phenotype name matching the GWAS results filename
    <suffix> : Optional filename suffix (default: empty string)

Input files (update paths in the "Configuration" section below):
    - GMMAT score test results: <results_dir>/glmm.score.<suffix><pop>_<pheno>.txt
    - Gene annotation file: tab-separated BED-like file with columns
      Chromosome, start, end, Gene (protein-coding genes, GRCh38)
    - PLINK binary files for LD clumping: <plink_dir>/<pop>.snps[.hwecall]

Output:
    - <file>.maf<min_af>              : MAF-filtered results
    - <file>.maf<min_af>.001          : variants with p < 1e-3
    - <file>.maf<min_af>.1e-5.*       : variants and PLINK input for clumping
    - <file>.maf<min_af>.1e-6.clumped : LD-clumped lead variants
    - QQ plot and Manhattan plot saved to <plots_dir>
    - Summary row appended to <results_dir>/glmm.results.<pop>.<suffix>txt

Dependencies:
    pandas, numpy, scipy, matplotlib, seaborn, pyranges, qmplot
    Install qmplot: pip install qmplot
"""

import sys
import subprocess
from os.path import exists

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import pyranges
from scipy import stats
from qmplot import manhattanplot, qqplot

# =============================================================================
# Configuration  —  update these paths to match your directory structure
# =============================================================================
working_dir  = "/path/to/working/directory/"
results_dir  = working_dir + "results/gmmat/"
plots_dir    = working_dir + "plots/gmmat/"
plink_dir    = working_dir + "results/plink/"
gene_annot   = working_dir + "reference_data/gene.startend.biomart.hg38.release111.proteincoding.txt"

# =============================================================================
# Load and clean gene annotation
# =============================================================================
gene_df = pd.read_csv(gene_annot, sep="\t")
gene_df = gene_df.dropna()

# Keep only the first gene name if multiple are listed (semicolon-separated)
gene_df["Gene"] = gene_df["Gene"].apply(lambda g: g.split(";")[0])

# Strip "chr" prefix if present for consistent chromosome matching
gene_df["Chromosome"] = gene_df["Chromosome"].apply(lambda c: c.split("chr")[-1])
gene_df["Chromosome"] = gene_df["Chromosome"].astype(str)
gene_df["start"]      = gene_df["start"].astype(int)
gene_df["end"]        = gene_df["end"].astype(int)

# Exclude non-coding and repetitive gene classes unlikely to be informative
excluded_prefixes = ("MIR", "LINC", "U3", "Y_RNA", "HNRNPKP2")
for prefix in excluded_prefixes:
  gene_df = gene_df[~gene_df["Gene"].str.startswith(prefix)]

gene_range = pyranges.PyRanges(gene_df.rename({"start": "Start", "end": "End"}, axis=1))


def get_nearest_gene(df, chr_col="#CHROM", pos_col="POS"):
  """
    Annotate each variant with its nearest protein-coding gene.

    Parameters
    ----------
    df      : DataFrame containing chromosome and position columns
    chr_col : column name for chromosome
    pos_col : column name for position

    Returns
    -------
    DataFrame with nearest gene appended (via pyranges nearest join)
    """
df = df[[chr_col, pos_col]].dropna().copy()
df["Start"]      = df[pos_col].astype(int)
df["End"]        = df[pos_col].astype(int) + 1
df["Chromosome"] = df[chr_col].astype(str)
test_range = pyranges.PyRanges(df)
return test_range.nearest(gene_range, how=None).df


def plot_qq_manhattan_gmmat(file, pop, min_af=0.01, descriptor=None,
                            top_n=None, plotqq=True,
                            clump_prune_stats=True, save_maffilt=True,
                            fullmanhattan=False):
  """
    Load GMMAT score test results, apply MAF filtering, generate QQ and
    Manhattan plots, LD-clump significant hits with PLINK, and return
    summary statistics.

    Parameters
    ----------
    file              : Path to the GMMAT results file
    pop               : Population label (used to select the PLINK bfile)
    min_af            : Minor allele frequency threshold (default 0.01)
    descriptor        : String prefix for output plot filenames
    top_n             : If set, annotate only the top N genes on the Manhattan plot
    plotqq            : Whether to generate a QQ plot
    clump_prune_stats : Whether to run PLINK LD clumping on p < 1e-5 variants
    save_maffilt      : Whether to save the MAF-filtered results to disk
    fullmanhattan     : If True, plot all variants; otherwise only p < 1e-5

    Returns
    -------
    List: [ks_stat, genomic_lambda, tgfb2_pval, cxcr4_pval, num_clumped_hits, hit_genes]
    """
gwas_df = pd.read_csv(file, sep="\t")
print(f"Total variants loaded: {len(gwas_df)}")

# Rename columns and drop rows with missing values
sub_df = (gwas_df
          .dropna(how="any", axis=0)
          .rename({"CHR": "#CHROM", "PVAL": "P"}, axis=1)
          .sort_values(by=["#CHROM", "POS"]))

# Apply MAF filter (both sides: remove very rare and near-fixed variants)
sub_df = sub_df[(sub_df["AF"] > min_af) & (sub_df["AF"] < (1 - min_af))]
print(f"Variants after MAF > {min_af} filter: {len(sub_df)}")

# KS test against uniform distribution (expected under null)
s, _ = stats.kstest(sub_df["P"], stats.uniform.cdf)

# ---- QQ plot ----
lamb = None
if plotqq:
  _, lamb = qqplot(data=sub_df["P"])
if descriptor is not None:
  plt.savefig(f"{plots_dir}{descriptor}.qq.png")
plt.show()
plt.clf()

# Save MAF-filtered results
if save_maffilt:
  sub_df.to_csv(f"{file}.maf{min_af}", sep="\t", index=False)

# Save p < 1e-3 and p < 1e-5 subsets
sub_dfe3 = sub_df[sub_df["P"] < 1e-3]
sub_dfe3.to_csv(f"{file}.maf{min_af}.001", sep="\t", index=False)
sub_dfe5 = sub_dfe3[sub_dfe3["P"] < 1e-5]

# ---- LD clumping with PLINK ----
num_hits = None
if clump_prune_stats and (len(sub_dfe5) > 0):
  print("Running LD clumping...")
df2             = sub_dfe5.copy()
df2["MarkerID"] = df2["SNP"]
df2.to_csv(f"{file}.maf{min_af}.1e-5.varrename", sep="\t", index=False)

# Select the appropriate PLINK bfile based on cohort version
if "5" in pop:
  bfile = f"{plink_dir}indel.SNP.trim.dp.recalibrated_99.9.vep.pass.reheader.{pop}.snps.hwecall"
elif "4" in pop:
  bfile = f"{plink_dir}indel.SNP.trim.dp.recalibrated_99.9.vep.pass.reheader.{pop}.snps"
else:
  bfile = f"{plink_dir}indel.SNP.trim.dp.recalibrated_99.9.vep.pass.reheader.{pop}"

command = [
  "plink",
  "--bfile",          bfile,
  "--clump",          f"{file}.maf{min_af}.1e-5.varrename",
  "--clump-snp-field", "MarkerID",
  "--clump-field",    "P",
  "--clump-p1",       "1e-6",
  "--out",            f"{file}.maf{min_af}.1e-6"
]
result = subprocess.run(command, capture_output=True, text=True)
print("PLINK stdout:", result.stdout)
print("PLINK stderr:", result.stderr)
print("Return code:", result.returncode)

clumped_file = f"{file}.maf{min_af}.1e-6.clumped"
if exists(clumped_file):
  num_hits = len(pd.read_csv(clumped_file, delim_whitespace=True))

# ---- Manhattan plot ----
tgfb2signal = None
cxcr4signal = None
hits        = []

if (len(sub_dfe5) > 0) or fullmanhattan:
  subsub = sub_df if fullmanhattan else sub_dfe5

# Restrict to autosomes for Manhattan plot
subsub = subsub[~subsub["#CHROM"].isin(["X", "Y"])].copy()
subsub["#CHROM"] = subsub["#CHROM"].astype(int)
subsub = subsub.sort_values("#CHROM")

# Annotate with nearest gene
nearest = get_nearest_gene(subsub)
subsub  = subsub.merge(nearest, on=["#CHROM", "POS"])

# Determine significance threshold
min_p = 5e-8
if top_n is not None:
  min_p = float(
    subsub.groupby("Gene").min()
    .sort_values("P")
    .head(top_n)
    .max()["P"]
  )

f, ax = plt.subplots(figsize=(18, 4), facecolor="w", edgecolor="k")
manhattanplot(data=subsub, is_annotate_topsnp=True,
              snp="Gene", sign_marker_p=min_p, ax=ax)
if descriptor is not None:
  plt.savefig(f"{plots_dir}{descriptor}.manhattan.png")
plt.show()
plt.clf()

# Extract most significant p-values at loci of interest
if descriptor and "TGF.b2" in descriptor:
  tgfb2_hits = subsub[subsub["Gene"] == "TGFB2"]["P"]
if len(tgfb2_hits) > 0:
  tgfb2signal = np.min(tgfb2_hits)
print(f"Most significant TGFB2 signal: {tgfb2signal}")

if descriptor and "IL.18" in descriptor:
  cxcr4_hits = subsub[subsub["Gene"] == "CXCR4"]["P"]
if len(cxcr4_hits) > 0:
  cxcr4signal = np.min(cxcr4_hits)
print(f"Most significant CXCR4 (IL-18 phenotype) signal: {cxcr4signal}")

# Collect genome-wide significant gene hits (p < 5e-8)
hits = list(subsub[subsub["P"] < 5e-8].sort_values("P")["Gene"])

return [s, lamb, tgfb2signal, cxcr4signal, num_hits, hits]


# =============================================================================
# Main
# =============================================================================
if __name__ == "__main__":
  if len(sys.argv) == 4:
  pop   = sys.argv[1]
pheno = sys.argv[2]
suff  = sys.argv[3]
elif len(sys.argv) == 3:
  pop   = sys.argv[1]
pheno = sys.argv[2]
suff  = ""
else:
  # Defaults for interactive testing
  pop   = "AFR2"
pheno = "logIL.1b"
suff  = ""

min_af = 0.01
print(f"Population: {pop} | Phenotype: {pheno} | Suffix: {suff}")

file = f"{results_dir}glmm.score.{suff}{pop}_{pheno}.txt"

if exists(file):
  results = plot_qq_manhattan_gmmat(
    file,
    pop,
    min_af      = min_af,
    descriptor  = f"gmmat.{pheno}.{pop}.{suff}maf01",
    top_n       = None,
    fullmanhattan = True
  )
results      = [pop, pheno] + results
results_path = f"{results_dir}glmm.results.{pop}.{suff}txt"

with open(results_path, "a") as out:
  out.write("\t".join(map(str, results)) + "\n")
else:
  print(f"Results file not found: {file}")