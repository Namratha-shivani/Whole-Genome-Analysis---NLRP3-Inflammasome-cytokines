# =============================================================================
# mr_analysis.R
#
# Description:
#   Two-sample Mendelian Randomization (MR) analysis testing whether circulating
#   cytokine levels (IL-1β, IL-18, IL-6) causally affect vascular event outcomes.
#   The script is organized into four parts:
#     Part 1 - MR using GWAS score test results with LD-clumped instruments
#     Part 2 - MR using Wald test results (direct effect size estimates)
#     Part 3 - Single-SNP MR with scatter plots
#     Part 4 - Sensitivity analyses (MR-PRESSO, heterogeneity, pleiotropy)
#
# Usage:
#   Run interactively in R or RStudio. Update file paths in the "File paths"
#   section before running.
#
# Exposures:   logIL.1b, logIL.18, logIL.6 (log-transformed cytokine levels)
# Outcomes:    VE_ANALYSIS_ANY (any vascular event), VE_ANALYSIS_ATHRO (ASCVD)
# Populations: EUR5, AFR5
#
# Input files (update paths below):
#   - GWAS score test results: <prefix><pop>_<pheno><suffix>
#   - LD-clumped SNP lists:    <prefix><pop>_<cytokine><suffix>.1e-5.clumped
#   - Wald test results:       <prefix.wald><pop>_<pheno><suffix.wald>
#
# Output:
#   - MR_nopriorVE_result.csv                          : all MR results
#   - significant_ssnp_nopriorve_all.csv               : significant single-SNP results
#   - scatter_plot_ssnps_<pop>_<cytokine>_<outcome>.png: scatter plots per combination
#   - heterogeneity and pleiotropy data frames (in environment)
#
# Dependencies:
#   TwoSampleMR, dplyr, tidyverse, forcats, ggrepel
#   Install: remotes::install_github("MRCIEU/TwoSampleMR")
# =============================================================================

library(TwoSampleMR)
library(dplyr)
library(tidyverse)
library(forcats)
library(ggrepel)

# -----------------------------------------------------------------------------
# Analysis parameters
# -----------------------------------------------------------------------------
cytokines   <- c('logIL.1b', 'logIL.18', 'logIL.6')
outcomes    <- c('VE_ANALYSIS_ANY', 'VE_ANALYSIS_ATHRO')
populations <- c('EUR5', 'AFR5')

# -----------------------------------------------------------------------------
# File paths  —  update these to match your directory structure
# -----------------------------------------------------------------------------
prefix      <- '/path/to/gwas/results/glmm.score.6.25.genesisgrm.5pcs.hwecall.snps.auto.noslope.clinicalindiv.'
suffix      <- '.txt.maf0.01'
prefix.wald <- '/path/to/gwas/results/glmm.score.6.25.genesisgrm.5pcs.hwecall.snps.auto.noslope.clinicalindiv.'
suffix.wald <- '_wald.csv'
output_dir  <- '/path/to/output/'

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

# Prepare MR results for forest plots, filtering by population and method
prep_forest_data <- function(data, pop_filter, method_filter = 'Inverse variance weighted') {
  data %>%
    filter(pop == pop_filter & method == method_filter) %>%
    mutate(
      `Vascular Events` = ifelse(outcome == 'VE_ANALYSIS_ANY', 'VE', 'AVE'),
      cytokines = gsub("\\.", "-", sub("log", "", exposure)),
      cytokines = factor(cytokines, levels = c("IL-18", "IL-6", "IL-1b"))
    )
}

# Build a forest plot for a single outcome
make_forest_plot <- function(df, outcome_filter, color, x_label, title,
                             x_limits = c(-0.6, 1.6), x_breaks = seq(-0.5, 1.5, 0.5)) {
  df_plot <- df %>%
    filter(`Vascular Events` == outcome_filter) %>%
    mutate(
      cytokine = recode(exposure,
                        "logIL.6"  = "IL-6",
                        "logIL.1b" = "IL-1\u03b2",
                        "logIL.18" = "IL-18"),
      cytokine = fct_relevel(cytokine, "IL-18", "IL-1\u03b2", "IL-6"),
      pop      = factor(pop, levels = c("EUR", "AFR")),
      label    = paste0("N: ", nsnp, "\nP: ", format.pval(pval, digits = 2))
    )
  
  ggplot(df_plot, aes(x = b, y = cytokine)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    geom_errorbarh(aes(xmin = lo_ci, xmax = up_ci),
                   height = 0.2, color = color, linewidth = 0.8) +
    geom_point(color = color, size = 3) +
    geom_text(aes(label = label), hjust = -0.1, size = 6, family = "Arial") +
    facet_wrap(~pop, nrow = 2, strip.position = "left") +
    scale_x_continuous(limits = x_limits, breaks = x_breaks) +
    labs(x = x_label, y = NULL, title = title) +
    theme_classic(base_family = "Arial", base_size = 16) +
    theme(
      strip.placement = "outside",
      panel.spacing.y = unit(1.5, "lines"),
      strip.text      = element_text(face = "bold", size = 16),
      axis.text.y     = element_text(face = "bold", size = 16),
      axis.text.x     = element_text(size = 16),
      axis.title      = element_text(size = 16),
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 16)
    )
}

# =============================================================================
# PART 1: MR using GWAS score test results with LD-clumped instruments
# =============================================================================

check <- 1
for (p in populations) {
  for (o in outcomes) {
    
    data.outcome <- data.table::fread(paste0(prefix, p, '_', o, suffix))
    
    for (c in cytokines) {
      
      data.exposure <- data.table::fread(paste0(prefix, p, '_', c, suffix))
      
      # Load LD-clumped SNPs to use as instruments (p < 1e-5)
      clumped <- data.table::fread(paste0(prefix, p, '_', c, suffix, '.1e-5.clumped'))
      
      # Format outcome data to TwoSampleMR conventions
      # Beta derived from score test: -(SCORE/VAR); SE = 1/sqrt(VAR)
      outcome <- data.outcome %>%
        filter(SNP %in% clumped$SNP) %>%
        mutate(
          'id.outcome'   = paste0(p, '_', o),
          'outcome'      = o,
          'beta.outcome' = -(SCORE / VAR),
          'se.outcome'   = 1 / sqrt(VAR),
          'eaf.outcome'  = 1 - AF
        ) %>%
        dplyr::rename(
          'effect_allele.outcome' = A1,
          'other_allele.outcome'  = A2,
          'samplesize.outcome'    = N,
          'pval.outcome'          = P
        ) %>%
        dplyr::select(SNP, id.outcome, outcome, beta.outcome, se.outcome, eaf.outcome,
                      effect_allele.outcome, other_allele.outcome,
                      samplesize.outcome, pval.outcome)
      
      # Format exposure data, restricting to SNPs present in the outcome
      exposure <- data.exposure %>%
        filter(SNP %in% outcome$SNP) %>%
        mutate(
          'id.exposure'   = paste0(p, '_', c),
          'exposure'      = c,
          'beta.exposure' = -(SCORE / VAR),
          'eaf.exposure'  = 1 - AF,
          'se.exposure'   = 1 / sqrt(VAR)
        ) %>%
        dplyr::rename(
          'effect_allele.exposure' = A1,
          'other_allele.exposure'  = A2,
          'samplesize.exposure'    = N,
          'pval.exposure'          = P
        ) %>%
        dplyr::select(SNP, id.exposure, exposure, beta.exposure, se.exposure, eaf.exposure,
                      effect_allele.exposure, other_allele.exposure,
                      samplesize.exposure, pval.exposure)
      
      # Harmonise alleles and effect directions between exposure and outcome
      data <- harmonise_data(exposure_dat = exposure, outcome_dat = outcome)
      assign(paste0('harmonised.data.', p, c, '.', o), data)
      
      res.mr <- mr(data)
      
      if (check == 1) {
        res.mr.all <- res.mr
        check <- 2
      } else {
        res.mr.all <- rbind(res.mr.all, res.mr)
      }
    }
  }
}

# Subset to primary MR methods and compute odds ratios
res.mr.all.sub <- res.mr.all %>%
  filter(method %in% c('MR Egger', 'Weighted median', 'Inverse variance weighted')) %>%
  generate_odds_ratios() %>%
  mutate(pop = sapply(id.exposure, function(x) strsplit(x, '\\_')[[1]][1]))

# -----------------------------------------------------------------------------
# Extract unique SNPs per cytokine, outcome, and population for Wald testing
# These lists are saved and used as input to gmmat_wald.R
# -----------------------------------------------------------------------------
AFR5_logIL.18 <- unique(c(harmonised.data.AFR5logIL.18.VE_ANALYSIS_ANY$SNP,
                          harmonised.data.AFR5logIL.18.VE_ANALYSIS_ATHRO$SNP))
AFR5_logIL.1b <- unique(c(harmonised.data.AFR5logIL.1b.VE_ANALYSIS_ANY$SNP,
                          harmonised.data.AFR5logIL.1b.VE_ANALYSIS_ATHRO$SNP))
AFR5_logIL.6  <- unique(c(harmonised.data.AFR5logIL.6.VE_ANALYSIS_ANY$SNP,
                          harmonised.data.AFR5logIL.6.VE_ANALYSIS_ATHRO$SNP))

AFR5_VE_ANALYSIS_ANY   <- unique(c(harmonised.data.AFR5logIL.6.VE_ANALYSIS_ANY$SNP,
                                   harmonised.data.AFR5logIL.1b.VE_ANALYSIS_ANY$SNP,
                                   harmonised.data.AFR5logIL.18.VE_ANALYSIS_ANY$SNP))
AFR5_VE_ANALYSIS_ATHRO <- unique(c(harmonised.data.AFR5logIL.6.VE_ANALYSIS_ATHRO$SNP,
                                   harmonised.data.AFR5logIL.1b.VE_ANALYSIS_ATHRO$SNP,
                                   harmonised.data.AFR5logIL.18.VE_ANALYSIS_ATHRO$SNP))

EUR5_logIL.18 <- unique(c(harmonised.data.EUR5logIL.18.VE_ANALYSIS_ANY$SNP,
                          harmonised.data.EUR5logIL.18.VE_ANALYSIS_ATHRO$SNP))
EUR5_logIL.1b <- unique(c(harmonised.data.EUR5logIL.1b.VE_ANALYSIS_ANY$SNP,
                          harmonised.data.EUR5logIL.1b.VE_ANALYSIS_ATHRO$SNP))
EUR5_logIL.6  <- unique(c(harmonised.data.EUR5logIL.6.VE_ANALYSIS_ANY$SNP,
                          harmonised.data.EUR5logIL.6.VE_ANALYSIS_ATHRO$SNP))

EUR5_VE_ANALYSIS_ANY   <- unique(c(harmonised.data.EUR5logIL.6.VE_ANALYSIS_ANY$SNP,
                                   harmonised.data.EUR5logIL.1b.VE_ANALYSIS_ANY$SNP,
                                   harmonised.data.EUR5logIL.18.VE_ANALYSIS_ANY$SNP))
EUR5_VE_ANALYSIS_ATHRO <- unique(c(harmonised.data.EUR5logIL.6.VE_ANALYSIS_ATHRO$SNP,
                                   harmonised.data.EUR5logIL.1b.VE_ANALYSIS_ATHRO$SNP,
                                   harmonised.data.EUR5logIL.18.VE_ANALYSIS_ATHRO$SNP))

# Save SNP lists to text files for use with gmmat_wald.R
for (snp_list_name in c('AFR5_logIL.18', 'AFR5_logIL.1b', 'AFR5_logIL.6',
                        'AFR5_VE_ANALYSIS_ANY', 'AFR5_VE_ANALYSIS_ATHRO',
                        'EUR5_logIL.18', 'EUR5_logIL.1b', 'EUR5_logIL.6',
                        'EUR5_VE_ANALYSIS_ANY', 'EUR5_VE_ANALYSIS_ATHRO')) {
  write.table(get(snp_list_name),
              file      = paste0(output_dir, snp_list_name, '.txt'),
              row.names = FALSE)
}

# Run gmmat_wald.R on these SNP lists before proceeding to Part 2

# =============================================================================
# PART 2: MR using Wald test results (direct effect size estimates)
# =============================================================================

check <- 1
for (p in populations) {
  for (o in outcomes) {
    
    data.outcome <- read.csv(paste0(prefix.wald, p, '_', o, suffix.wald))
    
    for (c in cytokines) {
      
      data.exposure <- data.table::fread(paste0(prefix.wald, p, '_', c, suffix.wald))
      
      # Format outcome: beta and SE come directly from Wald test output
      outcome <- data.outcome %>%
        mutate(
          'id.outcome'   = paste0(p, '_', o),
          'outcome'      = o,
          'beta.outcome' = -BETA,
          'eaf.outcome'  = 1 - AF
        ) %>%
        dplyr::rename(
          'se.outcome'            = SE,
          'effect_allele.outcome' = A1,
          'other_allele.outcome'  = A2,
          'samplesize.outcome'    = N,
          'pval.outcome'          = PVAL
        ) %>%
        dplyr::select(SNP, id.outcome, outcome, beta.outcome, se.outcome, eaf.outcome,
                      effect_allele.outcome, other_allele.outcome,
                      samplesize.outcome, pval.outcome)
      
      exposure <- data.exposure %>%
        filter(SNP %in% outcome$SNP) %>%
        mutate(
          'id.exposure'   = paste0(p, '_', c),
          'exposure'      = c,
          'beta.exposure' = -BETA,
          'eaf.exposure'  = 1 - AF
        ) %>%
        dplyr::rename(
          'se.exposure'            = SE,
          'effect_allele.exposure' = A1,
          'other_allele.exposure'  = A2,
          'samplesize.exposure'    = N,
          'pval.exposure'          = PVAL
        ) %>%
        dplyr::select(SNP, id.exposure, exposure, beta.exposure, se.exposure, eaf.exposure,
                      effect_allele.exposure, other_allele.exposure,
                      samplesize.exposure, pval.exposure)
      
      data <- harmonise_data(exposure_dat = exposure, outcome_dat = outcome)
      assign(paste0('harmonised.data.', p, c, '.', o), data)
      
      res.mr <- mr(data)
      
      if (check == 1) {
        res.mr.all <- res.mr
        check <- 2
      } else {
        res.mr.all <- rbind(res.mr.all, res.mr)
      }
    }
  }
}

res.mr.all.sub <- res.mr.all %>%
  filter(method %in% c('MR Egger', 'Weighted median', 'Inverse variance weighted')) %>%
  generate_odds_ratios() %>%
  mutate(pop = sapply(id.exposure, function(x) strsplit(x, '\\_')[[1]][1]))

eur <- prep_forest_data(res.mr.all.sub, 'EUR5')
afr <- prep_forest_data(res.mr.all.sub, 'AFR5')

all <- rbind(eur, afr)
all$pop <- gsub("5", "", all$pop)
all$pop <- factor(all$pop, levels = c("EUR", "AFR"))

# IVW forest plots
make_forest_plot(all, "AVE", "firebrick",
                 "Log odds ratio of ASCVD\nper 2-fold increase in log cytokine levels",
                 "ASCVD")

make_forest_plot(all, "VE", "#1B1B6F",
                 "Log odds ratio of Any VE\nper 2-fold increase in log cytokine levels",
                 "Any VE")

# MR Egger forest plots
eur_egger <- prep_forest_data(res.mr.all.sub, 'EUR5', method_filter = 'MR Egger')
afr_egger <- prep_forest_data(res.mr.all.sub, 'AFR5', method_filter = 'MR Egger')
all_egger <- rbind(eur_egger, afr_egger)
all_egger$pop <- gsub("5", "", all_egger$pop)
all_egger$pop <- factor(all_egger$pop, levels = c("EUR", "AFR"))

make_forest_plot(all_egger, "AVE", "firebrick",
                 "Log odds ratio of ASCVD\nper 2-fold increase in log cytokine levels",
                 "ASCVD (MR Egger)",
                 x_limits = c(-1.5, 1.6), x_breaks = seq(-1.5, 1.5, 0.5))

make_forest_plot(all_egger, "VE", "#1B1B6F",
                 "Log odds ratio of Any VE\nper 2-fold increase in log cytokine levels",
                 "Any VE (MR Egger)",
                 x_limits = c(-1.6, 1.6), x_breaks = seq(-1.5, 1.5, 0.5))

write.csv(res.mr.all.sub,
          file      = paste0(output_dir, 'MR_nopriorVE_result.csv'),
          row.names = FALSE)

# =============================================================================
# PART 3: Single-SNP MR with scatter plots
# =============================================================================

check <- 1
for (p in populations) {
  for (c in cytokines) {
    for (o in outcomes) {
      
      dat <- get(paste0('harmonised.data.', p, c, '.', o))
      
      # Run single-SNP MR and filter to nominally significant instruments
      sig_snps <- mr_singlesnp(dat) %>%
        filter(p < 0.05)
      
      # Human-readable labels for plot titles
      name_c <- ifelse(c == 'logIL.18', 'IL-18', ifelse(c == 'logIL.1b', 'IL-1\u03b2', 'IL-6'))
      name_o <- ifelse(o == 'VE_ANALYSIS_ATHRO', 'ASCVD', 'Any VE')
      name_p <- ifelse(p == 'EUR5', 'EUR', 'AFR')
      
      # Compile significant SNP results with exposure/outcome effect sizes
      snps_info   <- dat %>% dplyr::select(SNP, beta.exposure, beta.outcome)
      sig_snps_df <- sig_snps %>%
        dplyr::left_join(snps_info, by = "SNP") %>%
        dplyr::mutate(
          cytokine       = name_c,
          outcome        = name_o,
          population     = name_p,
          beta_singlesnp = b,
          se_singlesnp   = se,
          p_singlesnp    = p
        ) %>%
        dplyr::select(SNP, cytokine, outcome, population,
                      beta.exposure, beta.outcome,
                      beta_singlesnp, se_singlesnp, p_singlesnp)
      
      if (check == 1) {
        sig_snps_all <- sig_snps_df
        check <- 2
      } else {
        sig_snps_all <- dplyr::bind_rows(sig_snps_all, sig_snps_df)
      }
      
      # Base MR scatter plot (IVW line)
      p1 <- mr_scatter_plot(
        mr_results = res.mr.all.sub[res.mr.all.sub$method == 'Inverse variance weighted', ],
        dat        = dat
      )
      
      # Overlay significant SNPs as coloured triangles and add labels
      p1 <- p1[[1]] +
        geom_point(
          data  = subset(p1[[1]]$data, SNP %in% sig_snps$SNP),
          aes(x = beta.exposure, y = beta.outcome,
              color = as.character(beta.outcome > 0)),
          shape = 17,   # filled triangle
          size  = 3.5
        ) +
        geom_text_repel(
          data        = subset(p1[[1]]$data, SNP %in% sig_snps$SNP),
          aes(x = beta.exposure, y = beta.outcome, label = SNP),
          size        = 5,
          fontface    = 'bold',
          box.padding = 0.5
        ) +
        # Unified color scale: IVW line stays blue; positive SNPs red, negative blue
        scale_color_manual(
          values = c(
            "Inverse variance weighted" = "#337ab7",
            "TRUE"                      = "red",
            "FALSE"                     = "blue"
          )
        ) +
        ylim(-3, 3) +
        labs(
          x     = paste0("Effect size of SNP on 2-fold change in ", name_c, " levels"),
          y     = paste0("Effect size of SNP on incidence of ", name_o),
          title = name_p
        ) +
        theme_minimal() +
        theme(
          legend.position = "none",
          axis.text.y     = element_text(face = "bold", size = 16),
          axis.text.x     = element_text(size = 16, face = "bold"),
          axis.title      = element_text(size = 16, face = "bold"),
          plot.title      = element_text(hjust = 0.5, face = "bold", size = 16)
        )
      
      ggsave(
        filename = paste0(output_dir, 'scatter_plot_ssnps_', p, '_', c, '_', o, '.png'),
        plot     = p1,
        width    = 9,
        height   = 7
      )
    }
  }
}

# Save significant single-SNP results (drop any incomplete rows)
sig_snps_all <- sig_snps_all %>% drop_na()
write.csv(sig_snps_all,
          file      = paste0(output_dir, 'significant_ssnp_nopriorve_all.csv'),
          row.names = FALSE)

# =============================================================================
# PART 4: Sensitivity analyses
# =============================================================================

# -----------------------------------------------------------------------------
# MR-PRESSO: outlier detection and corrected causal estimates
# -----------------------------------------------------------------------------
check <- 1
for (p in populations) {
  for (o in outcomes) {
    for (c in cytokines) {
      
      dat  <- get(paste0('harmonised.data.', p, c, '.', o))
      data <- run_mr_presso(dat)
      
      data_res <- data[[1]]$`Main MR results` %>%
        mutate(cytokine = c, pop = p, outcome = o)
      
      if (check == 1) {
        mr_presso_res <- data_res
        check <- 2
      } else {
        mr_presso_res <- rbind(mr_presso_res, data_res)
      }
      
      assign(paste0('mr_presso_res_', p, '_', c, '_', o), data)
    }
  }
}

# Remove NA rows (arise when no outliers are detected and no corrected row is returned)
mr_presso_res <- drop_na(mr_presso_res)

# Reformat MR-PRESSO results to match the main results table and append
results_clean <- mr_presso_res %>%
  mutate(
    cytokine        = factor(cytokine, levels = c("logIL.18", "logIL.1b", "logIL.6")),
    pop             = factor(pop, levels = c("EUR5", "AFR5")),
    Vascular.Events = ifelse(outcome == 'VE_ANALYSIS_ATHRO',
                             'Atherogenic Vascular Events', 'Any Vascular Events'),
    b  = `Causal Estimate`,
    se = Sd
  ) %>%
  generate_odds_ratios() %>%
  dplyr::select(-c(Exposure, `Causal Estimate`, Sd, `T-stat`, `MR Analysis`, Vascular.Events)) %>%
  rename(pval = 'P-value', exposure = 'cytokine') %>%
  mutate(
    method      = 'MR Presso',
    id.exposure = paste0(pop, '_', exposure),
    id.outcome  = paste0(pop, '_', outcome),
    nsnp        = NA
  )

results_clean  <- results_clean[, colnames(res.mr.all.sub)]
res.mr.all.sub <- rbind(res.mr.all.sub, results_clean)

# -----------------------------------------------------------------------------
# Heterogeneity and pleiotropy tests
# -----------------------------------------------------------------------------
check <- 1
for (p in populations) {
  for (c in cytokines) {
    for (o in outcomes) {
      
      data      <- get(paste0('harmonised.data.', p, c, '.', o))
      results   <- as.data.frame(mr_heterogeneity(data))
      results_p <- as.data.frame(mr_pleiotropy_test(data))
      
      if (check == 1) {
        heterogeneity <- results
        pleiotropy    <- results_p
        check <- 2
      } else {
        heterogeneity <- rbind(heterogeneity, results)
        pleiotropy    <- rbind(pleiotropy, results_p)
      }
    }
  }
}