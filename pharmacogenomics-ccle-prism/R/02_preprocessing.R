# =============================================================================
# Script:  02_preprocessing.R
# Author:  Thomas Rucinski
# Course:  BIOL 716 — Topics in Quantitative Biology and Bioinformatics
# Project: Gene Expression Predictors of Drug Sensitivity in Cancer Cell Lines
#
# Purpose:
#   Apply quality control and feature reduction to the merged data from script 01.
#   The raw expression matrix has ~19,000 genes. Most of these are uninformative
#   for predicting drug sensitivity because they barely vary across cell lines.
#   We reduce to the top ~2,000 most variable genes using IQR filtering.
#   We also filter drugs to those with sufficient coverage across our cell lines.
#
# Why these steps?
#   - IQR filtering:   removes genes with near-zero variance, which contribute
#     noise without signal. IQR is robust to outliers (unlike SD or variance).
#   - Drug coverage:   many PRISM drugs were not tested in all cell lines.
#     Modeling on drugs with too many missing values leads to unreliable results.
#   - Expression QC:   flags cell lines with anomalously low total expression,
#     which can indicate a failed sequencing run.
#
# Input:
#   outputs/rds/01_merged_data.rds   (from script 01)
#
# Output:
#   outputs/rds/02_processed_data.rds
#   outputs/tables/02_gene_variance_summary.csv
#   outputs/tables/02_drug_coverage_summary.csv
#   outputs/figures/02_iqr_distribution.png
#   outputs/figures/02_drug_coverage.png
#   outputs/figures/02_expression_qc.png
# =============================================================================


# ---- 0. Libraries ------------------------------------------------------------

if (!requireNamespace("tidyverse", quietly = TRUE)) install.packages("tidyverse")
library(tidyverse)
if (!requireNamespace("matrixStats", quietly = TRUE)) install.packages("matrixStats")
library(matrixStats)

OUTPUTS_DIR <- "outputs"


# ---- 1. Load merged data from script 01 --------------------------------------

cat("=== Script 02: Preprocessing ===\n\n")
cat("Loading merged data from script 01:\n")

data <- readRDS(file.path(OUTPUTS_DIR, "rds", "01_merged_data.rds"))

# Unpack for convenience
expr      <- data$expr       # cell lines × genes matrix
auc       <- data$auc        # cell lines × drugs matrix
cell_info <- data$cell_info  # data.frame of cell line metadata
drug_info <- data$drug_info  # data.frame of drug metadata

cat(sprintf("  Expression: %d cell lines × %d genes\n", nrow(expr), ncol(expr)))
cat(sprintf("  AUC:        %d cell lines × %d drugs\n", nrow(auc),  ncol(auc)))
cat(sprintf("  Cell lines: %d | Drugs: %d\n\n",
            nrow(cell_info), nrow(drug_info)))


# ---- 2. Expression QC: flag low-expression cell lines ------------------------
# Compute per-cell-line median expression across all genes.
# Cell lines with very low median may have a sequencing quality issue.
# We flag rather than immediately remove — check the plot first.

cat("Step 1: Expression quality control:\n")

cell_median_expr <- rowMedians(expr)   # one value per cell line
names(cell_median_expr) <- rownames(expr)

# Flag cell lines more than 3 MADs below the median of medians
expr_median_global <- median(cell_median_expr)
expr_mad           <- mad(cell_median_expr)
low_expr_threshold <- expr_median_global - 3 * expr_mad
low_expr_flags     <- cell_median_expr < low_expr_threshold

cat(sprintf("  Global median expression: %.3f\n", expr_median_global))
cat(sprintf("  Low-expression threshold (median - 3×MAD): %.3f\n", low_expr_threshold))
cat(sprintf("  Cell lines flagged as low-expression: %d\n\n",
            sum(low_expr_flags)))

# Plot expression QC
df_qc <- tibble(
  ModelID     = names(cell_median_expr),
  median_expr = cell_median_expr,
  flagged     = low_expr_flags
) |>
  left_join(cell_info |> select(ModelID, OncotreeLineage), by = "ModelID")

p_qc <- ggplot(df_qc, aes(x = median_expr, fill = OncotreeLineage)) +
  geom_histogram(bins = 40, alpha = 0.8, color = "white", linewidth = 0.2) +
  geom_vline(xintercept = low_expr_threshold, linetype = "dashed",
             color = "red", linewidth = 0.8) +
  annotate("text", x = low_expr_threshold + 0.05, y = Inf,
           label = "Low-expression\nthreshold (3×MAD)",
           hjust = 0, vjust = 1.5, size = 3, color = "red") +
  scale_fill_brewer(palette = "Set2", name = "Lineage") +
  labs(
    title    = "Per-cell-line median gene expression",
    subtitle = "Flagged cell lines (red dashed) are >3 MADs below the global median",
    x        = "Median log2(TPM+1)",
    y        = "Number of cell lines"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

ggsave(file.path(OUTPUTS_DIR, "figures", "02_expression_qc.png"),
       p_qc, width = 8, height = 5, dpi = 150)
cat("  Saved: outputs/figures/02_expression_qc.png\n\n")


# ---- 3. Gene variance filtering (IQR) ----------------------------------------
# IQR (interquartile range) measures how spread out each gene's expression is
# across all cell lines. A gene with IQR ≈ 0 is essentially constant — it carries
# no information for distinguishing cell lines by drug sensitivity.
#
# Standard practice in transcriptomics: keep top N genes by IQR.
# N = 2,000 is a common choice that balances signal retention vs model complexity.
# With ~19,000 genes → LASSO regression would be extremely slow and prone to
# overfitting; 2,000 genes gives us a much more tractable feature space.

cat("Step 2: IQR-based gene filtering:\n")
N_GENES <- 2000

gene_iqr <- apply(expr, 2, IQR, na.rm = TRUE)

cat(sprintf("  Computing IQR for %d genes:\n", length(gene_iqr)))
cat(sprintf("  IQR range: %.4f – %.4f\n", min(gene_iqr), max(gene_iqr)))

# Rank genes by IQR and keep the top N
top_genes  <- names(sort(gene_iqr, decreasing = TRUE))[1:N_GENES]
expr_filt  <- expr[, top_genes]

cat(sprintf("  Kept top %d genes by IQR\n", N_GENES))
cat(sprintf("  IQR cutoff at rank %d: %.4f\n\n",
            N_GENES, gene_iqr[top_genes[N_GENES]]))

# Save gene IQR summary table
gene_var_df <- tibble(
  gene  = names(gene_iqr),
  iqr   = gene_iqr,
  rank  = rank(-gene_iqr),
  kept  = names(gene_iqr) %in% top_genes
) |> arrange(rank)

write_csv(gene_var_df,
          file.path(OUTPUTS_DIR, "tables", "02_gene_variance_summary.csv"))
cat("  Saved: outputs/tables/02_gene_variance_summary.csv\n")

# Plot IQR distribution
p_iqr <- ggplot(gene_var_df, aes(x = iqr, fill = kept)) +
  geom_histogram(bins = 60, alpha = 0.85, color = "white", linewidth = 0.2) +
  geom_vline(xintercept = gene_iqr[top_genes[N_GENES]],
             linetype = "dashed", color = "firebrick", linewidth = 0.8) +
  scale_fill_manual(values = c("FALSE" = "gray70", "TRUE" = "steelblue"),
                    labels = c("Removed", sprintf("Kept (top %d)", N_GENES)),
                    name = NULL) +
  labs(
    title    = "Gene expression variance across cell lines",
    subtitle = sprintf("IQR cutoff (dashed red) retains top %d of %d genes",
                       N_GENES, length(gene_iqr)),
    x        = "IQR of log2(TPM+1) across cell lines",
    y        = "Number of genes"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

ggsave(file.path(OUTPUTS_DIR, "figures", "02_iqr_distribution.png"),
       p_iqr, width = 8, height = 5, dpi = 150)
cat("  Saved: outputs/figures/02_iqr_distribution.png\n\n")


# ---- 4. Drug coverage filtering ----------------------------------------------
# Not every drug in PRISM was tested in every cell line — many entries are NA.
# For modeling, we need drugs with enough data points.
#
# Strategy: calculate the fraction of non-NA values per drug across our cell lines.
# Drop drugs with < MIN_COVERAGE (50%) of cell lines having AUC measurements.
# Then drop cell lines with < MIN_CELL_COVERAGE (50%) of remaining drugs measured.

cat("Step 3: Drug coverage filtering:\n")
MIN_COVERAGE <- 0.50   # at least 50% of cell lines must have an AUC value

drug_coverage <- colMeans(!is.na(auc))   # fraction of non-NA per drug
drugs_kept    <- names(drug_coverage[drug_coverage >= MIN_COVERAGE])
auc_filt      <- auc[, drugs_kept]

cat(sprintf("  Total drugs before filtering:  %d\n", ncol(auc)))
cat(sprintf("  Drugs with ≥%.0f%% coverage:     %d\n",
            MIN_COVERAGE * 100, length(drugs_kept)))
cat(sprintf("  Drugs removed:                 %d\n\n",
            ncol(auc) - length(drugs_kept)))

# Also report cell line coverage (after drug filtering)
cell_coverage <- rowMeans(!is.na(auc_filt))
cat(sprintf("  Cell line AUC completeness (after drug filter):\n"))
cat(sprintf("    Median: %.1f%% | Min: %.1f%% | Max: %.1f%%\n\n",
            100 * median(cell_coverage),
            100 * min(cell_coverage),
            100 * max(cell_coverage)))

# Save drug coverage summary
drug_cov_df <- tibble(
  broad_id       = names(drug_coverage),
  coverage_frac  = drug_coverage,
  n_cell_lines   = round(drug_coverage * nrow(auc)),
  kept           = names(drug_coverage) %in% drugs_kept
) |>
  left_join(drug_info |> select(broad_id, name, moa), by = "broad_id") |>
  arrange(desc(coverage_frac))

write_csv(drug_cov_df,
          file.path(OUTPUTS_DIR, "tables", "02_drug_coverage_summary.csv"))
cat("  Saved: outputs/tables/02_drug_coverage_summary.csv\n")

# Plot drug coverage distribution
p_cov <- ggplot(drug_cov_df, aes(x = coverage_frac, fill = kept)) +
  geom_histogram(bins = 40, alpha = 0.85, color = "white", linewidth = 0.2) +
  geom_vline(xintercept = MIN_COVERAGE,
             linetype = "dashed", color = "firebrick", linewidth = 0.8) +
  scale_fill_manual(values = c("FALSE" = "gray70", "TRUE" = "steelblue"),
                    labels = c("Removed", sprintf("Kept (≥%.0f%%)", MIN_COVERAGE * 100)),
                    name = NULL) +
  scale_x_continuous(labels = scales::percent) +
  labs(
    title    = "Drug coverage across cancer cell lines",
    subtitle = sprintf("Fraction of cell lines with non-NA AUC for each of %d drugs",
                       ncol(auc)),
    x        = "Fraction of cell lines with AUC measurement",
    y        = "Number of drugs"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

ggsave(file.path(OUTPUTS_DIR, "figures", "02_drug_coverage.png"),
       p_cov, width = 8, height = 5, dpi = 150)
cat("  Saved: outputs/figures/02_drug_coverage.png\n\n")


# ---- 5. Filter drug_info to retained drugs -----------------------------------

drug_info_filt <- drug_info |>
  filter(broad_id %in% colnames(auc_filt))


# ---- 6. Final summary --------------------------------------------------------

cat("Step 4: Final dataset summary:\n\n")
cat("  Expression matrix (filtered):\n")
cat(sprintf("    %d cell lines × %d genes\n", nrow(expr_filt), ncol(expr_filt)))
cat("  AUC matrix (filtered):\n")
cat(sprintf("    %d cell lines × %d drugs\n", nrow(auc_filt), ncol(auc_filt)))
cat("\n")
cat("  Cell lines per lineage (final):\n")
print(table(cell_info$OncotreeLineage[cell_info$ModelID %in% rownames(expr_filt)]))
cat("\n")
cat("  AUC value distribution (across all cell lines × drugs):\n")
auc_vals <- as.vector(auc_filt)
cat(sprintf("    Min: %.3f | Median: %.3f | Mean: %.3f | Max: %.3f\n",
            min(auc_vals, na.rm = TRUE),
            median(auc_vals, na.rm = TRUE),
            mean(auc_vals, na.rm = TRUE),
            max(auc_vals, na.rm = TRUE)))
cat(sprintf("    Fraction NA: %.1f%%\n\n",
            100 * mean(is.na(auc_vals))))


# ---- 7. Save processed data --------------------------------------------------

cat("Saving processed data:\n")

processed_data <- list(
  expr      = expr_filt,       # filtered: cell lines × top 2000 genes
  auc       = auc_filt,        # filtered: cell lines × high-coverage drugs
  cell_info = cell_info,       # unchanged from script 01
  drug_info = drug_info_filt,  # filtered to drugs kept after coverage QC
  # QC metadata (useful to reference later)
  qc = list(
    n_genes_original  = ncol(expr),
    n_genes_kept      = ncol(expr_filt),
    n_drugs_original  = ncol(auc),
    n_drugs_kept      = ncol(auc_filt),
    drug_cov_cutoff   = MIN_COVERAGE,
    low_expr_flags    = low_expr_flags
  )
)

rds_path <- file.path(OUTPUTS_DIR, "rds", "02_processed_data.rds")
saveRDS(processed_data, rds_path)
cat(sprintf("  Saved: %s\n", rds_path))

cat("\n=== 02_preprocessing.R complete. ===\n")
cat("Next: run R/03_eda.R\n")
