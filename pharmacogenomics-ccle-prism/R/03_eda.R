# =============================================================================
# Script:  03_eda.R
# Author:  Thomas Rucinski
# Course:  BIOL 716 — Topics in Quantitative Biology and Bioinformatics
# Project: Gene Expression Predictors of Drug Sensitivity in Cancer Cell Lines
#
# Purpose:
#   Exploratory Data Analysis (EDA) — visualize the structure of the data before
#   modeling. The goal is to understand:
#     1. Do the four cancer types have distinct gene expression profiles? (PCA)
#     2. How well-separated are cancer types in a non-linear embedding? (UMAP)
#     3. What does the drug sensitivity landscape look like per cancer type?
#     4. Which drugs show the most variable sensitivity across cell lines?
#
# Why EDA before modeling?
#   EDA reveals whether our data look reasonable and flags any surprises.
#   If cancer types DON'T cluster by expression, that's informative: it may mean
#   our 2000-gene filter still has lot of noise, or that these cancers truly share
#   expression programs. Either way, knowing this shapes how we interpret models.
#
# Run from: pharmacogenomics-ccle-prism/ working directory
#
# Input:
#   outputs/rds/02_processed_data.rds   (from script 02)
#
# Output (outputs/figures/):
#   03_pca_expression.png        PCA of gene expression, colored by cancer type
#   03_pca_variance_explained.png  Scree plot of PCA variance explained
#   03_umap_expression.png       UMAP embedding (if umap package available)
#   03_auc_distributions.png     Drug sensitivity (AUC) distributions by lineage
#   03_auc_heatmap_top_drugs.png Heatmap: top variable drugs × cell lines
# =============================================================================


# ---- 0. Libraries ------------------------------------------------------------

pkgs <- c("tidyverse", "pheatmap", "RColorBrewer")
for (pkg in pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(tidyverse)
library(pheatmap)
library(RColorBrewer)

# UMAP
has_umap <- requireNamespace("umap", quietly = TRUE)
if (!has_umap) {
  message("Installing umap package (needed for UMAP plot):")
  install.packages("umap")
  has_umap <- requireNamespace("umap", quietly = TRUE)
}
if (has_umap) library(umap)

OUTPUTS_DIR <- "outputs"

# Consistent color palette for the 4 lineages (used across all plots)
LINEAGE_COLORS <- c(
  Lung     = "#E41A1C",   # red
  Bowel    = "#377EB8",   # blue
  Breast   = "#4DAF4A",   # green
  Pancreas = "#FF7F00"    # orange
)

LINEAGE_LABELS <- c(
  Lung     = "Lung",
  Bowel    = "Colorectal",
  Breast   = "Breast",
  Pancreas = "Pancreas"
)


# ---- 1. Load processed data --------------------------------------------------

cat("=== Script 03: Exploratory Data Analysis ===\n\n")
cat("Loading processed data from script 02:\n")

data <- readRDS(file.path(OUTPUTS_DIR, "rds", "02_processed_data.rds"))

expr      <- data$expr
auc       <- data$auc
cell_info <- data$cell_info
drug_info <- data$drug_info

# Create a clean annotation data frame for plotting
# (aligns cell line order with expr matrix rownames)
cell_annot <- cell_info |>
  filter(ModelID %in% rownames(expr)) |>
  arrange(match(ModelID, rownames(expr))) |>
  mutate(
    lineage_label = LINEAGE_LABELS[OncotreeLineage],
    color         = LINEAGE_COLORS[OncotreeLineage]
  )

cat(sprintf("  Expression: %d cell lines × %d genes\n", nrow(expr), ncol(expr)))
cat(sprintf("  AUC:        %d cell lines × %d drugs\n\n", nrow(auc), ncol(auc)))


# ---- 2. PCA of gene expression -----------------------------------------------
# PCA projects the high-dimensional expression data (2000 genes) into a small
# number of principal components (PCs) that capture the most variance.
# PC1 and PC2 together often explain 20-40% of variance in RNA-seq data.
#
# We scale genes to mean=0, sd=1 before PCA so that highly-expressed genes
# don't dominate just because of their larger absolute values.

cat("Step 1: Principal Component Analysis (PCA):\n")

# prcomp() centers by default; scale.=TRUE standardizes each gene
pca_result <- prcomp(expr, center = TRUE, scale. = TRUE)

# Variance explained by each PC
var_explained <- pca_result$sdev^2 / sum(pca_result$sdev^2)

cat(sprintf("  PC1: %.1f%% variance explained\n", 100 * var_explained[1]))
cat(sprintf("  PC2: %.1f%% variance explained\n", 100 * var_explained[2]))
cat(sprintf("  PC3: %.1f%% variance explained\n", 100 * var_explained[3]))
cat(sprintf("  Top 10 PCs: %.1f%% cumulative variance\n\n",
            100 * sum(var_explained[1:10])))

# Build PCA scores data frame for plotting
pca_df <- as_tibble(pca_result$x[, 1:10]) |>
  mutate(
    ModelID       = rownames(expr),
    OncotreeLineage = cell_annot$OncotreeLineage[match(ModelID, cell_annot$ModelID)],
    lineage_label   = LINEAGE_LABELS[OncotreeLineage]
  )

# --- PCA scatter: PC1 vs PC2
p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = OncotreeLineage)) +
  geom_point(size = 2.2, alpha = 0.8) +
  scale_color_manual(values = LINEAGE_COLORS,
                     labels = LINEAGE_LABELS,
                     name   = "Cancer type") +
  labs(
    title    = "PCA of gene expression — top 2,000 variable genes",
    subtitle = sprintf("PC1 = %.1f%% | PC2 = %.1f%% variance explained",
                       100 * var_explained[1], 100 * var_explained[2]),
    x = sprintf("PC1 (%.1f%%)", 100 * var_explained[1]),
    y = sprintf("PC2 (%.1f%%)", 100 * var_explained[2])
  ) +
  theme_bw(base_size = 13) +
  theme(legend.position = "right")

ggsave(file.path(OUTPUTS_DIR, "figures", "03_pca_expression.png"),
       p_pca, width = 8, height = 6, dpi = 150)
cat("  Saved: outputs/figures/03_pca_expression.png\n")

# --- Scree plot: cumulative variance explained
scree_df <- tibble(
  PC  = seq_along(var_explained),
  var = var_explained,
  cum = cumsum(var_explained)
)

p_scree <- ggplot(scree_df[1:30, ], aes(x = PC)) +
  geom_col(aes(y = var), fill = "steelblue", alpha = 0.8) +
  geom_line(aes(y = cum), color = "firebrick", linewidth = 1) +
  geom_point(aes(y = cum), color = "firebrick", size = 2) +
  scale_y_continuous(
    name     = "Variance explained (per PC)",
    labels   = scales::percent,
    sec.axis = sec_axis(~., name = "Cumulative variance explained",
                        labels = scales::percent)
  ) +
  labs(
    title    = "PCA scree plot — top 30 principal components",
    subtitle = "Bars = per-PC variance | Red line = cumulative variance",
    x = "Principal Component"
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(OUTPUTS_DIR, "figures", "03_pca_variance_explained.png"),
       p_scree, width = 8, height = 5, dpi = 150)
cat("  Saved: outputs/figures/03_pca_variance_explained.png\n\n")


# ---- 3. UMAP embedding -------------------------------------------------------
# UMAP is a non-linear dimensionality reduction method that often reveals
# cluster structure that PCA misses. It's particularly good at preserving
# local neighborhood structure in high-dimensional data.
# Unlike PCA, UMAP is stochastic — set seed for reproducibility.

if (has_umap) {
  cat("Step 2: UMAP embedding:\n")

  set.seed(42)
  umap_config         <- umap.defaults
  umap_config$n_neighbors  <- 15   # local neighborhood size (typical: 10-30)
  umap_config$min_dist     <- 0.1  # minimum distance in embedding (typical: 0.05-0.5)

  umap_result <- umap(expr, config = umap_config)

  umap_df <- tibble(
    UMAP1           = umap_result$layout[, 1],
    UMAP2           = umap_result$layout[, 2],
    ModelID         = rownames(expr),
    OncotreeLineage = cell_annot$OncotreeLineage[match(rownames(expr), cell_annot$ModelID)]
  )

  p_umap <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = OncotreeLineage)) +
    geom_point(size = 2.2, alpha = 0.85) +
    scale_color_manual(values = LINEAGE_COLORS,
                       labels = LINEAGE_LABELS,
                       name   = "Cancer type") +
    labs(
      title    = "UMAP of gene expression — top 2,000 variable genes",
      subtitle = sprintf("n_neighbors = %d | min_dist = %.2f | seed = 42",
                         umap_config$n_neighbors, umap_config$min_dist),
      x = "UMAP 1", y = "UMAP 2"
    ) +
    theme_bw(base_size = 13) +
    theme(legend.position = "right")

  ggsave(file.path(OUTPUTS_DIR, "figures", "03_umap_expression.png"),
         p_umap, width = 8, height = 6, dpi = 150)
  cat("  Saved: outputs/figures/03_umap_expression.png\n\n")
} else {
  cat("  Skipping UMAP (umap package not available)\n\n")
}


# ---- 4. Drug sensitivity (AUC) distributions ---------------------------------
# Look at the distribution of AUC values per cancer type.
# This tells us:
#   - whether certain cancer types are generally more sensitive/resistant
#   - how much variation exists within each cancer type
#   - whether AUC values look reasonable (should be mostly between 0 and 1.5)

cat("Step 3: Drug sensitivity distributions:\n")

# Convert AUC matrix to long format for ggplot
# We'll sample drugs to avoid overplotting (use all cell lines × 200 random drugs)
set.seed(123)
n_drugs_sample <- min(200, ncol(auc))
drug_sample    <- sample(colnames(auc), n_drugs_sample)

auc_long <- auc[, drug_sample] |>
  as_tibble(rownames = "ModelID") |>
  pivot_longer(-ModelID, names_to = "broad_id", values_to = "auc_value") |>
  filter(!is.na(auc_value)) |>
  left_join(cell_annot |> select(ModelID, OncotreeLineage), by = "ModelID")

# Violin + boxplot of AUC by lineage
p_auc_dist <- ggplot(auc_long,
                     aes(x = OncotreeLineage, y = auc_value,
                         fill = OncotreeLineage, color = OncotreeLineage)) +
  geom_violin(alpha = 0.4, linewidth = 0.5) +
  geom_boxplot(width = 0.15, alpha = 0.8, outlier.size = 0.5,
               color = "gray20", fill = "white") +
  scale_fill_manual(values = LINEAGE_COLORS,  guide = "none") +
  scale_color_manual(values = LINEAGE_COLORS, guide = "none") +
  scale_x_discrete(labels = LINEAGE_LABELS) +
  labs(
    title    = "Drug sensitivity (AUC) distribution by cancer type",
    subtitle = sprintf("AUC from PRISM secondary screen | %d randomly sampled drugs",
                       n_drugs_sample),
    x = "Cancer type",
    y = "AUC (higher = more resistant)"
  ) +
  theme_bw(base_size = 13)

ggsave(file.path(OUTPUTS_DIR, "figures", "03_auc_distributions.png"),
       p_auc_dist, width = 8, height = 6, dpi = 150)
cat("  Saved: outputs/figures/03_auc_distributions.png\n\n")


# ---- 5. Heatmap: most variable drugs across cell lines ----------------------
# Identify the top 50 most variable drugs (by AUC SD across cell lines),
# and plot a heatmap. This gives a first glimpse at which drugs have
# interesting differential sensitivity across cancer types.

cat("Step 4: Drug sensitivity heatmap (top variable drugs):\n")

# Compute SD of AUC per drug (ignoring NA)
drug_sd    <- apply(auc, 2, sd, na.rm = TRUE)
top50_drugs <- names(sort(drug_sd, decreasing = TRUE))[1:50]
auc_top50   <- auc[, top50_drugs]

# Replace drug broad_ids with human-readable names where available
drug_name_map <- drug_info |>
  filter(broad_id %in% top50_drugs) |>
  select(broad_id, name) |>
  distinct(broad_id, .keep_all = TRUE)
colname_labels <- ifelse(
  top50_drugs %in% drug_name_map$broad_id,
  drug_name_map$name[match(top50_drugs, drug_name_map$broad_id)],
  top50_drugs
)
colnames(auc_top50) <- colname_labels

# Annotation: color cell lines by cancer type
annot_row <- data.frame(
  Cancer_type = LINEAGE_LABELS[
    cell_annot$OncotreeLineage[match(rownames(auc_top50), cell_annot$ModelID)]
  ],
  row.names = rownames(auc_top50)
)

annot_colors <- list(
  Cancer_type = setNames(
    LINEAGE_COLORS,
    LINEAGE_LABELS[names(LINEAGE_COLORS)]
  )
)

# pheatmap scales columns (drugs) by default — we use scale = "column"
# to center/scale each drug's AUC values, making relative sensitivity visible
png(file.path(OUTPUTS_DIR, "figures", "03_auc_heatmap_top_drugs.png"),
    width = 14, height = 10, units = "in", res = 150)
pheatmap(
  auc_top50,
  scale            = "column",
  clustering_method = "ward.D2",
  annotation_row   = annot_row,
  annotation_colors = annot_colors,
  show_rownames    = FALSE,
  fontsize_col     = 7,
  color            = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  main             = paste0(
    "Top 50 most variable drugs — AUC heatmap\n",
    "(scaled by drug; red = sensitive, blue = resistant)"
  )
)
dev.off()
cat("  Saved: outputs/figures/03_auc_heatmap_top_drugs.png\n\n")


# ---- 6. EDA summary ----------------------------------------------------------

cat("=== EDA Summary ===\n\n")
cat(sprintf("  Final cohort:    %d cell lines × %d genes × %d drugs\n",
            nrow(expr), ncol(expr), ncol(auc)))
cat(sprintf("  PCA PC1+PC2:     %.1f%% variance explained\n",
            100 * sum(var_explained[1:2])))

cat("\n  AUC summary by lineage:\n")
auc_summary <- auc_long |>
  group_by(OncotreeLineage) |>
  summarise(
    n_obs   = n(),
    median  = round(median(auc_value), 3),
    mean    = round(mean(auc_value),   3),
    sd      = round(sd(auc_value),     3),
    .groups = "drop"
  ) |>
  mutate(Lineage = LINEAGE_LABELS[OncotreeLineage]) |>
  select(Lineage, n_obs, median, mean, sd)
print(as.data.frame(auc_summary))

cat("\n=== Script 03 complete. ===\n")
cat("Check outputs/figures/ for all plots.\n")
cat("Next: run R/04_modeling.R (LASSO / Elastic Net)\n")
