# =============================================================================
# Script:  05_interpretation.R
# Author:  Thomas Rucinski
# Course:  BIOL 716 — Topics in Quantitative Biology and Bioinformatics
# Project: Gene Expression Predictors of Drug Sensitivity in Cancer Cell Lines
#
# Purpose:
#   Biological interpretation of the elastic net modeling results from script 04.
#   This script answers the three core project questions:
#
#   Q1: Which genes are most consistently predictive of drug sensitivity?
#       → Gene frequency analysis + MEK inhibitor deep dive
#
#   Q2: Do predictive genes cluster by drug mechanism of action (MOA)?
#       → MOA-grouped gene set similarity (Jaccard heatmap)
#
#   Q3: Are there cancer type-specific vs pan-cancer predictive signatures?
#       → Cross-cancer gene overlap (pan-cancer vs per-lineage models)
#
#   Plus: Pathway enrichment (ORA) on top predictive genes using HALLMARK
#         gene sets from MSigDB (msigdbr package, CRAN).
#
# Note on enrichment:
#   This script uses a manual hypergeometric over-representation test (base R
#   phyper) combined with msigdbr gene sets. No Bioconductor packages required.
#   The background gene set is the 2,000 genes used in modeling — NOT all
#   human genes, which would inflate significance.
#
# Run from: pharmacogenomics-ccle-prism/ working directory
#
# Input:
#   outputs/rds/02_processed_data.rds       (for background gene list)
#   outputs/rds/04_pan_cancer_models.rds    (pan-cancer gene sets)
#   outputs/rds/04_lineage_models.rds       (per-lineage gene sets)
#   outputs/tables/04_model_performance.csv
#   outputs/tables/04_feature_importance.csv
#
# Output (outputs/figures/):
#   05_gene_frequency.png           most frequently selected genes
#   05_mek_shared_genes.png         genes shared across MEK inhibitor models
#   05_hallmark_enrichment.png      HALLMARK pathway enrichment dotplot
#   05_moa_jaccard.png              gene set overlap by drug MOA class
#   05_cross_cancer_jaccard.png     pan-cancer vs per-lineage gene set overlap
#
# Output (outputs/tables/):
#   05_gene_frequency.csv
#   05_enrichment_top_drugs.csv
#   05_cross_cancer_overlap.csv
# =============================================================================


# ---- 0. Libraries ------------------------------------------------------------

pkgs_cran <- c("tidyverse", "pheatmap", "RColorBrewer", "msigdbr")
for (pkg in pkgs_cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(msigdbr)

OUTPUTS_DIR <- "outputs"

# Consistent color scheme
LINEAGE_COLORS <- c(
  Lung     = "#E41A1C",
  Bowel    = "#377EB8",
  Breast   = "#4DAF4A",
  Pancreas = "#FF7F00"
)

cat("=== Script 05: Biological Interpretation ===\n\n")


# ---- 1. Load data ------------------------------------------------------------

cat("Loading data...\n")

processed   <- readRDS(file.path(OUTPUTS_DIR, "rds", "02_processed_data.rds"))
pan_models  <- readRDS(file.path(OUTPUTS_DIR, "rds", "04_pan_cancer_models.rds"))
lin_models  <- readRDS(file.path(OUTPUTS_DIR, "rds", "04_lineage_models.rds"))
performance <- read_csv(file.path(OUTPUTS_DIR, "tables", "04_model_performance.csv"),
                        show_col_types = FALSE)
feat_imp    <- read_csv(file.path(OUTPUTS_DIR, "tables", "04_feature_importance.csv"),
                        show_col_types = FALSE)

# Background: all 2000 genes used in modeling
background_genes_full <- colnames(processed$expr)   # "SYMBOL (ENTREZID)" format

cat(sprintf("  Model performance rows: %d\n", nrow(performance)))
cat(sprintf("  Feature importance rows: %d\n", nrow(feat_imp)))
cat(sprintf("  Background gene set: %d genes\n\n", length(background_genes_full)))


# ---- 2. Gene name parsing helper ---------------------------------------------
# Gene names are stored as "SYMBOL (ENTREZID)", e.g., "TFAP2A (7020)".
# We need both forms: symbol for MSigDB gene set matching, Entrez for databases.

parse_gene_symbols <- function(gene_strings) {
  str_extract(gene_strings, "^[^\\s(]+")   # everything before the first space or "("
}

parse_entrez_ids <- function(gene_strings) {
  str_extract(gene_strings, "(?<=\\()\\d+(?=\\))")
}

# Parse background genes once
bg_symbols <- parse_gene_symbols(background_genes_full)

cat(sprintf("  Background symbols (sample): %s\n\n",
            paste(head(bg_symbols, 5), collapse = ", ")))


# ---- 3. Identify high-signal drugs -------------------------------------------
# Work with drugs that have CV R² ≥ 0.10 in the pan-cancer model.
# These 51 drugs are where the expression-sensitivity signal is real.

R2_THRESHOLD <- 0.10

pan_perf <- performance |>
  filter(model_type == "pan_cancer", cv_r2 >= R2_THRESHOLD) |>
  arrange(desc(cv_r2))

cat(sprintf("High-signal drugs (pan-cancer R² ≥ %.2f): %d\n\n", R2_THRESHOLD, nrow(pan_perf)))

# Feature importance restricted to high-signal drugs
feat_top <- feat_imp |>
  filter(broad_id %in% pan_perf$broad_id) |>
  mutate(symbol = parse_gene_symbols(gene))


# ---- 4. Gene frequency analysis ----------------------------------------------
# Count how many high-R² drugs each gene is selected for.
# A gene selected across many drugs suggests a broad-spectrum sensitivity biomarker
# rather than a drug-specific predictor.
#
# Direction (positive vs negative coefficient) is also tracked:
#   positive coef → higher expression → more RESISTANT
#   negative coef → higher expression → more SENSITIVE

cat("Step 1: Gene frequency analysis...\n")

gene_freq <- feat_top |>
  group_by(symbol, gene) |>
  summarise(
    n_drugs          = n_distinct(broad_id),
    n_drugs_positive = sum(coefficient > 0),   # selected as resistance predictor
    n_drugs_negative = sum(coefficient < 0),   # selected as sensitivity predictor
    mean_abs_coef    = mean(abs(coefficient)),
    .groups = "drop"
  ) |>
  arrange(desc(n_drugs))

write_csv(gene_freq, file.path(OUTPUTS_DIR, "tables", "05_gene_frequency.csv"))
cat(sprintf("  Total unique genes selected: %d\n", nrow(gene_freq)))
cat(sprintf("  Genes selected in ≥5 drugs:  %d\n", sum(gene_freq$n_drugs >= 5)))
cat(sprintf("  Top 5 genes: %s\n\n",
            paste(head(gene_freq$symbol, 5), collapse = ", ")))

# Plot: top 25 most frequently selected genes
top25_genes <- head(gene_freq, 25) |>
  pivot_longer(cols = c(n_drugs_positive, n_drugs_negative),
               names_to = "direction", values_to = "count") |>
  mutate(direction = ifelse(direction == "n_drugs_positive",
                            "Positive (resistance)", "Negative (sensitivity)"),
         count_signed = ifelse(str_detect(direction, "Negative"), -count, count))

p_freq <- ggplot(top25_genes,
                 aes(x = count_signed,
                     y = reorder(symbol, n_drugs),
                     fill = direction)) +
  geom_col(alpha = 0.85) +
  geom_vline(xintercept = 0, linewidth = 0.5, color = "gray30") +
  scale_fill_manual(
    values = c("Positive (resistance)" = "#D73027",
               "Negative (sensitivity)" = "#4575B4"),
    name = "Coefficient direction"
  ) +
  scale_x_continuous(
    labels = function(x) abs(x),
    name   = "Number of drugs gene is selected for"
  ) +
  labs(
    title    = "Most frequently selected genes across high-R² drugs",
    subtitle = sprintf("Pan-cancer elastic net | %d drugs with CV R² ≥ %.2f | red = resistance predictor, blue = sensitivity",
                       nrow(pan_perf), R2_THRESHOLD),
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

ggsave(file.path(OUTPUTS_DIR, "figures", "05_gene_frequency.png"),
       p_freq, width = 9, height = 7, dpi = 150)
cat("  Saved: outputs/figures/05_gene_frequency.png\n\n")


# ---- 5. MEK inhibitor deep dive ----------------------------------------------
# MEK inhibitors are the largest, most predictable drug class (12 drugs, R² up to 0.49).
# Find genes shared across multiple MEK inhibitor models — these are the core
# gene expression biomarkers of MAPK pathway activity.

cat("Step 2: MEK inhibitor gene analysis...\n")

mek_drugs <- pan_perf |>
  filter(str_detect(tolower(moa), "mek")) |>
  pull(broad_id)

cat(sprintf("  MEK inhibitors with R² ≥ %.2f: %d\n", R2_THRESHOLD, length(mek_drugs)))

mek_genes <- feat_top |>
  filter(broad_id %in% mek_drugs) |>
  group_by(symbol) |>
  summarise(
    n_mek_drugs       = n_distinct(broad_id),
    mean_coefficient  = mean(coefficient),
    direction         = ifelse(mean(coefficient) > 0, "Resistance", "Sensitivity"),
    .groups = "drop"
  ) |>
  filter(n_mek_drugs >= 2) |>   # must appear in ≥2 MEK inhibitor models
  arrange(desc(n_mek_drugs), desc(abs(mean_coefficient)))

cat(sprintf("  Genes in ≥2 MEK inhibitor models: %d\n", nrow(mek_genes)))
cat(sprintf("  Genes in ≥5 MEK inhibitor models: %d\n", sum(mek_genes$n_mek_drugs >= 5)))

# Show the most shared MEK-predictive genes
cat("  Top MEK-predictive genes:\n")
print(head(as.data.frame(mek_genes[, c("symbol","n_mek_drugs","mean_coefficient","direction")]), 15))
cat("\n")

p_mek <- ggplot(head(mek_genes, 30),
                aes(x = n_mek_drugs,
                    y = reorder(symbol, n_mek_drugs),
                    fill = direction)) +
  geom_col(alpha = 0.85) +
  geom_text(aes(label = n_mek_drugs), hjust = -0.3, size = 3) +
  scale_fill_manual(
    values = c("Resistance" = "#D73027", "Sensitivity" = "#4575B4"),
    name   = "Drug effect direction"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2)),
                     breaks = seq(0, length(mek_drugs), 2)) +
  labs(
    title    = sprintf("Core MEK inhibitor sensitivity genes (%d MEK inhibitors)", length(mek_drugs)),
    subtitle = "Genes selected in ≥2 of the pan-cancer MEK inhibitor models",
    x        = "Number of MEK inhibitor models gene appears in",
    y        = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

ggsave(file.path(OUTPUTS_DIR, "figures", "05_mek_shared_genes.png"),
       p_mek, width = 8, height = 7, dpi = 150)
cat("  Saved: outputs/figures/05_mek_shared_genes.png\n\n")


# ---- 6. Pathway enrichment (ORA) ---------------------------------------------
# Over-representation analysis: given the genes selected across high-R² drugs,
# which biological pathways are enriched relative to the 2000-gene background?
#
# Method: hypergeometric test (Fisher's exact / phyper)
#   p = P(X ≥ overlap | background, gene set size, query size)
#
# Gene sets: HALLMARK collection from MSigDB (50 well-curated pathway signatures)
# Background: the 2000 variable genes used for modeling

cat("Step 3: Pathway enrichment (HALLMARK ORA)...\n")

# Load HALLMARK gene sets from MSigDB (human)
hallmarks_raw  <- msigdbr(species = "Homo sapiens", collection = "H")
hallmark_sets  <- split(hallmarks_raw$gene_symbol, hallmarks_raw$gs_name)
cat(sprintf("  Loaded %d HALLMARK gene sets\n", length(hallmark_sets)))

# Generic ORA function using phyper (base R, no Bioconductor needed)
# Hypergeometric test: Fisher's exact on the 2x2 table of gene overlap
run_ora <- function(query_symbols, gene_set_list, background_symbols,
                    min_set_size = 5, max_set_size = 500) {

  query_bg  <- intersect(query_symbols, background_symbols)   # query must be in background
  n_bg      <- length(background_symbols)
  n_query   <- length(query_bg)

  results <- map_dfr(names(gene_set_list), function(gs_name) {
    gs_in_bg  <- intersect(gene_set_list[[gs_name]], background_symbols)
    n_set     <- length(gs_in_bg)
    if (n_set < min_set_size || n_set > max_set_size) return(NULL)

    n_overlap <- length(intersect(query_bg, gs_in_bg))
    if (n_overlap == 0) return(NULL)

    # phyper(q, m, n, k): P(X > q) where
    #   q = overlap - 1, m = gene set size, n = background - set, k = query size
    p_val <- phyper(n_overlap - 1L, n_set, n_bg - n_set, n_query, lower.tail = FALSE)

    tibble(
      pathway      = gs_name,
      n_overlap    = n_overlap,
      n_query      = n_query,
      n_in_set     = n_set,
      n_background = n_bg,
      p_value      = p_val,
      gene_ratio   = n_overlap / n_query,
      bg_ratio     = n_set / n_bg,
      overlap_genes = paste(sort(intersect(query_bg, gs_in_bg)), collapse = ";")
    )
  }) |>
    mutate(p_adj = p.adjust(p_value, method = "BH")) |>
    arrange(p_adj)

  results
}

# --- 6a. ORA on all genes selected across high-R² pan-cancer drugs ---
all_query_symbols <- unique(feat_top$symbol)
cat(sprintf("  Query gene set (all high-R² drugs): %d unique genes\n",
            length(all_query_symbols)))

ora_all <- run_ora(all_query_symbols, hallmark_sets, bg_symbols)
sig_all <- ora_all |> filter(p_adj < 0.05)
cat(sprintf("  Significant pathways (FDR < 0.05): %d\n", nrow(sig_all)))

write_csv(ora_all, file.path(OUTPUTS_DIR, "tables", "05_enrichment_top_drugs.csv"))
cat("  Saved: outputs/tables/05_enrichment_top_drugs.csv\n")

# --- 6b. ORA on MEK inhibitor-specific genes ---
mek_query_symbols <- unique(feat_top$symbol[feat_top$broad_id %in% mek_drugs])
ora_mek <- run_ora(mek_query_symbols, hallmark_sets, bg_symbols)
sig_mek <- ora_mek |> filter(p_adj < 0.05)
cat(sprintf("  MEK inhibitor query: %d genes | Significant pathways: %d\n\n",
            length(mek_query_symbols), nrow(sig_mek)))

# --- 6c. Plot enrichment dotplot ---
# Combine results from both queries, label by source
plot_ora <- bind_rows(
  sig_all |> mutate(query = "All high-R² drugs"),
  sig_mek |> mutate(query = "MEK inhibitors only")
) |>
  mutate(
    pathway_clean = str_replace(pathway, "HALLMARK_", "") |>
                    str_replace_all("_", " ") |>
                    str_to_title(),
    neg_log10_padj = -log10(p_adj)
  ) |>
  # Deduplicate: keep one row per pathway (prioritize MEK-specific if both appear)
  arrange(pathway, desc(query == "MEK inhibitors only")) |>
  distinct(pathway_clean, query, .keep_all = TRUE)

if (nrow(plot_ora) > 0) {
  # Sort pathways by p_adj within each query group
  pathway_order <- plot_ora |>
    group_by(pathway_clean) |>
    summarise(min_padj = min(p_adj)) |>
    arrange(min_padj) |>
    pull(pathway_clean)

  p_ora <- ggplot(plot_ora,
                  aes(x = gene_ratio, y = factor(pathway_clean, levels = rev(pathway_order)),
                      size = n_overlap, color = neg_log10_padj)) +
    geom_point(alpha = 0.9) +
    facet_wrap(~ query, ncol = 2, scales = "free_x") +
    scale_color_gradientn(
      colors = c("steelblue", "orange", "firebrick"),
      name   = expression(-log[10](FDR))
    ) +
    scale_size_continuous(range = c(2, 9), name = "Overlap\n(n genes)") +
    labs(
      title    = "HALLMARK pathway enrichment (ORA)",
      subtitle = sprintf("Hypergeometric test | FDR < 0.05 | background = %d genes",
                         length(bg_symbols)),
      x = "Gene ratio (overlap / query set size)",
      y = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(axis.text.y = element_text(size = 9),
          legend.position = "right")

  ggsave(file.path(OUTPUTS_DIR, "figures", "05_hallmark_enrichment.png"),
         p_ora, width = 12, height = max(5, nrow(plot_ora) * 0.35 + 2), dpi = 150)
  cat("  Saved: outputs/figures/05_hallmark_enrichment.png\n\n")
} else {
  cat("  No significant HALLMARK pathways at FDR < 0.05 — skipping plot\n\n")
}


# ---- 7. MOA-grouped gene set similarity --------------------------------------
# For drug classes with ≥ 3 high-R² drugs, compute the pairwise Jaccard
# similarity between gene sets selected by drugs within each MOA class.
#
# Jaccard(A, B) = |A ∩ B| / |A ∪ B| — ranges 0 (no overlap) to 1 (identical)
#
# Expectation: drugs with the same MOA should share more predictive genes
# than drugs with different MOAs, because they depend on the same pathway.

cat("Step 4: MOA-grouped gene set similarity...\n")

# Keep only MOA classes with ≥ 3 high-R² drugs
moa_counts <- pan_perf |>
  filter(!is.na(moa)) |>
  dplyr::count(moa) |>
  filter(n >= 3)

cat(sprintf("  MOA classes with ≥3 high-R² drugs: %s\n",
            paste(sprintf("%s(%d)", moa_counts$moa, moa_counts$n), collapse = ", ")))

# Build gene set per drug (symbols only)
# Use distinct(broad_id) on pan_perf before joining to prevent row expansion
pan_perf_dedup <- pan_perf |> distinct(broad_id, .keep_all = TRUE)

drug_gene_sets <- feat_top |>
  group_by(broad_id) |>
  summarise(genes = list(unique(symbol)), .groups = "drop") |>
  filter(broad_id %in% pan_perf_dedup$broad_id) |>
  left_join(pan_perf_dedup |> select(broad_id, name, moa, cv_r2), by = "broad_id") |>
  filter(moa %in% moa_counts$moa) |>
  # make.unique guarantees no duplicate row names regardless of how many
  # broad_ids share the same drug name (first gets no suffix, rest get _1, _2 …)
  mutate(label = make.unique(name, sep = "_"))

# Pairwise Jaccard similarity between all drug pairs within the filtered set
jaccard <- function(a, b) {
  if (length(a) == 0 || length(b) == 0) return(0)
  length(intersect(a, b)) / length(union(a, b))
}

drug_labels <- drug_gene_sets$label
n_drugs_moa <- length(drug_labels)
jac_matrix  <- matrix(0, nrow = n_drugs_moa, ncol = n_drugs_moa,
                      dimnames = list(drug_labels, drug_labels))

for (i in seq_len(n_drugs_moa)) {
  for (j in seq_len(n_drugs_moa)) {
    jac_matrix[i, j] <- jaccard(drug_gene_sets$genes[[i]],
                                drug_gene_sets$genes[[j]])
  }
}

cat(sprintf("  Jaccard matrix: %d × %d drugs\n", nrow(jac_matrix), ncol(jac_matrix)))

# Annotation for heatmap rows: color by MOA class
moa_annot <- data.frame(
  MOA = drug_gene_sets$moa,
  row.names = drug_gene_sets$label
)

# Generate MOA colors
moa_classes  <- unique(drug_gene_sets$moa)
moa_palette  <- setNames(
  colorRampPalette(brewer.pal(min(9, length(moa_classes)), "Set1"))(length(moa_classes)),
  moa_classes
)

png(file.path(OUTPUTS_DIR, "figures", "05_moa_jaccard.png"),
    width = 10, height = 8, units = "in", res = 150)
pheatmap(
  jac_matrix,
  clustering_method  = "ward.D2",
  annotation_row     = moa_annot,
  annotation_col     = moa_annot,
  annotation_colors  = list(MOA = moa_palette),
  color              = colorRampPalette(c("white", "#2171B5"))(100),
  main               = "Jaccard similarity of predictive gene sets by drug MOA",
  fontsize_row       = 8,
  fontsize_col       = 8,
  border_color       = NA
)
dev.off()
cat("  Saved: outputs/figures/05_moa_jaccard.png\n\n")


# ---- 8. Cross-cancer gene set comparison -------------------------------------
# For each of the top pan-cancer drugs, compare which genes were selected in the
# per-lineage models vs the pan-cancer model.
#
# A high Jaccard overlap means the drug's predictive gene signature is
# consistent across cancer types (pan-cancer biomarker).
# A low overlap means the predictor is cancer-type specific.
#
# We only compare drugs that were modeled AND have R² > 0 in a given lineage.

cat("Step 5: Cross-cancer gene set comparison...\n")

# Top pan-cancer drugs with R² ≥ 0.15 (more stringent threshold for this comparison)
CROSS_CANCER_R2 <- 0.15
top_pan_drugs <- pan_perf |>
  filter(cv_r2 >= CROSS_CANCER_R2) |>
  # Deduplicate by name (same drug, multiple broad_ids): keep highest R²
  group_by(name) |>
  slice_max(cv_r2, n = 1) |>
  ungroup() |>
  arrange(desc(cv_r2))

cat(sprintf("  Top pan-cancer drugs (R² ≥ %.2f): %d\n", CROSS_CANCER_R2, nrow(top_pan_drugs)))

# Build a nested tibble: for each top drug × lineage, compute Jaccard overlap
# between pan-cancer gene set and lineage-specific gene set
LINEAGES <- c("Lung", "Bowel", "Breast", "Pancreas")

overlap_results <- map_dfr(seq_len(nrow(top_pan_drugs)), function(i) {
  drug_id  <- top_pan_drugs$broad_id[i]
  drug_nm  <- top_pan_drugs$name[i]

  # Pan-cancer gene set for this drug
  pan_genes <- pan_models[[drug_id]]$top_genes |>
    filter(!str_starts(feature, "lineage_")) |>
    pull(feature) |>
    parse_gene_symbols()

  if (length(pan_genes) == 0) return(NULL)

  map_dfr(LINEAGES, function(lin) {
    # Check if this drug was modeled in this lineage
    if (!lin %in% names(lin_models)) return(NULL)
    if (!drug_id %in% names(lin_models[[lin]])) return(NULL)

    lin_r2 <- performance |>
      filter(model_type == "per_lineage", lineage == lin, broad_id == drug_id) |>
      pull(cv_r2)

    lin_genes <- lin_models[[lin]][[drug_id]]$top_genes |>
      pull(feature) |>
      parse_gene_symbols()

    tibble(
      broad_id        = drug_id,
      drug_name       = drug_nm,
      pan_r2          = top_pan_drugs$cv_r2[i],
      lineage         = lin,
      lin_r2          = if (length(lin_r2) > 0) lin_r2 else NA_real_,
      n_pan_genes     = length(pan_genes),
      n_lin_genes     = length(lin_genes),
      n_shared        = length(intersect(pan_genes, lin_genes)),
      jaccard         = jaccard(pan_genes, lin_genes),
      shared_genes    = paste(sort(intersect(pan_genes, lin_genes)), collapse = ";")
    )
  })
})

cat(sprintf("  Drug × lineage comparisons: %d\n", nrow(overlap_results)))

write_csv(overlap_results |> select(-shared_genes),
          file.path(OUTPUTS_DIR, "tables", "05_cross_cancer_overlap.csv"))
cat("  Saved: outputs/tables/05_cross_cancer_overlap.csv\n")

# Plot: Jaccard heatmap — rows = drugs, columns = lineages
if (nrow(overlap_results) > 0) {

  jac_wide <- overlap_results |>
    mutate(drug_label = sprintf("%s (R²=%.2f)", drug_name, pan_r2)) |>
    select(drug_label, lineage, jaccard) |>
    pivot_wider(names_from = lineage, values_from = jaccard, values_fill = NA)

  jac_mat <- as.matrix(jac_wide[, -1])
  rownames(jac_mat) <- jac_wide$drug_label

  # Flag NA cells: drug was not modeled in that lineage
  na_mask <- is.na(jac_mat)
  jac_mat[na_mask] <- -0.05   # slight negative so NA cells render visually distinct

  lineage_order <- intersect(LINEAGES, colnames(jac_mat))
  jac_mat       <- jac_mat[, lineage_order, drop = FALSE]
  colnames(jac_mat) <- c(Lung = "Lung", Bowel = "Colorectal",
                         Breast = "Breast", Pancreas = "Pancreas")[lineage_order]

  # Color: white→blue for 0–1 Jaccard; gray for NA
  n_colors      <- 100
  color_scale   <- c("gray85", colorRampPalette(c("#F7FBFF", "#2171B5"))(n_colors))
  breaks        <- c(-0.1, seq(0, 1, length.out = n_colors + 1))

  png(file.path(OUTPUTS_DIR, "figures", "05_cross_cancer_jaccard.png"),
      width = 8, height = max(5, nrow(jac_mat) * 0.35 + 2),
      units = "in", res = 150)
  pheatmap(
    jac_mat,
    cluster_rows   = TRUE,
    cluster_cols   = FALSE,
    clustering_method = "ward.D2",
    color          = color_scale,
    breaks         = breaks,
    display_numbers = round(replace(jac_mat, jac_mat < 0, NA), 2),
    number_format  = "%.2f",
    number_color   = "gray20",
    fontsize_row   = 9,
    fontsize_col   = 11,
    fontsize_number = 7,
    border_color   = "gray80",
    na_col         = "gray85",
    main           = paste0(
      "Pan-cancer vs per-lineage predictive gene set overlap\n",
      "(Jaccard similarity | gray = drug not modeled in that lineage)"
    )
  )
  dev.off()
  cat("  Saved: outputs/figures/05_cross_cancer_jaccard.png\n\n")
}


# ---- 9. Summary --------------------------------------------------------------

cat("=== Interpretation Summary ===\n\n")

cat("Gene frequency:\n")
cat(sprintf("  Unique genes selected across high-R² drugs: %d\n",    nrow(gene_freq)))
cat(sprintf("  Most selected gene: %s (%d drugs)\n",
            gene_freq$symbol[1], gene_freq$n_drugs[1]))
cat(sprintf("  MEK-shared genes (≥2 MEK inhibitor models): %d\n\n", nrow(mek_genes)))

cat("Pathway enrichment (HALLMARK):\n")
cat(sprintf("  Significant pathways — all top drugs: %d\n", nrow(sig_all)))
cat(sprintf("  Significant pathways — MEK inhibitors: %d\n\n", nrow(sig_mek)))
if (nrow(sig_all) > 0) {
  cat("  Top 5 enriched pathways (all high-R² drugs):\n")
  print(as.data.frame(sig_all[1:min(5, nrow(sig_all)),
                               c("pathway", "n_overlap", "gene_ratio", "p_adj")]))
  cat("\n")
}

cat("Cross-cancer overlap:\n")
if (nrow(overlap_results) > 0) {
  cat(sprintf("  Drug × lineage pairs compared: %d\n", nrow(overlap_results)))
  cat(sprintf("  Median Jaccard (pan vs lineage): %.2f\n",
              median(overlap_results$jaccard, na.rm = TRUE)))
  cat(sprintf("  Pairs with Jaccard > 0.30 (strong overlap): %d\n\n",
              sum(overlap_results$jaccard > 0.30, na.rm = TRUE)))
}

cat("=== Script 05 complete. ===\n")
cat("Pipeline complete. See outputs/figures/ for all plots.\n")
