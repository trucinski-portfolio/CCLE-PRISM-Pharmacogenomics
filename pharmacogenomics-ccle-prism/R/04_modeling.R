# =============================================================================
# Script:  04_modeling.R
# Author:  Thomas Rucinski
# Course:  BIOL 716 — Topics in Quantitative Biology and Bioinformatics
# Project: Gene Expression Predictors of Drug Sensitivity in Cancer Cell Lines
#
# Purpose:
#   Fit elastic net regression models predicting drug AUC from gene expression.
#   Two strategies:
#     (1) Pan-cancer: all 174 cell lines, cancer lineage added as covariate
#     (2) Per-lineage: fit separately within each of the 4 cancer types
#
# Why elastic net (alpha = 0.5) instead of pure LASSO (alpha = 1)?
#   Genes are highly co-expressed — pathway members move together. Pure LASSO
#   arbitrarily picks one gene from a correlated group and zeros the rest.
#   Elastic net (mix of LASSO + Ridge penalties) tends to select whole groups
#   of correlated predictors, which is more biologically interpretable.
#   You can change ALPHA below if you want to compare pure LASSO vs elastic net.
#
# Runtime note:
#   With 174 samples × 2000 genes, each cv.glmnet call takes ~1-3 seconds.
#   Set MAX_DRUGS to a small number (e.g. 50) for a quick test run, then
#   set it to Inf to model all qualifying drugs.
#
# Run from: pharmacogenomics-ccle-prism/ working directory
#
# Input:
#   outputs/rds/02_processed_data.rds
#
# Output:
#   outputs/rds/04_pan_cancer_models.rds      model fits + coefficients
#   outputs/rds/04_lineage_models.rds         per-lineage model fits
#   outputs/tables/04_model_performance.csv   R², RMSE, Pearson r per drug
#   outputs/tables/04_feature_importance.csv  non-zero gene coefficients
#   outputs/figures/04_r2_distribution.png    R² histograms
#   outputs/figures/04_top_drugs_pan_cancer.png  top 30 most predictable drugs
# =============================================================================


# ---- 0. Libraries ------------------------------------------------------------

pkgs <- c("glmnet", "tidyverse")
for (pkg in pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(glmnet)    # elastic net / LASSO
library(tidyverse)

OUTPUTS_DIR <- "outputs"
set.seed(42)   # reproducibility


# ---- 1. Load processed data --------------------------------------------------

cat("=== Script 04: Elastic Net Modeling ===\n\n")
cat("Loading processed data from script 02:\n")

data      <- readRDS(file.path(OUTPUTS_DIR, "rds", "02_processed_data.rds"))
expr      <- data$expr        # 174 × 2000 expression matrix
auc       <- data$auc         # 174 × 1502 AUC matrix
cell_info <- data$cell_info   # cell line metadata
drug_info <- data$drug_info   # drug metadata

cat(sprintf("  Expression: %d cell lines × %d genes\n",  nrow(expr), ncol(expr)))
cat(sprintf("  AUC:        %d cell lines × %d drugs\n\n", nrow(auc),  ncol(auc)))


# ---- 2. Configuration --------------------------------------------------------

ALPHA           <- 0.5    # 0 = Ridge, 0.5 = Elastic Net, 1 = LASSO
N_FOLDS         <- 10     # cross-validation folds
MIN_SAMPLES_PAN <- 20     # min non-NA cell lines to model a drug (pan-cancer)
MIN_SAMPLES_LIN <- 10     # min non-NA cell lines for per-lineage models
MIN_SD_AUC      <- 0.15   # min AUC standard deviation — skip near-constant drugs
MAX_DRUGS       <- Inf    # Inf = model all qualifying drugs; set to e.g. 50 to test

cat(sprintf("  Model:     Elastic Net (alpha = %.1f)\n", ALPHA))
cat(sprintf("  CV folds:  %d\n", N_FOLDS))
cat(sprintf("  Drug filter: SD(AUC) >= %.2f, n_cells >= %d\n\n",
            MIN_SD_AUC, MIN_SAMPLES_PAN))


# ---- 3. Select drugs to model ------------------------------------------------
# Compute SD and coverage per drug, then filter.
# We also left-join drug names/MOA here so they're available in all outputs.

drug_stats <- tibble(
  broad_id   = colnames(auc),
  n_measured = colSums(!is.na(auc)),
  sd_auc     = apply(auc, 2, sd,      na.rm = TRUE),
  mean_auc   = colMeans(auc,          na.rm = TRUE)
) |>
  left_join(drug_info |> select(broad_id, name, moa), by = "broad_id")

drugs_to_model <- drug_stats |>
  filter(n_measured >= MIN_SAMPLES_PAN, sd_auc >= MIN_SD_AUC) |>
  arrange(desc(sd_auc)) |>
  pull(broad_id)

# Apply MAX_DRUGS cap (useful for test runs)
if (is.finite(MAX_DRUGS)) drugs_to_model <- drugs_to_model[1:min(MAX_DRUGS, length(drugs_to_model))]

cat(sprintf("Drugs passing filter: %d of %d total\n", length(drugs_to_model), ncol(auc)))
if (is.finite(MAX_DRUGS)) cat(sprintf("  (capped at MAX_DRUGS = %d for this run)\n", MAX_DRUGS))
cat("\n")


# ---- 4. Helper: fit elastic net for one drug ---------------------------------
#
# Returns a list with:
#   cv_r2       cross-validated R² (1 - CV_MSE / Var(y))
#   cv_rmse     sqrt of mean CV MSE
#   cv_pearson  Pearson r between observed and CV-predicted AUC
#   n_samples   number of cell lines used (non-NA)
#   n_features  number of non-zero gene coefficients selected
#   top_genes   data.frame of selected genes + coefficients, sorted by |coef|
#
# Note: keep=TRUE stores per-fold predictions (fit.preval), needed for Pearson r.

fit_elastic_net <- function(X, y, n_folds = 10, alpha = 0.5) {

  # Drop cell lines with NA outcome
  valid <- !is.na(y)
  X_use <- X[valid, , drop = FALSE]
  y_use <- y[valid]
  n     <- length(y_use)

  # With very small lineages, fall back to leave-one-out CV
  n_folds_use <- min(n_folds, n)

  # Fit cross-validated elastic net
  # standardize = TRUE: glmnet centers and scales each predictor internally
  # keep = TRUE:        stores per-fold predictions for Pearson r calculation
  cv_fit <- cv.glmnet(
    x            = X_use,
    y            = y_use,
    alpha        = alpha,
    nfolds       = n_folds_use,
    standardize  = TRUE,
    type.measure = "mse",
    keep         = TRUE
  )

  # --- Performance at lambda.min (best CV MSE) ---
  best_lambda <- cv_fit$lambda.min
  idx         <- which(cv_fit$lambda == best_lambda)

  cv_mse   <- cv_fit$cvm[idx]
  cv_rmse  <- sqrt(cv_mse)

  # R² analogue: how much variance do the CV predictions explain?
  # Floored at 0 — a negative R² means the model is worse than the mean
  cv_r2 <- max(0, 1 - cv_mse / var(y_use))

  # Pearson r from per-fold predictions (only available if keep=TRUE)
  pred_cv    <- cv_fit$fit.preval[, idx]
  cv_pearson <- tryCatch(
    cor(y_use, pred_cv, method = "pearson"),
    error = function(e) NA_real_
  )

  # --- Non-zero coefficients (selected features) ---
  coefs   <- coef(cv_fit, s = "lambda.min")
  coef_df <- as.data.frame(as.matrix(coefs)) |>
    setNames("coefficient") |>
    rownames_to_column("feature") |>
    filter(feature != "(Intercept)", coefficient != 0) |>
    arrange(desc(abs(coefficient)))

  list(
    cv_r2       = cv_r2,
    cv_rmse     = cv_rmse,
    cv_pearson  = cv_pearson,
    best_lambda = best_lambda,
    n_samples   = n,
    n_features  = nrow(coef_df),
    top_genes   = coef_df
  )
}


# ---- 5. Pan-cancer models ----------------------------------------------------
# Feature matrix: 2000 expression genes + 4 cancer lineage dummy variables.
# The lineage dummies allow the model to account for baseline cancer-type
# differences in AUC, so that the gene coefficients reflect drug-specific
# associations rather than just tissue-of-origin effects.

cat("=== Part 1: Pan-cancer models ===\n")

# Align cell_info rows to match expression matrix row order
cell_ordered <- cell_info |>
  filter(ModelID %in% rownames(expr)) |>
  arrange(match(ModelID, rownames(expr)))

# One-hot encode lineage: 4 binary columns (OncotreeLineageBowel, ...Breast, etc.)
lineage_mat    <- model.matrix(~ OncotreeLineage - 1, data = cell_ordered)
rownames(lineage_mat) <- cell_ordered$ModelID
colnames(lineage_mat) <- gsub("OncotreeLineage", "lineage_", colnames(lineage_mat))

# Bind expression + lineage dummies into one feature matrix
X_pan <- cbind(expr, lineage_mat)
cat(sprintf("  Feature matrix: %d cell lines × %d features (%d genes + %d lineage dummies)\n\n",
            nrow(X_pan), ncol(X_pan), ncol(expr), ncol(lineage_mat)))

cat(sprintf("  Fitting models for %d drugs...\n", length(drugs_to_model)))
cat("  (progress printed every 50 drugs)\n\n")

pan_results <- list()
n_drugs     <- length(drugs_to_model)

for (i in seq_along(drugs_to_model)) {
  drug_id <- drugs_to_model[i]
  y       <- auc[, drug_id]

  if (i %% 50 == 0 || i == n_drugs) {
    cat(sprintf("  %d / %d done\n", i, n_drugs))
  }

  result <- tryCatch(
    fit_elastic_net(X_pan, y, n_folds = N_FOLDS, alpha = ALPHA),
    error = function(e) {
      message(sprintf("  Warning: model failed for %s — %s", drug_id, e$message))
      NULL
    }
  )

  if (!is.null(result)) pan_results[[drug_id]] <- result
}

cat(sprintf("\n  Completed: %d / %d drugs fitted\n\n",
            length(pan_results), n_drugs))


# ---- 6. Per-lineage models ---------------------------------------------------
# Fit within each cancer type using expression features only (no lineage dummy
# needed since all cell lines are the same type).
# Per-lineage models can identify cancer-type-specific predictors that may be
# diluted or obscured in the pan-cancer model.

cat("=== Part 2: Per-lineage models ===\n\n")

LINEAGES        <- c("Lung", "Bowel", "Breast", "Pancreas")
lineage_results <- list()

for (lin in LINEAGES) {

  lin_cells <- cell_ordered |>
    filter(OncotreeLineage == lin) |>
    pull(ModelID)

  n_cells <- length(lin_cells)
  cat(sprintf("  %s: %d cell lines\n", lin, n_cells))

  if (n_cells < MIN_SAMPLES_LIN) {
    cat(sprintf("    Skipping — fewer than %d cell lines\n\n", MIN_SAMPLES_LIN))
    next
  }

  X_lin <- expr[lin_cells, , drop = FALSE]

  # Filter drugs to those with enough non-NA values AND meaningful variance
  # within this lineage specifically
  lin_auc       <- auc[lin_cells, , drop = FALSE]
  lin_drugs     <- tibble(
    broad_id   = colnames(lin_auc),
    n_measured = colSums(!is.na(lin_auc)),
    sd_auc     = apply(lin_auc, 2, sd, na.rm = TRUE)
  ) |>
    filter(
      n_measured  >= MIN_SAMPLES_LIN,
      sd_auc      >= MIN_SD_AUC,
      broad_id    %in% drugs_to_model   # already passed pan-cancer filter
    ) |>
    pull(broad_id)

  cat(sprintf("    Qualifying drugs: %d\n", length(lin_drugs)))

  # Use LOO-CV automatically if n_cells < N_FOLDS (handled inside fit_elastic_net)
  lin_fits <- list()

  for (drug_id in lin_drugs) {
    y <- auc[lin_cells, drug_id]
    result <- tryCatch(
      fit_elastic_net(X_lin, y, n_folds = N_FOLDS, alpha = ALPHA),
      error = function(e) NULL
    )
    if (!is.null(result)) lin_fits[[drug_id]] <- result
  }

  lineage_results[[lin]] <- lin_fits
  cat(sprintf("    Fitted: %d drugs\n\n", length(lin_fits)))
}


# ---- 7. Compile performance tables -------------------------------------------

cat("Compiling performance tables...\n")

# Pan-cancer
pan_perf <- map_dfr(names(pan_results), function(drug_id) {
  r <- pan_results[[drug_id]]
  tibble(
    broad_id    = drug_id,
    model_type  = "pan_cancer",
    lineage     = "all",
    cv_r2       = r$cv_r2,
    cv_rmse     = r$cv_rmse,
    cv_pearson  = r$cv_pearson,
    n_samples   = r$n_samples,
    n_features  = r$n_features,
    best_lambda = r$best_lambda
  )
}) |>
  left_join(drug_info |> select(broad_id, name, moa), by = "broad_id")

# Per-lineage
lin_perf <- map_dfr(names(lineage_results), function(lin) {
  map_dfr(names(lineage_results[[lin]]), function(drug_id) {
    r <- lineage_results[[lin]][[drug_id]]
    tibble(
      broad_id    = drug_id,
      model_type  = "per_lineage",
      lineage     = lin,
      cv_r2       = r$cv_r2,
      cv_rmse     = r$cv_rmse,
      cv_pearson  = r$cv_pearson,
      n_samples   = r$n_samples,
      n_features  = r$n_features,
      best_lambda = r$best_lambda
    )
  })
}) |>
  left_join(drug_info |> select(broad_id, name, moa), by = "broad_id")

all_perf <- bind_rows(pan_perf, lin_perf)

write_csv(all_perf, file.path(OUTPUTS_DIR, "tables", "04_model_performance.csv"))
cat(sprintf("  Saved: outputs/tables/04_model_performance.csv (%d rows)\n", nrow(all_perf)))

# Feature importance: pan-cancer non-zero gene coefficients
pan_features <- map_dfr(names(pan_results), function(drug_id) {
  pan_results[[drug_id]]$top_genes |>
    # Exclude the 4 lineage dummy features — gene features only
    filter(!str_starts(feature, "lineage_")) |>
    mutate(broad_id = drug_id)
}) |>
  left_join(drug_info |> select(broad_id, name, moa), by = "broad_id") |>
  rename(gene = feature, drug_name = name) |>
  select(broad_id, drug_name, moa, gene, coefficient)

write_csv(pan_features,
          file.path(OUTPUTS_DIR, "tables", "04_feature_importance.csv"))
cat(sprintf("  Saved: outputs/tables/04_feature_importance.csv (%d gene-drug pairs)\n\n",
            nrow(pan_features)))


# ---- 8. Performance summary plots --------------------------------------------

cat("Generating plots...\n")

# Lineage labels for facet titles
lineage_labels <- c(
  all      = "Pan-cancer (all)",
  Lung     = "Lung",
  Bowel    = "Colorectal",
  Breast   = "Breast",
  Pancreas = "Pancreas"
)

plot_perf <- all_perf |>
  mutate(lineage_label = lineage_labels[lineage])

# R² histogram faceted by model type / lineage
p_r2 <- ggplot(plot_perf, aes(x = cv_r2, fill = lineage)) +
  geom_histogram(bins = 35, alpha = 0.85, color = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0.1, linetype = "dashed",
             color = "gray30", linewidth = 0.7) +
  facet_wrap(~ lineage_label, ncol = 2, scales = "free_y") +
  scale_fill_manual(
    values = c(all = "gray50", Lung = "#E41A1C", Bowel = "#377EB8",
               Breast = "#4DAF4A", Pancreas = "#FF7F00"),
    guide  = "none"
  ) +
  labs(
    title    = "Cross-validated R² distribution per drug",
    subtitle = "Dashed line at R² = 0.10 — drugs to the right have real predictive signal",
    x = "CV R²",
    y = "Number of drugs"
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(OUTPUTS_DIR, "figures", "04_r2_distribution.png"),
       p_r2, width = 10, height = 8, dpi = 150)
cat("  Saved: outputs/figures/04_r2_distribution.png\n")

# Top 30 most predictable drugs (pan-cancer)
top30 <- pan_perf |>
  filter(cv_r2 > 0) |>
  arrange(desc(cv_r2)) |>
  slice_head(n = 30) |>
  mutate(label = coalesce(name, broad_id))

p_top <- ggplot(top30, aes(x = cv_r2, y = reorder(label, cv_r2))) +
  geom_col(fill = "steelblue", alpha = 0.85) +
  geom_text(aes(label = sprintf("%.2f", cv_r2)),
            hjust = -0.15, size = 3.2, color = "gray20") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(
    title    = "Top 30 most predictable drugs — pan-cancer elastic net",
    subtitle = sprintf("Ranked by CV R² | alpha = %.1f (elastic net) | %d-fold CV",
                       ALPHA, N_FOLDS),
    x = "Cross-validated R²",
    y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(axis.text.y = element_text(size = 9))

ggsave(file.path(OUTPUTS_DIR, "figures", "04_top_drugs_pan_cancer.png"),
       p_top, width = 9, height = 8, dpi = 150)
cat("  Saved: outputs/figures/04_top_drugs_pan_cancer.png\n\n")


# ---- 9. Save model objects ---------------------------------------------------

cat("Saving model objects...\n")
saveRDS(pan_results,     file.path(OUTPUTS_DIR, "rds", "04_pan_cancer_models.rds"))
saveRDS(lineage_results, file.path(OUTPUTS_DIR, "rds", "04_lineage_models.rds"))
cat("  Saved: outputs/rds/04_pan_cancer_models.rds\n")
cat("  Saved: outputs/rds/04_lineage_models.rds\n\n")


# ---- 10. Summary -------------------------------------------------------------

cat("=== Modeling Summary ===\n\n")

cat("Pan-cancer:\n")
cat(sprintf("  Drugs modeled:           %d\n",   nrow(pan_perf)))
cat(sprintf("  Drugs with R² >= 0.10:   %d\n",   sum(pan_perf$cv_r2 >= 0.10, na.rm = TRUE)))
cat(sprintf("  Drugs with R² >= 0.20:   %d\n",   sum(pan_perf$cv_r2 >= 0.20, na.rm = TRUE)))
cat(sprintf("  Median CV R²:            %.3f\n",  median(pan_perf$cv_r2, na.rm = TRUE)))
cat(sprintf("  Median genes selected:   %.0f\n\n", median(pan_perf$n_features, na.rm = TRUE)))

cat("Per-lineage:\n")
lin_summary <- lin_perf |>
  group_by(lineage) |>
  summarise(
    n_drugs       = n(),
    n_r2_gte_0.10 = sum(cv_r2 >= 0.10, na.rm = TRUE),
    median_r2     = round(median(cv_r2, na.rm = TRUE), 3),
    .groups       = "drop"
  )
print(as.data.frame(lin_summary))

cat("\n=== Script 04 complete. ===\n")
cat("Next: run R/05_interpretation.R\n")
