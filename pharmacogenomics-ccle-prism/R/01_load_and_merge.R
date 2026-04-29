# =============================================================================
# Script:  01_load_and_merge.R
# Author:  Thomas Rucinski
# Course:  BIOL 716 — Topics in Quantitative Biology and Bioinformatics
# Project: Gene Expression Predictors of Drug Sensitivity in Cancer Cell Lines
#
# Purpose:
#   Load all 5 raw datasets from DepMap + PRISM, filter to the 4 target cancer
#   lineages, align cell line IDs across expression and drug sensitivity data,
#   and save a single merged list object for all downstream scripts.
#
# Inputs (../data/):
#   Model.csv                                                  cell line metadata
#   OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv         RNA-seq expression
#   secondary-screen-dose-response-curve-parameters.csv        PRISM DRC + AUC
#   secondary-screen-replicate-collapsed-treatment-info.csv    drug metadata
#   secondary-screen-cell-line-info.csv                        PRISM cell line IDs
#
# Output:
#   outputs/rds/01_merged_data.rds      -- main merged object (see structure below)
#   outputs/tables/01_cell_summary.csv  -- cell line counts per cancer type
#
# Merged object structure ($-accessible list):
#   $expr       matrix [cell lines × genes]   log2(TPM+1) values
#   $auc        matrix [cell lines × drugs]   AUC from PRISM secondary screen
#   $cell_info  data.frame  cell line metadata (cancer type, subtype, etc.)
#   $drug_info  data.frame  drug metadata (name, MOA, target, clinical phase)
# =============================================================================


# ---- 0. Libraries ------------------------------------------------------------

# data.table::fread() is dramatically faster than read.csv() for large files.
# The expression file is ~543MB and the DRC file is ~252MB, fread is optimal here.
if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
if (!requireNamespace("tidyverse",  quietly = TRUE)) install.packages("tidyverse")

library(data.table)   # fread
library(tidyverse)    # dplyr, tidyr, readr, ggplot2


# ---- 1. Configuration --------------------------------------------------------

# Path is main project directory
DATA_DIR    <- file.path("..", "data")
OUTPUTS_DIR <- "outputs"

# Our 4 target cancer lineages from DepMap's Oncotree classification, 
# 'OncotreeLineage' column in Model.csv
TARGET_LINEAGES <- c("Lung", "Bowel", "Breast", "Pancreas")

# Human-readable names for output labels
LINEAGE_LABELS <- c(
  Lung     = "Lung",
  Bowel    = "Colorectal",
  Breast   = "Breast",
  Pancreas = "Pancreas"
)

cat("=== Running script 01_load_and_merge.R ===\n\n")


# ---- 2. Cell line metadata (Model.csv) ---------------------------------------
# This is the master cell line list. We use it to:
#   (a) identify which cell lines belong to our 4 lineages
#   (b) exclude non-cancerous cell lines within those lineages
#   (c) restrict to Cell Line models only (exclude Organoids)
# Merge cancer type annotations for all downstream labeling.

cat("Step 1: Loading cell line metadata (Model.csv):\n")

model_raw <- read_csv(
  file.path(DATA_DIR, "Model.csv"),
  show_col_types = FALSE,
  
  # Set "StagingSystem" column output string instead of bool, prevent warning
  col_types = cols(StagingSystem = col_character())
)
cat(sprintf("  Loaded %d cell lines, %d metadata columns\n",
            nrow(model_raw), ncol(model_raw)))

cell_info <- model_raw |>
  filter(
    OncotreeLineage      %in% TARGET_LINEAGES,   # keep only our 4 lineages
    OncotreePrimaryDisease != "Non-Cancerous",    # drop non-malignant cell lines
    ModelType            == "Cell Line"           # exclude Organoid models
  ) |>
  select(
    ModelID,                 # primary cell line ID (= depmap_id in PRISM files)
    CellLineName,            # human-readable name (i.e. "MCF7")
    OncotreeLineage,         # broad lineage (Lung / Bowel / Breast / Pancreas)
    OncotreePrimaryDisease,  # disease classification
    OncotreeSubtype,         # more granular subtype
    Sex, Age,
    CCLEName                 # CCLE identifier (used as rownames in some DepMap files)
  )

cat(sprintf("  After filtering: %d cancer cell lines\n\n", nrow(cell_info)))
cat("  Cell lines per lineage:\n")
print(table(cell_info$OncotreeLineage))
cat("\n")


# ---- 3. Gene expression matrix -----------------------------------------------
# The expression file is large (~543MB, 1754 rows × 19,221 columns).
# Columns: [unnamed index] | SequencingID | ModelID | IsDefaultEntryForModel |
#          ModelConditionID | IsDefaultEntryForMC | <gene1> | <gene2> | ...
#
# A few cell lines have multiple sequencing entries (replicate conditions).
# We keep only rows where IsDefaultEntryForModel == "Yes" — one row per cell line.
# Gene names are formatted as "SYMBOL (ENTREZID)", i.e. "TSPAN6 (7105)".

cat("Step 2: Loading expression matrix (large file, please wait ~30s)...\n")

expr_raw <- fread(file.path(DATA_DIR,
                            "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv"))
cat(sprintf("  Loaded %d rows × %d columns\n", nrow(expr_raw), ncol(expr_raw)))

# Column names from fread: the unnamed first column becomes "V1"
META_COLS <- c("V1", "SequencingID", "ModelID",
               "IsDefaultEntryForModel", "ModelConditionID", "IsDefaultEntryForMC")
GENE_COLS <- setdiff(names(expr_raw), META_COLS)

# Filter: keep default entry for each cell line + only our cancer types
expr_filtered <- expr_raw[
  IsDefaultEntryForModel == "Yes" & ModelID %in% cell_info$ModelID
]
cat(sprintf("  After filtering to cancer lineages + default entries: %d cell lines\n",
            nrow(expr_filtered)))

# Convert to numeric matrix with ModelID as rownames
# as.matrix() on a data.table extracts only the specified columns
expr_matrix <- as.matrix(expr_filtered[, ..GENE_COLS])
rownames(expr_matrix) <- expr_filtered$ModelID

cat(sprintf("  Expression matrix dimensions: %d cell lines × %d genes\n\n",
            nrow(expr_matrix), ncol(expr_matrix)))

# Free the raw object to recover RAM before loading the next big file
rm(expr_raw)
gc()


# ---- 4. PRISM drug sensitivity (AUC) ----------------------------------------
# The DRC parameters file gives fitted curve metrics per cell line per drug.
# Key column: "auc" — Area Under the dose-response Curve (0 to 1+).
#   Higher AUC → cell line is more RESISTANT (drug had little effect)
#   Lower AUC  → cell line is more SENSITIVE  (drug strongly inhibited growth)
#
# The file is in long format: one row = one cell line × one drug combination.
# We extract AUC and pivot it to a wide matrix: rows = cell lines, cols = drugs.
# Drugs are identified by their broad_id (a stable Broad Institute compound ID).

cat("Step 3: Loading PRISM dose-response parameters:\n")

drc_raw <- fread(file.path(DATA_DIR,
                           "secondary-screen-dose-response-curve-parameters.csv"))
cat(sprintf("  Loaded %d rows × %d columns\n", nrow(drc_raw), ncol(drc_raw)))
cat(sprintf("  Unique cell lines in PRISM: %d | Unique drugs: %d\n",
            drc_raw[, uniqueN(depmap_id)],
            drc_raw[, uniqueN(broad_id)]))

# Filter to our cancer cell lines
drc_filtered <- drc_raw[depmap_id %in% cell_info$ModelID]
cat(sprintf("  After filtering to cancer lineages: %d rows (%d cell lines)\n",
            nrow(drc_filtered),
            drc_filtered[, uniqueN(depmap_id)]))

# Pivot: long → wide AUC matrix
# If a cell line has multiple measurements for the same drug (rare), take the mean
cat("  Pivoting to AUC matrix:\n")
auc_wide <- drc_filtered[, .(auc = mean(auc, na.rm = TRUE)),
                          by = .(depmap_id, broad_id)]
auc_dt   <- dcast(auc_wide, depmap_id ~ broad_id, value.var = "auc")

# Convert to matrix with cell line IDs as rownames
auc_ids    <- auc_dt$depmap_id
auc_matrix <- as.matrix(auc_dt[, -"depmap_id"])
rownames(auc_matrix) <- auc_ids

cat(sprintf("  AUC matrix dimensions: %d cell lines × %d drugs\n\n",
            nrow(auc_matrix), ncol(auc_matrix)))

rm(drc_raw, drc_filtered, auc_wide, auc_dt)
gc()


# ---- 5. Drug metadata --------------------------------------------------------
# One row per unique drug. We'll use this for:
#   - Human-readable drug names
#   - Mechanism of Action (MOA) groupings in the interpretation step
#   - Clinical phase (Launched, Phase 1-3, etc.)

cat("Step 4: Loading drug metadata:\n")

drug_info_raw <- fread(file.path(DATA_DIR,
  "secondary-screen-replicate-collapsed-treatment-info.csv"))

# The treatment file has one row per dose per drug (multiple concentrations).
# Collapse to one row per broad_id.
drug_info <- drug_info_raw |>
  select(broad_id = column_name,   # column_name includes dose suffix
         name, moa, target, disease.area, indication, phase) |>
  # Extract the base broad_id (everything before the first "::")
  mutate(broad_id = str_extract(broad_id, "^[^:]+")) |>
  distinct(broad_id, .keep_all = TRUE) |>
  filter(broad_id %in% colnames(auc_matrix))   # keep only drugs in our AUC matrix

cat(sprintf("  Drug metadata: %d unique drugs with MOA/target annotations\n\n",
            nrow(drug_info)))

rm(drug_info_raw)


# ---- 6. Align cell lines across expression and PRISM -------------------------
# Not every cell line with expression data has PRISM drug sensitivity data
# and vice versa. We keep only cell lines present in BOTH datasets.
# This intersection defines our final working cohort.

cat("Step 5: Aligning cell line IDs across expression and PRISM:\n")

expr_ids   <- rownames(expr_matrix)
auc_ids    <- rownames(auc_matrix)
common_ids <- intersect(expr_ids, auc_ids)

cat(sprintf("  Cell lines with expression data: %d\n", length(expr_ids)))
cat(sprintf("  Cell lines with PRISM AUC data:  %d\n", length(auc_ids)))
cat(sprintf("  Intersection (final cohort):      %d\n\n", length(common_ids)))

# Subset both matrices to the common cell lines (same order for safety)
expr_final <- expr_matrix[common_ids, ]
auc_final  <- auc_matrix[common_ids, ]

# Subset metadata to the final cohort
cell_final <- cell_info |>
  filter(ModelID %in% common_ids)

# Report final counts per cancer type
cat("  Final cell line counts per lineage:\n")
lineage_counts <- cell_final |>
  count(OncotreeLineage) |>
  mutate(label = LINEAGE_LABELS[OncotreeLineage]) |>
  arrange(desc(n))
print(lineage_counts)
cat("\n")


# ---- 7. Quick sanity checks --------------------------------------------------
# Before saving, verifies that cell line IDs are consistent across all 3 objects.
# These stopifnot() calls will throw an error if something is misaligned 

stopifnot(
  "Row names of expr_final must match common_ids" =
    all(rownames(expr_final) == common_ids),
  "Row names of auc_final must match common_ids"  =
    all(rownames(auc_final) == common_ids),
  "cell_final ModelIDs must all be in common_ids" =
    all(cell_final$ModelID %in% common_ids)
)

# Check for any all-NA rows or columns (if so, possible join problem)
expr_allna <- rowSums(!is.na(expr_final)) == 0
auc_allna  <- rowSums(!is.na(auc_final))  == 0
if (any(expr_allna)) warning(sprintf("%d cell lines have all-NA expression", sum(expr_allna)))
if (any(auc_allna))  warning(sprintf("%d cell lines have all-NA AUC values",  sum(auc_allna)))

cat("  Sanity checks passed.\n\n")


# ---- 8. Save outputs ---------------------------------------------------------

cat("Step 6: Saving outputs:\n")

# Main merged object — a named list for easy $-access in later scripts
merged_data <- list(
  expr      = expr_final,    # matrix: cell lines × genes (log2 TPM+1)
  auc       = auc_final,     # matrix: cell lines × drugs (AUC)
  cell_info = cell_final,    # data.frame: cell line metadata
  drug_info = drug_info      # data.frame: drug metadata
)

rds_path <- file.path(OUTPUTS_DIR, "rds", "01_merged_data.rds")
saveRDS(merged_data, rds_path)
cat(sprintf("  Saved: %s\n", rds_path))

# Summary table of cell line counts
summary_path <- file.path(OUTPUTS_DIR, "tables", "01_cell_summary.csv")
write_csv(cell_final |>
            count(OncotreeLineage, OncotreePrimaryDisease) |>
            mutate(Lineage_Label = LINEAGE_LABELS[OncotreeLineage]),
          summary_path)
cat(sprintf("  Saved: %s\n", summary_path))

cat("\n=== 01_load_and_merge.R complete. ===\n")
cat(sprintf("Final cohort: %d cell lines × %d genes × %d drugs\n",
            nrow(expr_final), ncol(expr_final), ncol(auc_final)))
cat("Next: run R/02_preprocessing.R\n")
