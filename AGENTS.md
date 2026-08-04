# AGENTS.md

## Cursor Cloud specific instructions

### What this project is
An offline **R analysis pipeline** (BIOL 716 course project) that predicts drug
sensitivity from cancer cell-line gene expression using CCLE/DepMap + PRISM data.
There is **no web server, API, database, or long-running service** — "running the
app" means executing the R scripts in `pharmacogenomics-ccle-prism/R/` in order and
producing artifacts under `pharmacogenomics-ccle-prism/outputs/{rds,tables,figures}`.

### Environment (already provisioned by the update script / snapshot)
- R 4.3.x with packages: `data.table`, `tidyverse`, `matrixStats`, `pheatmap`,
  `RColorBrewer`, `glmnet`, `umap`, `msigdbr`. The scripts also self-install any
  missing package via `install.packages()`, so a fresh package is picked up on the
  next `Rscript` run without extra steps.
- Package binaries come from Ubuntu `r-cran-*` debs where available; `umap` and
  `msigdbr` are built from source (CRAN + `https://igordot.r-universe.dev`).
  Note: Posit Public Package Manager (`packages.posit.co`) is **not reachable** from
  this environment — use `https://cloud.r-project.org` for CRAN.

### How to run the pipeline
Always run from the `pharmacogenomics-ccle-prism/` directory (scripts use relative
paths like `outputs/...` and `../data`):

```bash
cd pharmacogenomics-ccle-prism
Rscript R/02_preprocessing.R
Rscript R/03_eda.R
Rscript R/04_modeling.R
Rscript R/05_interpretation.R
```

Per-script inputs/outputs are documented in each script header.

### Non-obvious caveats
- **Script 01 needs raw data that is not in the repo.** `R/01_load_and_merge.R`
  reads ~800 MB of DepMap/PRISM CSVs from `../data/` (i.e. `/workspace/data/`),
  which is `.gitignore`d and absent. Normal flow starts from the **committed**
  `outputs/rds/01_merged_data.rds` and runs scripts **02 → 05**. Only run 01 if you
  first download the five raw CSVs into `/workspace/data/`.
- **Script 04 is the long step (~7 min).** It fits ~871 pan-cancer + per-lineage
  elastic-net models. For a quick smoke test, temporarily set `MAX_DRUGS` (e.g. `50`)
  near the top of `R/04_modeling.R` — this knob exists specifically for test runs.
- **Script 05 downloads MSigDB data on first use.** `msigdbr()` fetches and caches
  the HALLMARK gene sets (under the R user cache dir) on first call; subsequent runs
  are offline/instant. It is normal for script 05 to report "No significant HALLMARK
  pathways at FDR < 0.05" and skip `05_hallmark_enrichment.png` — that is data-driven,
  not a failure.
- **Benign warning:** `R/03_eda.R` emits `mbcsToSbcs` "conversion failure" warnings
  for the em-dash in the `pheatmap` title of `03_auc_heatmap_top_drugs.png`. It is
  cosmetic (dash renders as a dot); all `ggplot` figures render em-dashes correctly.
- Running scripts 02–05 **overwrites the committed** `outputs/` artifacts. Regenerated
  figures/tables may differ trivially; `git checkout -- pharmacogenomics-ccle-prism/outputs`
  restores the originals if you only meant to verify the pipeline.

### Lint / test / build
There is **no** lint config, automated test suite, or build system in this repo.
Validation is inline (`stopifnot()` and sanity `cat()` prints inside the scripts).
