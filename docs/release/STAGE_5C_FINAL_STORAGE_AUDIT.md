# CARTAtlas — Stage 5C Final Storage Audit & Figure Traceability Reconciliation

**Branch:** `release/r1` (base HEAD `82570d74d690c8f9baf6c605184b6f29c0eaa3d7`, uncommitted) | **Date:** `2026-12-10`  
**Stage 5 Closure Verdict:** **`READY_TO_CLOSE_STAGE_5`** (awaiting owner approval before Stage 6)

---

## 1. Complete `data/raw/` Source File Audit (`66` Files Audited)

Every single file present under `data/raw/` at Stage 5C start (`48` manifest-registered files + `1` unregistered `GSE130116_RAW.tar` + `17` approved RefSeq FASTA/`ncbi_metadata.csv` files) is inventoried with SHA-256 digests, URLs, licenses, execution/regeneration dependencies, and statuses in [`docs/release/stage5c_raw_source_inventory.csv`](stage5c_raw_source_inventory.csv):

| Recommendation Status | Files | Total Size | Disposition in Stage 5C |
|---|---:|---:|---|
| **`KEEP_LOCAL_REQUIRED`** | `27` | `1,088,313 B` (`1.09 MB`) | Retained locally: `17` approved primary/secondary RefSeq FASTAs & `ncbi_metadata.csv` (`data/raw/*.fasta`, `45 KB`) required by `src/genoqc.py`/`src/antigen_escape.py`/`src/generate_report.py`, plus `10` reference CSV/GZ files (`data/raw/reference/*`, `1.04 MB`) required by Phase 6 safety, Phase 7 `82,593` audit, and offline tests. |
| **`KEEP_UNIQUE_OR_RESTRICTED`** | `2` | `651,888 B` (`0.65 MB`) | Retained locally: `data/raw/reference/phase7_alphagenome_input_variants.csv.gz` & `phase7_alphagenome_avi_variant_scores.csv.gz` (API-scored under AlphaGenome Research-Only ToS so Phase 7 reproduces without API quota). |
| **`DELETE_OUT_OF_SCOPE`** | `2` | `66,429,733 B` (`66.43 MB`) | **Deleted locally:** Excluded `CD19`-depleted `GSE184031` archive (`GSE184031_RAW.tar` & `series_matrix.txt.gz`); URL, license, and SHA-256 preserved in `config/dataset_manifest.yaml` and `stage5c_deleted_files_log.csv`. |
| **`DELETE_PUBLICLY_RECOVERABLE`** | `35` | `2,554,291,976 B` (`2.55 GB`) | **Deleted locally:** Upstream raw GEO/CELLxGENE/heiDATA archives & matrices (`GSE130116` `1.19 GB`, `bcell_reference` Jardine+King `384.6 MB`, `GSE303064` `355.9 MB`, `GSE132509` `205.5 MB`, `ROIDER_2020_HEIDATA` `135.5 MB`, `GSE153697` `109.1 MB`, `GSE153358` `80.6 MB`, `GSE182434` `58.9 MB`, `GSE32018` `36.1 MB`); URLs, terms, and SHA-256s preserved for full public re-download. |

Every deleted file (`37` files = `2,620,721,709 B` / `2.621 GB` / `2.441 GiB`) and resulting empty raw subdirectories removed cleanly (`data/raw/GSE*/`, `data/raw/ROIDER_2020_HEIDATA/`, `data/raw/bcell_reference/`) are logged in [`docs/release/stage5c_deleted_files_log.csv`](stage5c_deleted_files_log.csv).

---

## 2. Storage Verification & Largest Remaining Files

| Checkpoint | Project Disk Footprint (`du -sk .` / `du -sh .`) | Net Change vs. Preceding Stage |
|---|---:|---|
| Pre-Stage 5B baseline | `17,586,932 KB` (`17G`) | Baseline |
| Post-Stage 5B / Pre-Stage 5C | `5,146,368 KB` (`4.9G`) | `-12,440,564 KB` (`-11.86 GiB`) |
| **Post-Stage 5C final (`du -sk .` / `du -sh .`)** | **`2,569,588 KB` (`2.5G`)** | **`-2,576,780 KB` (`-2.46 GiB` in Stage 5C; `-14.32 GiB` / `-85.4%` cumulative across 5B+5C)** |

**Largest Remaining Files (`>= 500 KB`, excluding `.git`):**

| Remaining File | Exact Size | Required Because |
|---|---:|---|
| `data/processed/gse182434_lbcl_reconstructed.h5ad` | `837.91 MB` (`837,909,840 B`) | Required by `src/development_atlas.py::generate_phase6_bcell_development_outputs()` (Tonsil `T2` normal control). |
| `data/processed/gse130116_rr_ball_bcells_reconstructed.h5ad` | `745.95 MB` (`745,950,959 B`) | Required by `src/statistics.py` & `src/coexpression.py` (R/R B-ALL paired `PyDESeq2` & detection). |
| `data/processed/king2021_tonsil_bcells_reconstructed.h5ad` | `686.95 MB` (`686,951,824 B`) | Required by `src/development_atlas.py` (pediatric tonsil RNA stratified `Total` vs `MBC_enriched`). |
| `data/processed/gse182434_lbcl_malignant_bcells_reconstructed.h5ad` | `184.94 MB` (`184,943,860 B`) | Required by `src/statistics.py` & `src/coexpression.py` (DLBCL malignant B-cell analysis). |
| `data/processed/jardine2021_fetal_bm_blineage_reconstructed.h5ad` | `127.14 MB` (`127,136,375 B`) | Required by `src/development_atlas.py` (fetal BM RNA + `CD19`/`CD20`/`CD22` CITE-seq ADT). |
| `data/processed/gse32018_mcl_bulk_reconstructed.h5ad` | `7.92 MB` (`7,916,432 B`) | Required by `src/statistics.py` (MCL Agilent `log2` ratio Smyth empirical Bayes). |
| `results/figures/phase8_04_bcell_development_atlas.png` | `1.56 MB` (`1,557,917 B`) | Retained final PNG figure (Git-tracked). |
| `results/figures/phase8_07_target_coexpression_combinations.png` | `1.20 MB` (`1,196,972 B`) | Retained final PNG figure (Git-tracked). |
| `results/figures/phase8_09_normal_tissue_safety.png` | `0.71 MB` (`708,918 B`) | Retained final PNG figure (Git-tracked). |
| `data/raw/reference/phase7_alphagenome_avi_variant_scores.csv.gz` | `0.59 MB` (`591,046 B`) | Retained unique AlphaGenome API-scored variant dataset (`KEEP_UNIQUE_OR_RESTRICTED`). |
| `results/figures/stage4_01_complementary_primary_cohorts.png` | `0.52 MB` (`519,381 B`) | Retained final PNG figure. |

---

## 3. Resolution of `GSE153697` Discrepancy in `stage4_01` Inventories

Inspection of `src/visualize.py::generate_stage4_complementary_figures` (`L2144-2257`) and `results/figures/stage4_01_complementary_primary_cohorts.png` verified:

- **Plotted Panels (`3` datasets only):**
  - `Panel A`: `GSE153358` B-ALL RNA detection (`stage4_gse153358_ball_rna_adt_summary.csv`).
  - `Panel B`: `GSE153358` B-ALL CITE-seq ADT normalized signal (`stage4_gse153358_ball_rna_adt_summary.csv`).
  - `Panel C`: `GSE303064` MCL unsorted whole-sample scRNA-seq patient means (`Primary n=8`, `Relapse n=7`; `stage4_gse303064_mcl_primary_targets_summary.csv`).
  - `Panel D`: `ROIDER_2020_HEIDATA` unsorted nodal `DLBCL1–3` vs `rLN1–3` (`stage4_roider2020_dlbcl_rln_summary.csv`).
- **`GSE153697` Role:** `GSE153697` is **NOT plotted in any panel**; it is cited solely in the bottom exclusion footnote (`GSE153697 T2-CD19neg CD19 RNA=46.5%`) as an excluded `n=1` post-CAR-T case study.
- **Inventory Reconciliation Applied (No PNG Regenerated):** Removed `GSE153697` and `stage4_gse153697_post_cart_case_summary.csv` from `stage4_01`'s plotted dataset/CSV lists across [`docs/release/figure_inventory.csv`](figure_inventory.csv), [`docs/release/final_retained_figures.csv`](final_retained_figures.csv), [`docs/release/stage4_figure_traceability_manifest.csv`](stage4_figure_traceability_manifest.csv), [`docs/release/figure_to_data_traceability.csv`](figure_to_data_traceability.csv), and [`docs/release/STAGE_5B_STORAGE_AND_FIGURE_CORRECTION_REPORT.md`](STAGE_5B_STORAGE_AND_FIGURE_CORRECTION_REPORT.md) Section 6, while keeping `results/tables/stage4_gse153697_post_cart_case_summary.csv` intact as a standalone Stage 4 deliverable.

---

## 4. Recheck of Measurement-Aware Figure Compliance

- **`phase8_04_bcell_development_atlas.png`:** Plots strictly `44` measured scRNA-seq strata in Panel A (`0` unsampled `"N/S"` columns) and strictly `3` measured `Jardine_2021_Fetal_BM` CITE-seq ADT stages in Panel B (`0` `"Not meas."` cells).
- **`phase8_09_normal_tissue_safety.png`:** Plots strictly `9` measured GTEx v10 RNA tissues in Panel A1 (`0` `"N/S"` columns) and strictly `49` measured HPA v26.0 IHC tissues in Panel A2 (`0` `"Miss"` columns).
- **All Other 8 Retained PNGs (`phase8_01`–`03`, `05`, `07`, `08`, `stage4_01`, `stage4_02`):** Free of unmeasured placeholders, `0` conflation between RNA and protein/ADT modalities, and valid measured zeros (such as `GSE182434 GCB CD19-CD20-` with `total_cells = 2`) preserved distinctly from missing data.

---

## 5. Offline Test Suite, Validation & Hygiene Results

- **Full Offline Unit Test Suite:** `MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v` -> **`Ran 130 tests in 16.407s` — `OK`** (`0` failures, `0` errors, `0` skipped; `0` failures after deleting all `37` raw archives).
- **Phase 8 & Provenance Checks:**
  - `run_phase8_full_validation()` -> `status: passed` (`csv_validated: 22`, `provenance_validated: 5`, `figures_validated: 8`, `markdown_tables_validated: 14`, `retired_targets_leaked: []`).
  - `validate_provenance_json("results/tables/stage4_complementary_provenance.json")` -> `passed`.
  - `verify_source_file_checksums(strict=False)` -> `verified_count: 12` (all `12` retained `data/raw/reference/*` files pass SHA-256 with `0` mismatches; the `36` manifest-registered missing entries correspond strictly to the `36` intentionally deleted recoverable/out-of-scope raw files whose SHA-256s are preserved in `stage5c_deleted_files_log.csv` + `dataset_manifest.yaml`).
  - `validate_markdown_tables()` -> passed on `STAGE_5C_FINAL_STORAGE_AUDIT.md`, `STAGE_5B_STORAGE_AND_FIGURE_CORRECTION_REPORT.md`, and all Stage 5/5B docs.
- **Git & Hygiene Checks:**
  - Branch: `release/r1` (HEAD `82570d74d690c8f9baf6c605184b6f29c0eaa3d7`; no commits/pushes made).
  - Tracked `.h5ad` files: `0` (`6` active core reconstructed H5ADs retained locally in `data/processed/`).
  - `.pdf` files anywhere in repo: `0`.
  - Retained figures in `results/figures/`: exact `10` PNGs (`0` deleted or missing).
  - Active `CELLXGENE_BONEMARROWMAP` references: `0` (explicitly excluded).
  - Out-of-scope target leakage: `0` across primary outputs.

---

## 6. Stage 5 Closure Readiness

All Stage 5, 5B, and 5C acceptance criteria are satisfied (`17G` -> `2.5G`, `130` offline tests passing, all `10` PNG figures measurement-aware and strictly traceable, zero PDFs, zero tracked H5ADs). The repository is **`READY_TO_CLOSE_STAGE_5`** and awaits owner review to begin Stage 6 (final scientific report integration, optional minor Stage 6 polish, commit, and remote push).
