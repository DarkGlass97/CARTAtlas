# Phase 9B-2C — GSE182434 Source Parity and Metadata Audit

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (read-only source parity and metadata audit; no biological targets added)
**Parity Verdict:** `EXACT_PARITY`
**Dataset Readiness:** `READY_WITH_CONDITIONS`

---

## 1. Repository Snapshot

- **Branch and Commit:** `phase9-release-remediation` at `ed37702ba37fc7f00904662152135a324680b0b7`
- **Git status count (prior to this report):** `100` entries (`git status --porcelain=v1 -uall | wc -l`)
- **Preserved GSE130116 files:** `data/processed/gse130116_rr_ball.h5ad` (`1,373,925,684` bytes) and `data/processed/gse130116_rr_ball_reconstructed.h5ad` (`3,037,686,639` bytes) remain untouched.
- **GSE182434 processed H5ADs on disk:**
  - `data/processed/gse182434_lbcl_malignant_bcells.h5ad` (`84,883,418` bytes)
  - `data/processed/gse182434_lbcl.h5ad` (`373,929,988` bytes)
  - `data/processed/gse182434_lbcl_tme_tcells.h5ad` (`122,705,348` bytes)
  - `data/processed/gse182434_normal_bcell_atlas.h5ad` (`25,051,615` bytes)

---

## 2. Complete Original-Source Inventory (`data/raw/GSE182434/`)

| File Path | Size (Bytes) | SHA-256 Checksum | Format & Dimensions |
| :--- | ---: | :--- | :--- |
| `data/raw/GSE182434/GSE182434_raw_count_matrix.txt.gz` | 58,754,431 | `cb25f5777fcaf7990a3226d16a57733373de80c8ca5915f9ef575fd3ba539c44` | Gzipped TSV (`genes × cells`): `49,632` HGNC symbol rows × `28,416` cell columns; non-negative integer counts (`0` non-integer values in matched subset) |
| `data/raw/GSE182434/GSE182434_cell_annotation.txt.gz` | 178,166 | `150bf7fec6a21d144f27d18e130731a15c12e5202ad604d7086b75d0a2776745` | Gzipped TSV: `28,416` rows × `7` cols (`ID`, `Patient`, `Sample`, `CellType`, `TumorNormal`, `COO`, `Tissue`); `0` missing/duplicate `ID`s |
| `data/raw/GSE182434/GSE182434-GPL20301_series_matrix.txt.gz` | 3,293 | `f3c35f2dff7d7ff8a77a66b7e0ca5aa28c1f4aedf9a3becfe1aa046a701edc82` | GEO Series Matrix: `12` GSMs (`DLBCL007`, `DLBCL111`, `FL1`, `FL2`, `FL3`, `T2`; `*B` & `*NB` paired) |
| `data/raw/GSE182434/GSE182434-GPL24676_series_matrix.txt.gz` | 2,943 | `1e32734af99dc5aeaffd253d6bac2f6cd457405ca6f87d21208f925a80b18e38` | GEO Series Matrix: `4` GSMs (`DLBCL002`, `DLBCL008`; `*B` & `*NB` paired) |

---

## 3. Legacy H5AD Structure (`data/processed/gse182434_lbcl_malignant_bcells.h5ad`)

- **Shape:** `(3353, 49632)` (`cells × genes`).
- **Matrices:**
  - `X`: `csr_matrix` (`float32`), log1p-normalized expression.
  - `layers["counts"]`: `csr_matrix` (`float32`), `11,278,589` non-zero entries, `0` non-integer values, `0` negative values.
  - `raw.X`: `csr_matrix` (`float32`), shape `(3353, 49632)`.
- **`obs` columns (`21`):** `cell_id`, `donor_id`, `sample_id`, `published_cell_type`, `published_tumor_normal`, `published_coo`, `published_tissue`, `gsm_accession`, `geo_platform`, `geo_sample_title`, `geo_diagnosis`, `sex`, `age`, `cohort_id`, `treatment_status`, `condition`, `tissue_origin`, `subtype`, `bcell_stage`, `total_counts`, `n_genes_by_counts`.
- **`var` columns (`1`):** `gene_symbol` (index matches `var_names`).
- **`uns` keys (`4`):** `dataset_accession`, `log1p`, `normalization`, `provenance_note` (no `data_contract` present in legacy file).

---

## 4. Source-to-H5AD Identity Mapping

- **Annotation vs. Raw Matrix header:** Exact 1-to-1 match and identical ordering across all `28,416` cell IDs (`MTX_CELLS_EQ_ANN_CELLS: True`, `SAME_ORDER: True`).
- **Legacy H5AD cells (`3,353`) vs. Source:** All `3,353 / 3,353` unique `obs_names` map unambiguously to source columns (`0` unmatched), in identical relative order (`CELL_ORDER_DIFFERS_FROM_MTX: False`).
- **Legacy H5AD features (`49,632`) vs. Source:** All `49,632 / 49,632` unique `var_names` map 1-to-1 to `GSE182434_raw_count_matrix.txt.gz` rows in exact positional order (`order_same: True`, `0` unmatched).

---

## 5. Full Count-Level Parity Results

Streamed `GSE182434_raw_count_matrix.txt.gz` row-by-row (extracting only the `3,353` matched cell columns per gene) and compared against `layers["counts"]` in `data/processed/gse182434_lbcl_malignant_bcells.h5ad`:

| Metric | Result |
| :--- | ---: |
| Matched cells | `3,353` (`25,063` source cells belong to other subsets/populations) |
| Unmatched H5AD cells | `0` |
| Matched features | `49,632 / 49,632` |
| Missing or unmatched features | `0` |
| Total matrix entries compared | `166,416,096` (`3,353 × 49,632`) |
| Mismatched entries | `0` |
| Maximum absolute difference | `0` |
| Non-integer source values | `0` |

---

## 6. Per-Target Count Parity (`CD19`, `MS4A1`, `CD22`)

| Target Gene | Matched Cells | Source NNZ (`> 0`) | Legacy H5AD NNZ (`> 0`) | Source Total Counts | Legacy H5AD Total Counts | Mismatches | Max Abs Diff |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `CD19` | 3,353 | 2,747 | 2,747 | 9,365 | 9,365 | 0 | 0 |
| `MS4A1` | 3,353 | 3,230 | 3,230 | 53,913 | 53,913 | 0 | 0 |
| `CD22` | 3,353 | 2,134 | 2,134 | 4,912 | 4,912 | 0 | 0 |

---

## 7. Population Reconciliation

All `28,416` cells in the official GEO source (`GSE182434_cell_annotation.txt.gz`) are preserved in `gse182434_lbcl.h5ad` `(28416, 49632)`, whereas `gse182434_lbcl_malignant_bcells.h5ad` retains strictly the `3,353` cells matching `Tissue == "DLBCL" & TumorNormal == "Tumor" & CellType == "B cells"`:

| Source `Tissue` | Source `TumorNormal` | Source Total Cells | In `gse182434_lbcl_malignant_bcells.h5ad` | Disposition / Other Legacy H5ADs |
| :--- | :--- | ---: | ---: | :--- |
| `DLBCL` | `Tumor` (`B cells`) | 3,353 | 3,353 | Retained (`DLBCL002`: 1,568; `DLBCL007`: 827; `DLBCL111`: 496; `DLBCL008`: 462) |
| `DLBCL` | `Tumor` (non-B TME) | 10,932 | 0 | Excluded from malignant B-cell H5AD (`10,004` T/NK in `gse182434_lbcl_tme_tcells.h5ad`) |
| `DLBCL` | `Normal` | 83 | 0 | Excluded from malignant B-cell H5AD (`83` in `gse182434_normal_bcell_atlas.h5ad`) |
| `FL` | `Tumor` + `Normal` | 10,219 | 0 | Excluded (`4,691` Tumor B cells + `5,403` Tumor non-B + `125` Normal; present in `gse182434_lbcl.h5ad`) |
| `Tonsil` | `Normal` | 3,829 | 0 | Excluded (`1,683` B/Plasma cells in `gse182434_normal_bcell_atlas.h5ad`) |

- **Confirmation on FL cells:** Exactly `10,219` `FL` cells exist in the official GEO source (`10,094` Tumor, `125` Normal) and are absent from `gse182434_lbcl_malignant_bcells.h5ad`.

---

## 8. Metadata Completeness & Sorting/Enrichment Limitations

- **Source metadata completeness:** All `28,416` cells have complete `ID`, `Patient`, `Sample`, `CellType`, `TumorNormal`, and `Tissue` annotations; `COO` is populated for `DLBCL` (`ABC`: `12,934`; `GCB`: `1,434`) and `NaN` for `FL`/`Tonsil` (`14,048` cells).
- **Sorting/enrichment bias (critical interpretation boundary):**
  - Both `series_matrix` files and `Sample` suffixes (`*B` = `12,040` cells; `*NB` = `16,376` cells) establish that samples were FACS-sorted into `CD19+/CD20+` (`*B`) and `CD19-/CD20-` (`*NB`) fractions.
  - In `gse182434_lbcl_malignant_bcells.h5ad`, `3,323 / 3,353` (`99.1%`) cells come from `CD19+/CD20+` (`*B`) sorted fractions (`DLBCL002B`: 1,568; `DLBCL007B`: 825; `DLBCL111B`: 471; `DLBCL008B`: 459), and only `30` cells come from `*NB` (`DLBCL111NB`: 25; `DLBCL008NB`: 3; `DLBCL007NB`: 2).
  - Therefore, `CD19`/`MS4A1` RNA detection rates in this subset cannot be treated as unbiased estimates of unsorted malignant LBCL cells, and RNA detection/non-detection must not be equated with CAR-accessible surface protein positivity or antigen loss.

---

## 9. Adapter Readiness (`src/preprocessing/scrna_adapters.py::preprocess_gse182434`)

Read-only review of `preprocess_gse182434` identified the following minimum required changes before real-data reconstruction:

1. **Dense memory exhaustion risk:** Line 99 (`raw_counts = np.asarray(mat_df.to_numpy(dtype=float))`) densifies the entire `28,416 × 49,632` `float64` matrix (`~11.28 GB` before `log1p` copy). Must be replaced with chunked streaming from `GSE182434_raw_count_matrix.txt.gz` directly into `scipy.sparse.csr_matrix` (`int32`).
2. **Explicit population & tissue filtering:** `preprocess_gse182434` currently has no `Tissue`/`TumorNormal`/`CellType` filter (would mix `DLBCL`, `FL`, and `Tonsil` if fed the full GEO files). Needs explicit, auditable population stratification.
3. **Series-matrix GSM/platform provenance:** Needs to join `GSE182434-GPL20301_series_matrix.txt.gz` and `GSE182434-GPL24676_series_matrix.txt.gz` to preserve `gsm_accession` and `geo_platform` (`GPL20301` vs `GPL24676`) and attach `uns["source_provenance"]` + `data_contract`.

---

## 10. Unresolved Issues and Severity

| Severity | Issue | Details |
| :--- | :--- | :--- |
| `HIGH` | Dense memory bottleneck in `preprocess_gse182434` | `to_numpy(dtype=float)` allocates `>11 GB` on full `28,416 × 49,632` source; must be made sparse-streaming before real-data execution. |
| `MODERATE` | Legacy H5AD lacks `uns["data_contract"]` and explicit `sorting_fraction` column | Legacy `gse182434_lbcl_malignant_bcells.h5ad` predates Phase 3 contracts (`layers["counts"]` instead of `layers["raw_counts"]`). |
| `MODERATE` | `99.1%` `CD19+/CD20+` FACS enrichment bias | `3,323 / 3,353` malignant LBCL B cells originate from `*B` sorted fractions; must remain flagged in all downstream summaries. |

---

## 11. Final Verdicts

- **Parity Verdict:** `EXACT_PARITY` (`0` mismatches across all `166,416,096` compared entries for `3,353` cells × `49,632` features, including `CD19`, `MS4A1`, and `CD22`).
- **Dataset Readiness:** `READY_WITH_CONDITIONS` (official GEO files are complete and exact; sparse streaming, explicit `DLBCL`/`FL`/`Tonsil` population handling, and `series_matrix` provenance must be added to `preprocess_gse182434` before reconstructing).
