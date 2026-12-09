# Phase 9B-3A — GSE32018 Microarray Source and Probe-Level Parity Audit

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (read-only microarray source and probe-level parity audit; no biological targets added)
**Source Parity Verdict:** `EXACT_PARITY`
**Dataset Readiness Verdict:** `READY_WITH_CONDITIONS`

---

## 1. Repository Snapshot

- **Branch & Commit:** `phase9-release-remediation` at `ed37702ba37fc7f00904662152135a324680b0b7`.
- **Git status count (prior to this report):** `105` entries (`git status --porcelain=v1 -uall | wc -l`).
- **Preserved prior outputs:** All completed `GSE130116` and `GSE182434` source, legacy, and reconstructed H5AD files and Phase 9 audit reports remain untouched.

---

## 2. Official GEO Source Inventory (`data/raw/GSE32018/`)

| File Path | Size (Bytes) | SHA-256 Checksum | Description |
| :--- | ---: | :--- | :--- |
| `data/raw/GSE32018/GSE32018_series_matrix.txt.gz` | 28,673,921 | `e78493bb03368e573b5b23266a56960c8351ebe74de15b93af50d1f00291152a` | GEO Series Matrix (`127` GSMs, `40,999` probes, `GPL6480`) |
| `data/raw/GSE32018/GPL6480.annot.gz` | 7,380,104 | `aacec81b2d95f183f0827b43e769388a92917811b81920c13ecc8fe148c5a3ab` | Agilent-014850 Whole Human Genome Microarray 4x44K G4112F (`41,108` probe records) |
| `data/processed/gse32018_mcl_bulk.h5ad` | 3,805,257 | — (processed H5AD) | Legacy processed MCL + control H5AD (`37 × 19,528`) |

---

## 3. Source Matrix Structure and Native Scale (`GSE32018_series_matrix.txt.gz`)

- **Dimensions:** `40,999` probe rows (`ID_REF`) × `127` sample columns (`GSM793379`–`GSM793505`), matrix table begins at line `72` (`skiprows=71`).
- **Platform:** `GPL6480` across all `127` samples.
- **Identifiers:** `40,999` unique probe `ID_REF` strings (`0` duplicates).
- **Numeric scale & normalization:** `float64` values in `[-10.85997556, +11.08146257]`, `0` NaNs. `!Sample_data_processing` documents: `"Agilent Feature Extraction Software (version 9.0) was used for background subtraction and LOWESS normalization."` Native scale is **normalized Agilent log2 ratio** (NOT raw intensity and NOT integer counts).
- **All 127 GEO histology groups (`!Sample_title` prefixes):** `Mantle Cell Lymphoma` (`24`), `Follicular Lymphoma` (`23`), `Diffuse Large B cell Lymphoma` (`22`), `Chronic Lymphocytic Leukemia` (`17`), `marginal zone lymphoma-MALT type` (`15`), `Nodal Marginal Zone Lymphoma` (`13`), `Lymph-node` (`7`), `Reactive Tonsils` (`6`).

---

## 4. GPL6480 Annotation Audit (`GPL6480.annot.gz`)

- **Total annotation records:** `41,108` unique probe `ID`s × `22` columns (`109` GPL probes are not present in `GSE32018_series_matrix.txt.gz`).
- **Mapping against the `40,999` matrix probes:**
  - Empty / unmapped (`""` or `"---"`): `10,277` probes excluded
  - Multi-gene ambiguous (`"///"` or `";"`): `44` probes excluded
  - Unambiguously mapped probes retained: `30,678` probes -> **`19,528` unique HGNC gene symbols** (`7,930` genes have `>1` probe).
- **Target gene probe inventory:**
  - `CD19`: `1` probe — `A_23_P113572` (Gene ID `930`, unambiguous)
  - `MS4A1`: `1` probe — `A_23_P116371` (Gene ID `931`, unambiguous)
  - `CD22`: `3` probes — `A_23_P209055`, `A_23_P351286`, `A_24_P254106` (all Gene ID `933`, unambiguous)

---

## 5. Legacy H5AD Structure (`data/processed/gse32018_mcl_bulk.h5ad`)

- **Shape:** `(37, 19528)` (`samples × HGNC genes`).
- **Matrix:** Dense `float32` `X` (range `[-10.423584, +10.723805]`, `0` NaNs); `layers` is empty (`[]`); no `raw` group.
- **`obs` columns (`9`):** `sample_title`, `histology_prefix`, `tissue_char`, `condition`, `subtype`, `tissue_origin`, `donor_id`, `treatment_status`, `cohort_id`.
- **`var` columns (`1`):** `gene_symbol` (alphabetically sorted `19,528` HGNC symbols).
- **`uns` keys (`3`):** `dataset_accession`, `platform`, `value_type` (lacks `data_contract` and `probe_mapping_audit`).

---

## 6. Sample and Tissue Reconciliation

- **Sample matching:** All `37 / 37` legacy H5AD GSMs (`24` `Mantle Cell Lymphoma`, `7` `Lymph-node`, `6` `Reactive Tonsils`) match `GSE32018_series_matrix.txt.gz` with `0` title mismatches and `0` unused MCL/control samples (`90` non-MCL lymphoma samples in GEO are intentionally excluded).
- **Tissue-origin contradiction (observed GEO metadata artifact):**
  - All `127 / 127` samples in `GSE32018_series_matrix.txt.gz` (including all `6` `Reactive Tonsils`) carry `!Sample_characteristics_ch1 = "tissue: freshly frozen lymph nodes"`.
  - `gse32018_mcl_bulk.h5ad` preserves `tissue_char = "tissue: freshly frozen lymph nodes"` verbatim from GEO (`37/37`) while deriving `tissue_origin = {"lymph_node": 31, "tonsil": 6}` from `!Sample_title` (`"Reactive Tonsils (...)"` vs `"Lymph-node (...)"` / `"Mantle Cell Lymphoma (...)"`).

---

## 7. Probe-to-Gene Mapping & Mean vs. Median Comparison

Reconstructed the `37 × 19,528` gene-level matrix from `GSE32018_series_matrix.txt.gz` + `GPL6480.annot.gz` (excluding `10,277` empty/`---` and `44` multi-gene probes, sorting `19,528` genes alphabetically) using both `median()` and `mean()` across duplicate probes:

| Aggregation Policy | Total Entries Compared | `float64` Max Abs Diff | `float32` Exact Mismatches | Entries Diff `> 1e-5` |
| :--- | ---: | ---: | ---: | ---: |
| **`median()`** | `722,536` | `4.763e-07` | **`0`** | `0` |
| **`mean()`** | `722,536` | `2.543417` | — | `85,763` |

- **Conclusion:** `gse32018_mcl_bulk.h5ad` was generated using **`median()`** duplicate-probe aggregation and stored as `float32` (`0` mismatches across all `722,536` entries after `float32` cast).

---

## 8. Per-Target Parity (`CD19`, `MS4A1`, `CD22`)

| Target Gene | Mapped Probes | `median()` `float32` Mismatches | `median()` `float64` Max Diff | `mean()` Max Diff vs. Legacy H5AD | Legacy H5AD Mean |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `CD19` | 1 | `0` | `2.271e-07` | `0.000000` | `4.3537` |
| `MS4A1` | 1 | `0` | `4.352e-07` | `0.000000` | `6.1734` |
| `CD22` | 3 | `0` | `1.739e-07` | `0.804013` | `2.9291` |

- The `0.804013` `CD22` difference under `mean()` confirms the exact discrepancy noted in the Phase 9 audit and proves `median()` resolves it completely (`0` `float32` mismatches).

---

## 9. Modality-Specific Data-Contract & Adapter Readiness (`src/preprocessing/microarray_adapter.py`)

- **Data contract:** `bulk_microarray`, `value_scale = "log2_ratio_normalized"`, `normalization_method = "agilent_gpl6480_normalized_log_ratio"`, `log_transform = "log2"`, `genome_build = "hg19_gpl6480"`, `gene_identifier_type = "HGNC_symbol"`, `raw_counts_available = False`, `raw_counts_layer = None` (never add `layers["raw_counts"]`).
- **Adapter readiness gaps in `preprocess_gse32018_microarray`:**
  1. **Duplicate-probe aggregation:** Line 69 currently uses `.mean()` instead of `.median()`, causing `0.804` shift on `CD22` and `85,763` entry discrepancies (`> 1e-5`) vs. legacy H5AD.
  2. **Missing GEO/GPL parsers:** Currently expects pre-parsed DataFrames (`expr_df`, `probe_annot_df`, `sample_meta_df`) and has no direct parser for `GSE32018_series_matrix.txt.gz` (`skiprows` at `!series_matrix_table_begin`) or `GPL6480.annot.gz` (`!platform_table_begin`).
  3. **Sample & tissue handling:** Needs explicit filtering to the `37` MCL + control samples (`24` MCL, `7` LN, `6` Tonsil) and explicit preservation of both `tissue_char` (raw GEO) and `tissue_origin` (derived from `sample_title`) plus `uns["source_provenance"]`.

---

## 10. Scientific Interpretation Limitations

- Microarray `log2` ratios represent bulk tissue RNA hybridization ratios relative to a reference channel, **not** single-cell surface protein abundance or CAR-accessible epitope density.
- Control tissues are heterogeneous (`7` lymph-node vs. `6` reactive tonsil controls) and `treatment_status` is `not_specified_in_geo_metadata`.
- Microarray `log2` ratios must never be compared on the same numerical scale as scRNA-seq UMI counts or `log1p(CP10k)`.

---

## 11. Unresolved Issues and Severity

| Severity | Issue | Details |
| :--- | :--- | :--- |
| `HIGH` | `preprocess_gse32018_microarray` uses `.mean()` instead of `.median()` | Produces `0.804013` max difference on `CD22` and `85,763` entries differing `> 1e-5` from `gse32018_mcl_bulk.h5ad`. |
| `HIGH` | No direct GEO/GPL parser in `microarray_adapter.py` | Cannot yet reconstruct `gse32018_mcl_bulk_reconstructed.h5ad` directly from `data/raw/GSE32018/`. |
| `MODERATE` | Legacy `gse32018_mcl_bulk.h5ad` lacks `uns["data_contract"]` and `uns["probe_mapping_audit"]` | Must be attached during Phase 9B-3B reconstruction. |
| `MODERATE` | GEO `!Sample_characteristics_ch1` labels all 127 samples `"freshly frozen lymph nodes"` | Upstream GEO submitter artifact; `tissue_origin` must remain explicitly derived from `!Sample_title` with provenance documented. |

---

## 12. Final Verdicts

- **Source Parity:** `EXACT_PARITY` (`0` `float32` mismatches across all `722,536` entries of `37 × 19,528`, `float64` max diff `4.763e-07`, under `median()` aggregation).
- **Dataset Readiness:** `READY_WITH_CONDITIONS` (official GEO and GPL6480 files are complete and 100% consistent; `microarray_adapter.py` must be updated to parse GEO/GPL directly, use `median()` aggregation, preserve `tissue_origin` vs. `tissue_char` provenance, and attach `data_contract` + `probe_mapping_audit`).
