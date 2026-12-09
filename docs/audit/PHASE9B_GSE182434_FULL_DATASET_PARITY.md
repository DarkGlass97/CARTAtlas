# Phase 9B-2D — GSE182434 Full Dataset Count Parity

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (read-only source-to-H5AD count and subset parity audit; no biological targets added)
**Full-Dataset Parity Verdict:** `EXACT_PARITY`
**Malignant Subset Derivation Verdict:** `EXACT_SUBSET`
**Dataset Readiness Verdict:** `READY_WITH_CONDITIONS`

---

## 1. Repository Snapshot

- **Branch and Commit:** `phase9-release-remediation` at `ed37702ba37fc7f00904662152135a324680b0b7`.
- **Git status count (prior to this report):** `101` entries (`git status --porcelain=v1 -uall | wc -l`).
- **Existing GSE182434 audit report:** `docs/audit/PHASE9B_GSE182434_SOURCE_PARITY.md` (`9,856` bytes).
- **Preserved GSE130116 files:** `data/processed/gse130116_rr_ball.h5ad` (`1,373,925,684` bytes) and `data/processed/gse130116_rr_ball_reconstructed.h5ad` (`3,037,686,639` bytes) remain untouched.
- **GSE182434 H5AD sizes:**
  - Full dataset `data/processed/gse182434_lbcl.h5ad`: `373,929,988` bytes.
  - Malignant B-cell subset `data/processed/gse182434_lbcl_malignant_bcells.h5ad`: `84,883,418` bytes.
- **Official GEO source SHA-256 checksums:**
  - `data/raw/GSE182434/GSE182434_raw_count_matrix.txt.gz` (`58,754,431` bytes): `cb25f5777fcaf7990a3226d16a57733373de80c8ca5915f9ef575fd3ba539c44`
  - `data/raw/GSE182434/GSE182434_cell_annotation.txt.gz` (`178,166` bytes): `150bf7fec6a21d144f27d18e130731a15c12e5202ad604d7086b75d0a2776745`
  - `data/raw/GSE182434/GSE182434-GPL20301_series_matrix.txt.gz` (`3,293` bytes): `f3c35f2dff7d7ff8a77a66b7e0ca5aa28c1f4aedf9a3becfe1aa046a701edc82`
  - `data/raw/GSE182434/GSE182434-GPL24676_series_matrix.txt.gz` (`2,943` bytes): `1e32734af99dc5aeaffd253d6bac2f6cd457405ca6f87d21208f925a80b18e38`

---

## 2. Source Matrix Format and Integrity

Inspected `data/raw/GSE182434/GSE182434_raw_count_matrix.txt.gz`:

- **Format & orientation:** Gzipped tab-delimited text matrix (`genes × cells`), column `0` (`Gene`) holds HGNC gene symbols, columns `1..28416` hold cell identifiers (`<BARCODE>_<SAMPLE>`).
- **Dimensions:** `49,632` feature rows × `28,416` cell columns.
- **Identifier integrity:** `49,632` unique feature symbols (`0` duplicates); `28,416` unique cell identifiers (`0` duplicates).
- **Value validation:** Strict `int64` parsing across all `1,410,342,912` entries succeeded with `0` malformed rows, `0` missing/NaN values, `0` non-integer values, and `0` negative values.

---

## 3. Full H5AD Count Matrix Location and Scale

Inspected `data/processed/gse182434_lbcl.h5ad` in backed read-only mode and via `h5py`:

- **Shape:** `(28416, 49632)` (`cells × genes`).
- **Count-bearing matrix:** `layers["counts"]`, stored as `csr_matrix` (`encoding-type: csr_matrix`, `encoding-version: 0.1.0`, `float32`, `51,823,570` non-zero entries).
- **Integer validation of `layers["counts"]`:** `0` non-integer values, `0` negative values (`non_int=0`, `neg=0`).
- **Separate expression scales:** `X` and `raw.X` are stored separately (`csr_matrix`, `float32`, `51,823,570` non-zero entries; `uns["normalization"]` and `uns["log1p"]` present). No `uns["data_contract"]` key is present in the legacy H5AD.

---

## 4. Full Source-to-H5AD Mapping

- **Cells:** All `28,416 / 28,416` cell identifiers in `GSE182434_raw_count_matrix.txt.gz` and `GSE182434_cell_annotation.txt.gz` match `gse182434_lbcl.h5ad` `obs_names` 1-to-1 in **exact positional order** (`0` missing source cells, `0` unmatched H5AD cells, `0` duplicates).
- **Features:** All `49,632 / 49,632` feature symbols in `GSE182434_raw_count_matrix.txt.gz` match `gse182434_lbcl.h5ad` `var_names` 1-to-1 in **exact positional order** (`order_same = True`, `0` missing features).

---

## 5. Full-Dataset Count Parity (`28,416 × 49,632`)

| Metric | Observed Result |
| :--- | ---: |
| Source cells matched | `28,416 / 28,416` |
| Features matched | `49,632 / 49,632` |
| Total matrix entries compared (`28,416 × 49,632`) | `1,410,342,912` |
| Mismatched entries | `0` |
| Maximum absolute difference | `0` |
| Non-integer or negative source values | `0` |
| Non-integer or negative H5AD `layers["counts"]` values | `0` |

---

## 6. Per-Target Count Parity Across All `28,416` Cells

| Target Gene | Cells Compared | Source NNZ (`> 0`) | Full H5AD NNZ (`> 0`) | Source Total Counts | Full H5AD Total Counts | Mismatches | Max Abs Diff |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `CD19` | 28,416 | 6,710 | 6,710 | 17,767 | 17,767 | 0 | 0 |
| `MS4A1` | 28,416 | 10,159 | 10,159 | 125,817 | 125,817 | 0 | 0 |
| `CD22` | 28,416 | 6,717 | 6,717 | 16,002 | 16,002 | 0 | 0 |

---

## 7. Malignant Subset Derivation Parity (`gse182434_lbcl_malignant_bcells.h5ad`)

Compared `gse182434_lbcl_malignant_bcells.h5ad` `(3353, 49632)` against `gse182434_lbcl.h5ad` `(28416, 49632)`:

- **Observation identity & order:** `3,353 / 3,353` unique `obs_names` map to `gse182434_lbcl.h5ad` in exact relative order (`order_preserved = True`, `0` duplicates, `0` unmatched).
- **Feature alignment:** `49,632 / 49,632` features match in exact order.
- **Count equality:** Element-wise sparse subtraction `full_csr[sub_in_full_idx] - sub_csr` yielded **`0` mismatched entries** (`max_abs_diff = 0`).
- **Annotation agreement:** `donor_id`, `sample_id`, `published_cell_type`, `published_tumor_normal`, `published_coo`, and `published_tissue` match 100% (`ann_agree = True`).

---

## 8. Population Reconciliation (Exhaustive `28,416`-Cell Accounting)

| Population Category | Source Definition (`Tissue`, `TumorNormal`, `CellType`) | Cell Count | Retained in `gse182434_lbcl.h5ad` | Retained in `gse182434_lbcl_malignant_bcells.h5ad` |
| :--- | :--- | ---: | ---: | ---: |
| DLBCL Tumor B cells | `DLBCL`, `Tumor`, `B cells` | 3,353 | 3,353 | 3,353 |
| FL (all cell types) | `FL`, `Tumor` (`10,094`) + `Normal` (`125`) | 10,219 | 10,219 | 0 |
| DLBCL non-B TME | `DLBCL`, `Tumor`, non-`B cells` | 10,932 | 10,932 | 0 |
| DLBCL Normal | `DLBCL`, `Normal` | 83 | 83 | 0 |
| Tonsil Normal | `Tonsil`, `Normal` | 3,829 | 3,829 | 0 |
| **Total** | **All 5 exhaustive categories** | **28,416** | **28,416** | **3,353** |

---

## 9. Metadata and Sorting-Fraction Validation

- `full_obs` matches `GSE182434_cell_annotation.txt.gz` 100% across all `28,416` rows (`published_tissue`, `published_tumor_normal`, `published_cell_type`, `donor_id`, `sample_id`).
- All `16` unique `gsm_accession` values in `full_obs` match `GSE182434-GPL20301_series_matrix.txt.gz` (`12` GSMs) and `GSE182434-GPL24676_series_matrix.txt.gz` (`4` GSMs) with `0` mismatches on `geo_sample_title` and `patient`/`donor_id`.
- **Sorting/enrichment bias flag:** All samples are paired `*B` (`CD19+/CD20+`, `12,040` cells) and `*NB` (`CD19-/CD20-`, `16,376` cells) FACS fractions. In the `3,353`-cell malignant DLBCL B-cell subset, `3,323 / 3,353` (`99.1%`) derive from `CD19+/CD20+` (`*B`) fractions and only `30` from `*NB`. RNA detection in this subset is therefore selection-biased and must not be interpreted as unbiased antigen prevalence or CAR-accessible surface protein positivity.

---

## 10. Memory-Safe Methodology

- `gse182434_lbcl.h5ad` `layers["counts"]` was loaded as a sparse CSR matrix (`51.8M` non-zeros) and transposed to `(49632, 28416)` `int64` CSR.
- `GSE182434_raw_count_matrix.txt.gz` was streamed in `1,000`-gene row chunks (`pandas.read_csv(..., chunksize=1000, engine="c")`), validating `int64` types and comparing each `1,000 × 28,416` slice against the corresponding sparse rows without ever allocating a dense `49,632 × 28,416` matrix.
- Measured peak RSS: `2,195.8 MB` (~`2.14 GiB`), elapsed wall time `143.5s`.

---

## 11. Unresolved Issues

1. `preprocess_gse182434` in `src/preprocessing/scrna_adapters.py` still uses `mat_df.to_numpy(dtype=float)` (dense >11 GB allocation on full `28,416 × 49,632`) and lacks `series_matrix` provenance and explicit `DLBCL`/`FL`/`Tonsil` population stratification.
2. Legacy H5ADs (`gse182434_lbcl.h5ad`, `gse182434_lbcl_malignant_bcells.h5ad`) use `layers["counts"]` and lack `uns["data_contract"]`.

---

## 12. Final Verdicts

- **Full-dataset parity:** `EXACT_PARITY` (`0` mismatches across all `1,410,342,912` entries for `28,416` cells × `49,632` features, distinct from the earlier `3,353`-cell subset check).
- **Malignant subset derivation:** `EXACT_SUBSET` (`3,353 / 3,353` cells, `0` count mismatches, 100% annotation agreement with `gse182434_lbcl.h5ad`).
- **Dataset readiness:** `READY_WITH_CONDITIONS` (official GEO sources and legacy count parity are 100% verified; sparse streaming, population stratification, and `data_contract` compliance remain to be implemented in the GSE182434 adapter phase).
