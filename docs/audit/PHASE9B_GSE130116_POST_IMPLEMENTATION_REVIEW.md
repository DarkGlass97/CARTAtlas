# Phase 9B — GSE130116 Post-Implementation Code and Regression Audit

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (read-only code, regression, and output audit; no biological targets added)
**Final Verdict:** `APPROVED_WITH_RECOMMENDATIONS`

---

## 1. Git and File-State Review

- **Branch and Commit:** `phase9-release-remediation` at `ed37702ba37fc7f00904662152135a324680b0b7`.
- **Tracked `git diff --stat`:** `27` tracked files modified (`5534 insertions(+), 2195 deletions(-)`), all from Phases 1–8 prior to Phase 9B-2B. None of the Phase 9B-2B code files were tracked at `ed37702`.
- **Untracked Phase 9B-2B implementation & test files:**
  - `src/preprocessing/scrna_adapters.py`
  - `src/preprocessing/__init__.py`
  - `src/qc/scrna_qc.py`
  - `tests/unit/test_gse130116_sparse_adapter.py`
  - `docs/audit/PHASE9B_GSE130116_ADAPTER_RECONSTRUCTION.md`
- **Reconstructed H5AD status:** `data/processed/gse130116_rr_ball_reconstructed.h5ad` (`3,037,686,639` bytes) is **gitignored** by `.gitignore` line 17 (`*.h5ad`).
- **Source & Legacy Preservation:**
  - `data/processed/gse130116_rr_ball.h5ad` (`1,373,925,684` bytes, Dec 8 14:15) is untouched.
  - All 4 official GEO files in `data/raw/GSE130116/` (`GSE130116_RAW.tar`, `GSE130116_barcodes.tsv.gz`, `GSE130116_features.tsv.gz`, `GSE130116_series_matrix.txt.gz`) remain untouched.

---

## 2. Code Review Findings

Full read-only review of `src/preprocessing/scrna_adapters.py` (826 lines), `src/preprocessing/__init__.py` (17 lines), `src/qc/scrna_qc.py` (182 lines), and `tests/unit/test_gse130116_sparse_adapter.py` (212 lines):

- **Sparse orientation & 1-based Matrix Market indexing:** `_stream_mtx_member_for_cells` validates `%%MatrixMarket ... coordinate ... integer`, verifies `(n_features, n_barcodes)` dimensions, checks `1 <= r <= n_features`, `1 <= c <= n_barcodes`, and `v >= 0`, maps `c - 1` through `col_lookup` to local cell rows, and transposes `(feature × barcode)` to `(cell × feature)` CSR (`r - 1` as column index).
- **No full dense matrix conversion in GSE130116 path:** Zero calls to `.toarray()` or `.todense()` occur in `reconstruct_gse130116_from_geo`, `_stream_mtx_member_for_cells`, `_normalize_library_size_log1p` (when sparse), or `compute_scrna_qc_metrics` (when sparse). `preprocess_gse130116` also preserves sparse `raw_adata.X.tocsr()` without densifying.
- **Integer counts & separation from normalized `X`:** `layers["raw_counts"]` is stored as `int32` CSR (or `int64` if `max > 2^31 - 1`), while `X` stores `float32` `log1p(CP10k)` CSR.
- **Output safety & atomic write:** Rejects `gse130116_rr_ball.h5ad` and any existing destination before reading inputs; writes `.tmp.h5ad` followed by `os.replace`.
- **Identity & metadata validation:** Rejects missing/duplicate barcodes, missing/duplicate Ensembl IDs, missing/duplicate `(gsm_accession, barcode)` pairs in the manifest, unmapped GSMs, unmapped barcodes, and ambiguous stage/timepoint metadata. Distinguishes `geo_*` official GEO metadata, `derived` (`sample_id`, `donor_id`, `patient_id`, `timepoint`, `sorting_fraction`), and `legacy_*` inherited H5AD columns.
- **Non-GSE130116 note:** `preprocess_gse182434` (out of scope for Phase 9B-2B) still converts `mat_df.to_numpy(dtype=float)` before `sparse.csr_matrix`.

---

## 3. Sparse QC Regression Results

Compared `compute_scrna_qc_metrics` in `src/qc/scrna_qc.py` on deterministic synthetic dense vs. `scipy.sparse.csr_matrix` inputs containing integer counts, floating-point values, a zero-library cell (`[0, 0, 0, 0, 0]`), and an empty gene column (`EMPTY_GENE`):

| Metric | Integer Matrix Max Abs Diff (Dense vs. CSR) | Float Matrix Max Abs Diff (Dense vs. CSR) | Zero-Library Behavior |
| :--- | ---: | ---: | :--- |
| `total_counts` (per cell) | `0.0` | `0.0` | `0.0` |
| `n_genes_by_counts` (per cell) | `0.0` | `0.0` | `0.0` |
| `library_complexity` (per cell) | `0.0` | `0.0` | `0.0` |
| `pct_counts_mt` (per cell) | `0.0` | `0.0` | `0.0` |

- **Note on per-gene metrics:** `src/qc/scrna_qc.py` computes per-cell and per-sample metrics only; per-gene total counts and detected cells per gene are not part of `scrna_qc.py`.
- **Minor observation:** Both dense and sparse paths emit `RuntimeWarning: invalid value encountered in divide` when `total_counts == 0` because `np.where(total_counts > 0, n_genes / total_counts, 0.0)` evaluates the division before masking.

---

## 4. Test-Count Reconciliation

Reconciled the reported `88` tests against the earlier Phase 9 audit's `98` tests by inspecting `tests/` and running full discovery:

| Test Scope / Command | Tests Executed | Passed | Failed | Skipped | Explanation |
| :--- | ---: | ---: | ---: | ---: | :--- |
| `python -m unittest discover -s tests/unit -v` | 88 | 88 | 0 | 0 | 84 pre-existing `tests/unit/` tests + 4 new tests in `test_gse130116_sparse_adapter.py`; excludes `tests/test_genoqc.py`. |
| `python -m unittest discover -s tests -v` | 102 | 102 | 0 | 0 | Includes `tests/test_genoqc.py` (14 tests) + `tests/unit/` (88 tests). `98` baseline + `4` new = `102`. |

- `tests/integration` does not exist; the missing 10 tests (`98 - 88`) reflected the 14 tests in `tests/test_genoqc.py` minus the 4 newly added tests (`84 + 14 = 98`, `88 + 14 = 102`).

---

## 5. Output H5AD Validation

Inspected `data/processed/gse130116_rr_ball_reconstructed.h5ad` in backed read-only mode and via `h5py`:

- **Shape & ordering:** `(159703, 33538)`; `obs["cell_id"]` has `159,703` unique values matching `gse130116_rr_ball.h5ad` in exact order; `var["ensembl_id"]` matches `gse130116_rr_ball.h5ad` in exact order.
- **`layers["raw_counts"]`:** `csr_matrix` (`int32`, `187,182,464` non-zero entries, `0` negative entries).
- **`X`:** `csr_matrix` (`float32`, `187,182,464` non-zero entries); chunk-0 verification against `log1p(raw_counts * 1e4 / total_counts)` yielded `max_norm_err = 0.0`.
- **`uns["data_contract"]`:** Validated via `validate_data_contract(..., expected_assay_type="scrna_seq", require_raw_counts=True)`.
- **`uns["source_provenance"]`:** Present with all 4 GEO SHA-256 checksums, `retained_cell_selection_source = "h5ad_obs_manifest:gse130116_rr_ball.h5ad"`, and `cell_calling_reconstruction_status = "not_independently_reproduced"`.

---

## 6. Exact Parity Confirmation & Memory Assessment

- **Independent chunked parity check (`h5py` CSR slices, 20,000 rows/chunk):**
  - `159,703 / 159,703` cells, `33,538 / 33,538` features, `187,182,464` non-zero entries.
  - **`0` mismatched entries**, **`max_abs_diff = 0`**, `neg_rc = 0`.
- **Output H5AD size (`3,037,686,639` bytes / `3.04 GB`):**
  - `X` (`float32` CSR, `187,182,464` nnz): `1,428.7 MB`
  - `layers/raw_counts` (`int32` CSR, `187,182,464` nnz): `1,428.7 MB`
  - Combined uncompressed CSR storage (`2,857.4 MB`) plus `obs`/`var`/`uns` metadata accounts for the `3.04 GB` file size.
- **Peak RSS (`3,758.9 MB` / `3.67 GiB`):**
  - Consistent with holding `gsm_blocks` (`~1.43 GB` `int32` CSR) during `sparse.vstack` and allocating a temporary `float64` `csr.data` vector (`~1.5 GB`) during `_normalize_library_size_log1p`. Avoidable peak copies exist, but no `42.8 GB` dense matrix is ever allocated.

---

## 7. Scientific Limitations

- `uns["source_provenance"]` and the Phase 9B-2B report accurately distinguish official GEO count/feature/barcode/series sources from the legacy H5AD `(gsm_accession, barcode)` selection manifest, explicitly flag `cell_calling_reconstruction_status = "not_independently_reproduced"`, and document exact count parity with `gse130116_rr_ball.h5ad`.
- No RNA detection metric is represented as surface-protein positivity, and the biological target scope remains strictly `CD19`, `MS4A1` (`CD20`), and `CD22`.

---

## 8. Remaining Issues and Severity

| Severity | Finding | File / Location | Recommendation |
| :--- | :--- | :--- | :--- |
| `MODERATE` | `parity_result` and `parity_validation_date` are static strings in `reconstruct_gse130116_from_geo`; `dataset_manifest.yaml` and downstream `gse130116_rr_ball_bcells.h5ad` callers are not yet wired to the reconstructed output. | `src/preprocessing/scrna_adapters.py`, `config/dataset_manifest.yaml` | Address in manifest/downstream wiring phase; keep static parity reference clearly labeled as baseline audit metadata. |
| `LOW` | `gsm_blocks` + `sparse.vstack` and `float64` intermediate in `_normalize_library_size_log1p` cause ~`3.76 GB` peak RSS. | `src/preprocessing/scrna_adapters.py` | Optional future optimization: chunked `log1p` normalization if tighter memory bounds are needed. |
| `LOW` | `np.where(total_counts > 0, ...)` emits `RuntimeWarning: invalid value encountered in divide` on zero-library cells in both dense and sparse paths. | `src/qc/scrna_qc.py` | Optional future cleanup: use `np.divide(..., out=np.zeros_like(...), where=total_counts > 0)`. |

---

## 9. Final Verdict

- **Verdict:** `APPROVED_WITH_RECOMMENDATIONS` — Code, sparse regression (`max_diff = 0.0`), full offline test suite (`102 / 102` passing), reconstructed H5AD schema/contract, exact count parity (`0` mismatches across `187,182,464` non-zeros), and source/legacy preservation are all independently verified.
