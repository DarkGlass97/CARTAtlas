# Phase 9B — GSE182434 Post-Implementation Code and Regression Audit

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (read-only code, regression, metadata, and output audit; no biological targets added)
**Final Verdict:** `APPROVED_WITH_RECOMMENDATIONS`

---

## 1. Repository State

- **Branch & Commit:** `phase9-release-remediation` at `ed37702ba37fc7f00904662152135a324680b0b7`.
- **Tracked `git diff --stat`:** `27` tracked files modified (`5534 insertions(+), 2195 deletions(-)`), all from Phases 1–8 prior to Phase 9B.
- **Phase 9B-2E code & test files (untracked):**
  - `src/preprocessing/scrna_adapters.py` (1,264 lines)
  - `src/preprocessing/__init__.py` (21 lines)
  - `tests/unit/test_gse182434_sparse_adapter.py` (180 lines)
  - `docs/audit/PHASE9B_GSE182434_ADAPTER_RECONSTRUCTION.md` (`8,016` bytes)
- **New H5AD outputs (gitignored by `.gitignore` line 17 `*.h5ad`):**
  - `data/processed/gse182434_lbcl_reconstructed.h5ad` (`837,909,840` bytes)
  - `data/processed/gse182434_lbcl_malignant_bcells_reconstructed.h5ad` (`184,943,860` bytes)
- **Existing files confirmed untouched:** `gse182434_lbcl.h5ad` (`373,929,988` bytes), `gse182434_lbcl_malignant_bcells.h5ad` (`84,883,418` bytes), all 4 files under `data/raw/GSE182434/`, `gse130116_rr_ball.h5ad` (`1,373,925,684` bytes), `gse130116_rr_ball_reconstructed.h5ad` (`3,037,686,639` bytes), and all prior Phase 9 audit reports.

---

## 2. Code Review (`src/preprocessing/scrna_adapters.py`, `__init__.py`, `scrna_qc.py`)

Full read-only review of `scrna_adapters.py` (lines 1–1264), `__init__.py` (1–21), `scrna_qc.py` (1–182), `test_gse182434_sparse_adapter.py` (1–180), and `test_gse130116_sparse_adapter.py` (1–212):

- **Shared helpers & no conflicts:** Both `reconstruct_gse130116_from_geo` and `reconstruct_gse182434_from_geo` share `_sha256_file`, `_validate_identifiers`, `_normalize_library_size_log1p`, `compute_scrna_qc_metrics`, `evaluate_doublets_and_ambient_rna`, and `attach_data_contract` without conflicting logic.
- **Matrix orientation & bounded-memory parsing:** `_stream_gse182434_count_matrix` reads `GSE182434_raw_count_matrix.txt.gz` in `1,000`-gene row chunks (`features × cells`), validates exact cell header parity and column reordering, converts each chunk to `int32` CSC, transposes to `(cells × features)`, and stacks via `sparse.hstack(..., format="csr")`. Zero `.toarray()` / `.todense()` calls occur on the full matrix.
- **Error handling:** Explicitly rejects duplicate cell IDs, duplicate feature names, empty lines, missing tabs, inconsistent column counts (`vals.size != n_cells` and `line.count("\t") != n_cells` to catch `np.fromstring` partial parses), negative counts, missing `series_matrix` GSMs, and missing/ambiguous sorting suffixes.
- **Atomic output & legacy protection:** Both `reconstruct_gse182434_from_geo` and `derive_gse182434_malignant_bcells_subset` reject `gse182434_lbcl.h5ad`, `gse182434_lbcl_malignant_bcells.h5ad`, or any existing destination before reading inputs, and write via `.tmp.h5ad` + `os.replace`.

---

## 3. Full & Subset H5AD Verification (Backed Read-Only & HDF5)

| Property | `gse182434_lbcl_reconstructed.h5ad` | `gse182434_lbcl_malignant_bcells_reconstructed.h5ad` |
| :--- | :--- | :--- |
| Shape | `(28416, 49632)` | `(3353, 49632)` |
| Unique `obs["cell_id"]` | `True` (`28,416 / 28,416`) | `True` (`3,353 / 3,353`) |
| `layers["raw_counts"]` | `csr_matrix`, `int32`, `51,823,570` nnz | `csr_matrix`, `int32`, `11,278,589` nnz |
| `X` | `csr_matrix`, `float32`, `51,823,570` nnz (`chunk0_log1p_err = 0.0`) | `csr_matrix`, `float32`, `11,278,589` nnz |
| `uns["data_contract"]` | Valid (`scrna_seq`, `log1p_cpm_normalized`, `HGNC_symbol`, `raw_counts`) | Valid (`scrna_seq`, `log1p_cpm_normalized`, `HGNC_symbol`, `raw_counts`) |
| `uns["source_provenance"]` | Complete (4 SHA-256s, population counts) | Complete + `subset_derivation_source`, `sorting_bias_summary` |

---

## 4. Independent Numerical Parity & Subset Derivation

- **Full dataset vs. `GSE182434_raw_count_matrix.txt.gz`:** Streamed all `49,632` rows × `28,416` cells (`1,410,342,912` entries) in `38.3s` — **`0` mismatches**, **`max_abs_diff = 0`**.
- **Target genes (`CD19`, `MS4A1`, `CD22`):** `CD19` (`6,710` NNZ, sum `17,767`, `0` mismatches), `MS4A1` (`10,159` NNZ, sum `125,817`, `0` mismatches), `CD22` (`6,717` NNZ, sum `16,002`, `0` mismatches).
- **Subset derivation parity:** Element-wise sparse comparison between `gse182434_lbcl_reconstructed.h5ad[s_idx]` and `gse182434_lbcl_malignant_bcells_reconstructed.h5ad` yielded **`0` mismatches** (`SUBSET_EXACT_DERIVATION_MISMATCHES: 0`), with 100% agreement on `DLBCL` + `Tumor` + `B cells` (`3,353` cells).

---

## 5. Metadata, Population Integrity & Sorting Terminology Check

- **Exhaustive population totals:** `3,353` (`DLBCL Tumor B cells`) + `10,219` (`FL`) + `10,932` (`DLBCL non-B TME`) + `83` (`DLBCL Normal`) + `3,829` (`Tonsil Normal`) = **`28,416`** (`16` unique GSM accessions).
- **Critical Terminology Check (`*B` / `*NB` vs. Antigen Status):**
  - In `GSE182434_cell_annotation.txt.gz`, samples carry `*B` (`12,040` cells) and `*NB` (`16,376` cells) suffixes; `series_matrix` `!Sample_title` describes these as `"CD19+/CD20+ B cells ..."` and `"CD19-/CD20- non-B cells ..."`, which document the **FACS gating/sorting fractions** used prior to 10x scRNA-seq — **not** per-cell quantitative surface-protein measurements (no CITE-seq ADT or flow-cytometry MFI is present).
  - **Recommendation:** Retain explicit `*B` / `*NB` sorting-gate phrasing (e.g., `FACS_sorted_*B_(CD19+CD20+_gate)`) in downstream reports so readers never interpret `"CD19+CD20+"` or `"CD19-CD20-"` (especially for the `30` `DLBCL Tumor B cells` in `*NB`) as measured per-cell CAR-accessible surface antigen positivity or antigen loss.

---

## 6. Sparse QC, Memory Assessment & GSE130116 Regression

- **Memory assessment (`1,882.4 MB` peak RSS):** Consistent with holding `1,000 × 28,416` `int64` chunk temporaries (`~227 MB`), `49` CSC `gene_blocks` before `sparse.hstack`, and a `float64` `csr.data` temporary (`~415 MB`) in `_normalize_library_size_log1p`. Peak RSS is ~6× below the `>11.28 GB` dense risk.
- **GSE130116 compatibility:** Targeted tests (`test_gse130116_sparse_adapter.py`, `test_gse182434_sparse_adapter.py`, `test_phase3_preprocessing.py`) all passed (**12 passed in 0.336s**), confirming zero regression on GSE130116 or shared QC helpers.

---

## 7. Full Offline Test Reconciliation

- **`python -m unittest discover -s tests -v`:** **`105` tests discovered, `105` passed, `0` failed, `0` skipped** in `13.786s` (`14` in `tests/test_genoqc.py` + `88` prior `tests/unit/` tests including `test_gse130116_sparse_adapter.py` + `3` new tests in `tests/unit/test_gse182434_sparse_adapter.py`).

---

## 8. Unresolved Risks and Recommendations

| Severity | Finding | Location | Recommendation |
| :--- | :--- | :--- | :--- |
| `MODERATE` | Sorting-gate labels (`CD19+CD20+` / `CD19-CD20-`) could be misread as measured per-cell antigen status without explicit gate qualifiers. | `src/preprocessing/scrna_adapters.py`, `docs/audit/PHASE9B_GSE182434_ADAPTER_RECONSTRUCTION.md` | Prefix or qualify downstream reporting with `*B` / `*NB` FACS-gate terminology (`FACS_sorted_*B`, `FACS_sorted_*NB`). |
| `MODERATE` | `config/dataset_manifest.yaml` and downstream callers (`src/coexpression.py`, `src/statistics.py`) still point to legacy `layers["counts"]` H5ADs. | `config/dataset_manifest.yaml`, `src/coexpression.py`, `src/statistics.py` | Wire reconstructed H5ADs (`layers["raw_counts"]`) in the dedicated integration phase. |
| `LOW` | Minor duplicated atomic write block (`write_h5ad` + `os.replace`) and pandas `groupby(..., sort=False)` `FutureWarning` in `scrna_qc.py`. | `src/preprocessing/scrna_adapters.py`, `src/qc/scrna_qc.py` | Optional cleanup: extract `_atomic_write_h5ad` helper and pass `observed=False` in `groupby`. |

---

## 9. Final Verdict

- **Verdict:** `APPROVED_WITH_RECOMMENDATIONS` — Code correctness, sparse memory safety (`1,882.4 MB` peak RSS), full-dataset (`1,410,342,912` entries, `0` mismatches) and subset (`3,353` cells, `0` mismatches) parity, population/GSM integrity, GSE130116 regression compatibility, and all `105 / 105` offline tests are independently verified.
