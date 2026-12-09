# Phase 9B — GSE32018 Post-Implementation Code and Regression Audit

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (read-only code, audit, parity, and regression review; no biological targets added)
**Final Verdict:** `APPROVED_WITH_RECOMMENDATIONS`

---

## 1. Git and File-State Review

- **Branch & Commit:** `phase9-release-remediation` at `ed37702ba37fc7f00904662152135a324680b0b7`.
- **Tracked `git diff --stat`:** `27` tracked files modified (`5534 insertions(+), 2195 deletions(-)`), all from Phases 1–8 prior to Phase 9B.
- **Phase 9B-3B files (untracked):**
  - `src/preprocessing/microarray_adapter.py` (463 lines)
  - `src/preprocessing/__init__.py` (25 lines)
  - `tests/unit/test_gse32018_microarray_adapter.py` (140 lines)
  - `docs/audit/PHASE9B_GSE32018_ADAPTER_RECONSTRUCTION.md`
- **New H5AD output (gitignored by `.gitignore` line 17 `*.h5ad`):**
  - `data/processed/gse32018_mcl_bulk_reconstructed.h5ad` (`7,916,432` bytes)
- **Existing files confirmed untouched:** `gse32018_mcl_bulk.h5ad` (`3,805,257` bytes), `GSE32018_series_matrix.txt.gz` (`28,673,921` bytes), `GPL6480.annot.gz` (`7,380,104` bytes), `gse130116_rr_ball_reconstructed.h5ad` (`3,037,686,639` bytes), `gse182434_lbcl_reconstructed.h5ad` (`837,909,840` bytes), `gse182434_lbcl_malignant_bcells_reconstructed.h5ad` (`184,943,860` bytes), and all prior Phase 9 audit reports.

---

## 2. Code Review (`src/preprocessing/microarray_adapter.py`, `__init__.py`, `data_contract.py`)

- **GEO & GPL parsers:** `_parse_gse32018_series_matrix` and `_parse_gpl6480_annotation` validate unique GSMs, unique `ID_REF`s, unique GPL `ID`s, numeric `float64` parsing, and zero `NaN`/`Inf` values.
- **Scale preservation:** Native Agilent LOWESS-normalized `log2` ratios are preserved without re-normalizing or second `log2` transformation; `mean()` is completely replaced by `median()` in both `preprocess_gse32018_microarray` and `reconstruct_gse32018_from_geo`.
- **Tissue metadata:** `tissue_char` preserves GEO `!Sample_characteristics_ch1` verbatim, while `tissue_origin` is derived separately from `!Sample_title`.
- **Output safety:** `reconstruct_gse32018_from_geo` blocks `gse32018_mcl_bulk.h5ad` and existing files, writing via `.tmp.h5ad` + `os.replace`.

---

## 3. Probe Mapping Audit Validation (`uns["probe_mapping_audit"]`)

| Audit Check | Observed Value | Status |
| :--- | :--- | :--- |
| Total GPL6480 records | `41,108` (`109` GPL records absent from matrix = `41,108 - 40,999`) | Verified |
| Total probes in GEO matrix | `40,999` (`30,678` retained + `10,321` excluded) | Verified |
| Unmapped (`""` / `"---"`) excluded | `10,277` (`excluded_probes_table`) | Verified |
| Ambiguous (`"///"` / `";"`) excluded | `44` (`excluded_probes_table`) | Verified |
| Retained unambiguous probes | `30,678` (unique, `0` multi-gene assignments, all in `series_matrix`) | Verified |
| Exported HGNC genes & probe sum | `19,528` genes; `sum(probe_count) == 30,678` | Verified |
| `CD19` / `MS4A1` / `CD22` probe mappings | `CD19`: `A_23_P113572` (1); `MS4A1`: `A_23_P116371` (1); `CD22`: `A_23_P209055,A_23_P351286,A_24_P254106` (3) | Verified |

---

## 4. Independent Numerical Parity & Output Validation

- **Output H5AD:** `(37, 19528)`, `X` `float32` in `[-10.423584, +10.723805]` (`0` NaNs, `0` Infs), `layers` empty (`raw_counts` absent), `37 / 37` GSMs traceable to the `127`-sample GEO source.
- **From-scratch median parity:** Re-parsing `GSE32018_series_matrix.txt.gz` and `GPL6480.annot.gz` independently with `.median()` yielded **`0` `float32` mismatches (`max_diff = 0.0`)** across all `722,536` entries against both `gse32018_mcl_bulk_reconstructed.h5ad` and `gse32018_mcl_bulk.h5ad` (including `0.0` for `CD19`, `MS4A1`, and `CD22`).

---

## 5. Tissue/Sample Metadata & Data-Contract Validation

- **Cohort & tissue counts:** `24` MCL, `7` `normal_lymph_node`, `6` `reactive_tonsil`; `tissue_origin = {"lymph_node": 31, "tonsil": 6}`; `tissue_char = {"tissue: freshly frozen lymph nodes": 37}` preserved verbatim.
- **Data contract:** `validate_data_contract(rec, expected_assay_type="bulk_microarray", allowed_value_scales=("log2_ratio_normalized",))` passed (`raw_counts_available=False`, `raw_counts_layer=None`), and `validate_data_contract(rec, require_raw_counts=True)` failed fast as expected without affecting `scrna_seq` raw-count validation.

---

## 6. Cross-Dataset Regression & Full Offline Test Results

- **Targeted cross-dataset tests (`test_gse130116_sparse_adapter.py`, `test_gse182434_sparse_adapter.py`, `test_gse32018_microarray_adapter.py`, `test_phase3_preprocessing.py`):** **15 passed in 0.383s**.
- **Full offline test suite (`python -m unittest discover -s tests -v`):** **`108` passed, `0` failed, `0` skipped** in `14.181s`.

---

## 7. Memory Assessment

- `362.0 MB` peak RSS, `1.16s` runtime, and `7,916,432`-byte output size are consistent with selective `usecols` loading of `37` GSM columns (`40,999 × 37` `float64`), `GPL6480.annot.gz` parsing (`41,108` rows), `median()` aggregation, and storing full `excluded_probes_table` (`10,321` rows) + `gene_to_probes_table` (`19,528` rows) in `uns["probe_mapping_audit"]`.

---

## 8. Remaining Risks and Recommendations

| Severity | Finding | Location | Recommendation |
| :--- | :--- | :--- | :--- |
| `MODERATE` | `config/dataset_manifest.yaml` and `src/statistics.py` still reference legacy `gse32018_mcl_bulk.h5ad`. | `config/dataset_manifest.yaml`, `src/statistics.py` | Wire reconstructed output in the integration phase. |
| `LOW` | `preprocess_gse32018_microarray` (legacy DataFrame helper) writes `output_h5ad` directly rather than using `.tmp.h5ad` + `os.replace`. | `src/preprocessing/microarray_adapter.py` | Optional cleanup: apply atomic write helper uniformly. |

---

## 9. Final Verdict

- **Verdict:** `APPROVED_WITH_RECOMMENDATIONS` — Code correctness, `probe_mapping_audit` completeness, `median()` full parity (`0` `float32` mismatches across `722,536` entries), tissue/sample provenance, modality-specific data contract, cross-dataset regression (`15 / 15`), and full offline tests (`108 / 108`) are all independently verified.
