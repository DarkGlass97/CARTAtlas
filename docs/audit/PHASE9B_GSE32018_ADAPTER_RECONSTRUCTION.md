# Phase 9B-3B — GSE32018 Microarray Adapter Reconstruction

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (microarray ingestion and probe-to-gene reconstruction only; no additional biological targets introduced)
**Final Verdict:** `RECONSTRUCTION_VERIFIED`

---

## 1. Files Changed and Rationale

| File | Action | Rationale |
| :--- | :--- | :--- |
| `src/preprocessing/microarray_adapter.py` | Modified | Switched `preprocess_gse32018_microarray` duplicate-probe aggregation from `.mean()` to `.median()`; added `_parse_gse32018_series_matrix`, `_parse_gpl6480_annotation`, `_load_gse32018_sample_manifest`, and `reconstruct_gse32018_from_geo` for direct GEO/GPL reconstruction. |
| `src/preprocessing/__init__.py` | Modified | Exported `reconstruct_gse32018_from_geo`. |
| `tests/unit/test_gse32018_microarray_adapter.py` | Created | Added 3 deterministic offline synthetic tests covering GEO/GPL parsing, unmapped/ambiguous probe exclusion, `median` vs. `mean` distinction, `tissue_char` vs. `tissue_origin` preservation, microarray data contract, probe mapping audit, and atomic overwrite protection. |
| `data/processed/gse32018_mcl_bulk_reconstructed.h5ad` | Created (gitignored) | Atomic reconstructed output (`7,916,432` bytes, `(37, 19528)`) generated directly from official GEO/GPL sources; legacy `data/processed/gse32018_mcl_bulk.h5ad` left untouched. |
| `docs/audit/PHASE9B_GSE32018_ADAPTER_RECONSTRUCTION.md` | Created | This reconstruction and verification report. |

---

## 2. GEO Parser & GPL Annotation Mapping Architecture

- **`_parse_gse32018_series_matrix`:** Parses `!Sample_geo_accession`, `!Sample_title`, `!Sample_platform_id`, `!Sample_characteristics_ch1`, and `!Sample_data_processing` from `GSE32018_series_matrix.txt.gz`; validates unique GSMs and `ID_REF` probes; subsets columns strictly to the selected cohort (`usecols`) before numeric `float64` parsing; rejects `NaN`/`Inf` or malformed rows.
- **`_parse_gpl6480_annotation`:** Parses `GPL6480.annot.gz` from `!platform_table_begin`, validates unique probe `ID`s, and classifies every one of the `40,999` matrix probes:
  - `absent_from_gpl`: `0`
  - `unmapped_empty_or_dash` (`""` or `"---"`): `10,277` excluded
  - `ambiguous_multi_gene` (`"///"` or `";"`): `44` excluded
  - `total_excluded_probes`: `10,321`
  - `unambiguous_probes_retained`: `30,678` -> `19,528` unique HGNC genes (`7,930` genes with `>1` probe).

---

## 3. Median Aggregation, Sample Selection & Tissue Metadata

- **Median aggregation policy:** Duplicate unambiguous probes mapping to the same HGNC gene are collapsed per sample via `.median()`, preserving the native Agilent LOWESS-normalized `log2` ratio scale without re-normalizing or log-transforming. Values are stored as `float32` (`float32_storage_cast = True` in `uns["source_provenance"]`) to match legacy `gse32018_mcl_bulk.h5ad`.
- **Sample-selection provenance:** `37` GSMs (`24` MCL, `7` `normal_lymph_node`, `6` `reactive_tonsil`) are selected from the `127` GEO samples using the legacy H5AD `obs_names` manifest (`sample_selection_source = "h5ad_obs_manifest:gse32018_mcl_bulk.h5ad"`), while 100% of expression values come from `GSE32018_series_matrix.txt.gz`.
- **Tissue metadata preservation:**
  - `obs["tissue_char"]`: preserved verbatim from GEO (`"tissue: freshly frozen lymph nodes"` for all `37` samples).
  - `obs["tissue_origin"]`: derived from verified `!Sample_title` prefixes (`31` `lymph_node` [24 MCL + 7 LN controls], `6` `tonsil` [6 Reactive Tonsils]).

---

## 4. Microarray Data Contract & Probe Mapping Audit

- **`validate_data_contract(adata, expected_assay_type="bulk_microarray", allowed_value_scales=("log2_ratio_normalized",))`:** Passed.
  - `raw_counts_available = False`, `raw_counts_layer = None`, and `"raw_counts"` is absent from `adata.layers`.
- **`uns["probe_mapping_audit"]`:** Records summary counts, `aggregation_policy = "median"`, `excluded_probes_table` (`10,321` excluded probes with exact `exclusion_reason`), and `gene_to_probes_table` (`19,528` genes with contributing `probe_ids` and `probe_count`, preserving `CD19`: `A_23_P113572`; `MS4A1`: `A_23_P116371`; `CD22`: `A_23_P209055,A_23_P351286,A_24_P254106`).

---

## 5. Test Results

- **Targeted tests (`tests/unit/test_gse32018_microarray_adapter.py` + `tests/unit/test_phase3_preprocessing.py`):** `8` passed in `0.123s`.
- **Full offline test suite (`python -m unittest discover -s tests -v`):** **`108` passed, `0` failed, `0` skipped** in `14.406s` (`105` previously reconciled tests + `3` new tests in `test_gse32018_microarray_adapter.py`).

---

## 6. Real-Data Parity, Runtime & Memory

| Metric | Result |
| :--- | :--- |
| Reconstructed shape | `(37, 19528)` (`24` MCL, `7` `normal_lymph_node`, `6` `reactive_tonsil`) |
| Output file size (`data/processed/gse32018_mcl_bulk_reconstructed.h5ad`) | `7,916,432` bytes (`7.92 MB`) |
| Entries compared vs. `gse32018_mcl_bulk.h5ad` | `722,536` |
| `float32` mismatches (`CD19`, `MS4A1`, `CD22`, and all `19,528` genes) | **`0`** (`max_abs_diff = 0.0`) |
| `tissue_char` exact match vs. legacy | `True` (`37 / 37`) |
| `tissue_origin` | `31` `lymph_node`, `6` `tonsil` |
| Execution time | `1.16s` |
| Peak RSS (`ru_maxrss`) | `362.0 MB` |

---

## 7. Remaining Limitations & Final Verdict

- **Remaining limitations:** Downstream callers (`src/statistics.py`) and `config/dataset_manifest.yaml` remain wired to `gse32018_mcl_bulk.h5ad` until the integration phase. Microarray `log2` ratios reflect bulk RNA hybridization rather than surface protein abundance.
- **Final Verdict:** `RECONSTRUCTION_VERIFIED` — `data/processed/gse32018_mcl_bulk_reconstructed.h5ad` `(37, 19528)` is reproducibly reconstructed from official GEO/GPL6480 files in `1.16s` (`362.0 MB` peak RSS) with `0` `float32` mismatches across all `722,536` entries, full probe-exclusion and gene-to-probe audit tables, validated microarray data contract, and `108 / 108` passing offline tests.
