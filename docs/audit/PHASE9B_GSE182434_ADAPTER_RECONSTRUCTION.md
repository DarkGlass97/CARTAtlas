# Phase 9B-2E — GSE182434 Sparse Adapter Reconstruction

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (data ingestion and QC reconstruction only; no additional biological targets introduced)
**Final Verdict:** `RECONSTRUCTION_VERIFIED`

---

## 1. Files Changed and Why

| File | Action | Purpose |
| :--- | :--- | :--- |
| `src/preprocessing/scrna_adapters.py` | Modified | Added `_parse_gse182434_series_matrices`, `_stream_gse182434_count_matrix`, `derive_gse182434_malignant_bcells_subset`, and `reconstruct_gse182434_from_geo` for bounded-memory sparse reconstruction from official GEO sources. |
| `src/preprocessing/__init__.py` | Modified | Exported `reconstruct_gse182434_from_geo` and `derive_gse182434_malignant_bcells_subset`. |
| `tests/unit/test_gse182434_sparse_adapter.py` | Created | Added 3 deterministic offline synthetic tests covering chunked gzip parsing, orientation transpose, column reordering, integer preservation, malformed/duplicate rejection, population/GSM/sorting metadata, subset derivation, data contract, and overwrite protection. |
| `data/processed/gse182434_lbcl_reconstructed.h5ad` | Created (gitignored) | Atomic full-dataset output (`837,909,840` bytes, `28,416 × 49,632`) reconstructed from official GEO files. |
| `data/processed/gse182434_lbcl_malignant_bcells_reconstructed.h5ad` | Created (gitignored) | Atomic malignant B-cell subset (`184,943,860` bytes, `3,353 × 49,632`) derived directly from `gse182434_lbcl_reconstructed.h5ad`. |
| `docs/audit/PHASE9B_GSE182434_ADAPTER_RECONSTRUCTION.md` | Created | This reconstruction and verification report. |

---

## 2. Adapter Design

`reconstruct_gse182434_from_geo(raw_dir, ...)` and `derive_gse182434_malignant_bcells_subset(full_adata, ...)` in `src/preprocessing/scrna_adapters.py`:

1. **Overwrite & legacy guard:** Refuses `gse182434_lbcl.h5ad`, `gse182434_lbcl_malignant_bcells.h5ad`, or any existing destination path before reading inputs; writes `.tmp.h5ad` and finalizes atomically via `os.replace`.
2. **Official source & annotation validation:** Computes SHA-256 checksums for all 4 GEO files, validates `GSE182434_cell_annotation.txt.gz` (`28,416` unique `ID`s, non-null `Patient`, `Sample`, `CellType`, `TumorNormal`, `Tissue`), and maps all `16` GSMs across `GSE182434-GPL20301_series_matrix.txt.gz` and `GSE182434-GPL24676_series_matrix.txt.gz`.
3. **Bounded-memory sparse streaming:** Streams `GSE182434_raw_count_matrix.txt.gz` in `1,000`-gene row chunks, validates exact column counts, rejects malformed rows, duplicate features, non-integer tokens, and negative counts, converts each chunk to sparse `int32` CSC, transposes to `(cells × features)` CSR (`layers["raw_counts"]`), and computes sparse `log1p(CP10k)` (`X`).
4. **Subset derivation:** `derive_gse182434_malignant_bcells_subset` slices `full_adata` strictly on `published_tissue == "DLBCL" & published_tumor_normal == "Tumor" & published_cell_type == "B cells"`, preserving cell order and counts without re-reading legacy H5ADs.

---

## 3. Sparse Parsing and Memory Strategy

- Eliminated dense `float64` full-matrix allocation (`>11.28 GB` for `28,416 × 49,632`).
- Each `1,000`-gene chunk (`~227 MB` `int64` temporary) is immediately converted to `int32` `scipy.sparse.csc_matrix`, transposed, and freed (`del dense_chunk; gc.collect()`), then stacked via `sparse.hstack(..., format="csr")`.
- Technical QC (`compute_scrna_qc_metrics` and `evaluate_doublets_and_ambient_rna`) runs natively on sparse `layers["raw_counts"]` without dropping cells.

---

## 4. Full-Dataset Reconstruction & Population Preservation

`data/processed/gse182434_lbcl_reconstructed.h5ad` retains all `28,416` cells and `49,632` features (`51,823,570` non-zero entries) with every source population intact:

| Population | Source Definition | Cells Preserved in Full H5AD | Cells in Malignant Subset |
| :--- | :--- | ---: | ---: |
| DLBCL Tumor B cells | `DLBCL`, `Tumor`, `B cells` | 3,353 | 3,353 |
| FL | `FL` (`Tumor` + `Normal`) | 10,219 | 0 |
| DLBCL non-B TME | `DLBCL`, `Tumor`, non-`B cells` | 10,932 | 0 |
| DLBCL Normal | `DLBCL`, `Normal` | 83 | 0 |
| Tonsil Normal | `Tonsil`, `Normal` | 3,829 | 0 |
| **Total** | **All 5 exhaustive categories** | **28,416** | **3,353** |

---

## 5. Subset Derivation, Metadata Provenance & Sorting Bias

- **Subset derivation:** `data/processed/gse182434_lbcl_malignant_bcells_reconstructed.h5ad` `(3353, 49632)` was derived directly from `full_adata` (`11,278,589` non-zero entries), preserving exact cell IDs and relative order.
- **Metadata provenance:** `obs` distinguishes direct `cell_annotation.txt.gz` fields (`published_cell_type`, `published_tumor_normal`, `published_coo`, `published_tissue`), official `series_matrix` fields (`gsm_accession`, `geo_platform`, `geo_sample_title`, `geo_diagnosis`, `geo_coo`, `geo_sex`, `geo_age`, `geo_cell_type_fraction`), and sample-derived fields (`sorting_fraction`, `sorting_bias_flag`).
- **Sorting bias limitation:** In the `3,353`-cell DLBCL Tumor B-cell subset, `3,323 / 3,353` (`99.1%`) derive from `CD19+/CD20+` (`*B`) sorted fractions and `30` from `*NB` fractions. This enrichment is explicitly preserved in `obs["sorting_fraction"]`, `obs["sorting_bias_flag"]`, and `uns["source_provenance"]["sorting_bias_summary"]`; RNA detection must not be interpreted as unbiased antigen prevalence or CAR-accessible surface protein positivity.

---

## 6. Data-Contract Validation

`validate_data_contract(..., expected_assay_type="scrna_seq", require_raw_counts=True)` passed on both reconstructed outputs:

- `assay_type`: `"scrna_seq"`, `value_scale`: `"log1p_cpm_normalized"`, `normalization_method`: `"library_size_1e4_log1p"`, `log_transform`: `"log1p"`, `genome_build`: `"GRCh38"`, `gene_identifier_type`: `"HGNC_symbol"`, `raw_counts_available`: `True`, `raw_counts_layer`: `"raw_counts"`, `source_accession`: `"GSE182434"`, `processing_version`: `"3.0.0"`.
- Note: Legacy downstream callers (`src/coexpression.py`, `src/statistics.py`) reading `layers["counts"]` on `gse182434_lbcl_malignant_bcells.h5ad` were left untouched per Phase 9B-2E scope.

---

## 7. Test Results

- **Targeted tests (`tests/unit/test_gse182434_sparse_adapter.py` + `tests/unit/test_phase3_preprocessing.py`):** `8` tests passed in `0.287s`.
- **Full offline test suite (`python -m unittest discover -s tests -v`):** **`105` tests passed** in `13.962s` (`0` failed, `0` skipped) — `102` previously reconciled tests + `3` new tests in `test_gse182434_sparse_adapter.py`.

---

## 8. Real-Data Parity, Peak Memory & Execution Time

| Metric | Full Reconstructed (`28,416 × 49,632`) | Malignant Subset (`3,353 × 49,632`) |
| :--- | ---: | ---: |
| Output file size (bytes) | `837,909,840` | `184,943,860` |
| Non-zero entries (`layers["raw_counts"]`) | `51,823,570` | `11,278,589` |
| Mismatches vs. legacy `layers["counts"]` | `0` | `0` |
| Maximum absolute difference | `0` | `0` |

- **Target gene totals in reconstructed full dataset:** `CD19` (`6,710` NNZ, sum `17,767`), `MS4A1` (`10,159` NNZ, sum `125,817`), `CD22` (`6,717` NNZ, sum `16,002`) — exact match to official GEO source.
- **Execution time:** `48.1s` (full reconstruction + normalization + QC + write + subset derivation).
- **Measured peak RSS (`ru_maxrss`):** `1,882.4 MB` (~`1.84 GiB`).

---

## 9. Remaining Issues & Final Verdict

- **Remaining issues:** Downstream callers and `config/dataset_manifest.yaml` remain to be wired to `layers["raw_counts"]` and the reconstructed H5ADs in a later integration phase.
- **Final Verdict:** `RECONSTRUCTION_VERIFIED` — Both the full `(28416, 49632)` dataset and derived `(3353, 49632)` DLBCL Tumor B-cell subset are reproducibly reconstructed from official GEO sources in `1.84 GiB` peak RSS with `0` count mismatches, valid data contracts, preserved source/sorting metadata, and `105 / 105` passing offline tests.
