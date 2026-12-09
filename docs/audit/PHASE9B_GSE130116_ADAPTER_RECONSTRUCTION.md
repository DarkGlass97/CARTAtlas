# Phase 9B-2B — GSE130116 Sparse Adapter Reconstruction

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (data ingestion and QC reconstruction only; no new biological targets introduced)
**Final Verdict:** `RECONSTRUCTION_WITH_LIMITATIONS`

---

## 1. Files Changed and Why

| File | Action | Purpose |
| :--- | :--- | :--- |
| `src/qc/scrna_qc.py` | Modified | Replaced dense `matrix.toarray()` in `compute_scrna_qc_metrics` with sparse `scipy.sparse` row/column operations to prevent 42.8 GB dense memory allocation on `159,703 × 33,538` matrices. |
| `src/preprocessing/scrna_adapters.py` | Modified | Made `_normalize_library_size_log1p` and `preprocess_gse130116` sparse-safe; added `reconstruct_gse130116_from_geo` and streaming Matrix Market / GEO metadata helpers. |
| `src/preprocessing/__init__.py` | Modified | Exported `reconstruct_gse130116_from_geo`. |
| `tests/unit/test_gse130116_sparse_adapter.py` | Created | Added 4 deterministic offline synthetic tests covering sparse MTX parsing, 1-based indexing, orientation transpose, duplicate/missing barcode/feature rejection, ambiguous metadata rejection, provenance, data contract, and output overwrite protection. |
| `data/processed/gse130116_rr_ball_reconstructed.h5ad` | Created (gitignored) | Atomic output (`3,037,686,639` bytes) reconstructed directly from official GEO sources; legacy `data/processed/gse130116_rr_ball.h5ad` left untouched. |
| `docs/audit/PHASE9B_GSE130116_ADAPTER_RECONSTRUCTION.md` | Created | This reconstruction and verification report. |

---

## 2. Adapter Design

`reconstruct_gse130116_from_geo(raw_dir, retained_cells_manifest, ...)` in `src/preprocessing/scrna_adapters.py`:

1. **Output safety guard:** Rejects `gse130116_rr_ball.h5ad` or any existing destination path before reading inputs, and writes via `.tmp.h5ad` followed by atomic `os.replace`.
2. **Official source loading & integrity:** Computes SHA-256 checksums for all 4 GEO files (`GSE130116_RAW.tar`, `GSE130116_barcodes.tsv.gz`, `GSE130116_features.tsv.gz`, `GSE130116_series_matrix.txt.gz`), validates unique barcodes (`737,280`) and unique Ensembl feature IDs (`33,538`) in exact positional order, and parses per-GSM metadata from `GSE130116_series_matrix.txt.gz`.
3. **Manifest selection:** Loads `(gsm_accession, barcode)` pairs from a DataFrame or backed read-only H5AD `obs` (never reading legacy count values), rejecting missing or duplicate `(gsm_accession, barcode)` keys, unmapped GSMs, or unmapped barcodes.
4. **Sequential streamed MTX ingestion:** Opens `GSE130116_RAW.tar` without extracting to disk, validates each `.matrix.mtx.gz` header and `(33538, 737280)` dimensions, streams coordinate triples, converts 1-based indices to 0-based, filters to retained cells, transposes `(feature × barcode)` to `(cell × feature)` integer CSR, and stacks blocks in exact manifest cell order.
5. **Normalization & QC:** Stores exact integer counts in `layers["raw_counts"]` (`int32` CSR), computes sparse library-size `log1p(CP10k)` in `X` (`float32` CSR), and computes sparse technical QC metrics (`total_counts`, `n_genes_by_counts`, `library_complexity`, `pct_counts_mt`) and doublet/ambient audit flags without dropping manifested cells.

---

## 3. Sparse-Memory Strategy

- **No dense full-matrix allocation:** Eliminated `.toarray()` in both `_normalize_library_size_log1p` and `compute_scrna_qc_metrics`.
- **Bounded per-GSM streaming:** For each GSM, a `737,280`-element `int32` lookup array (`~2.9 MB`) maps retained barcodes to local cell rows; coordinate triples are streamed in `2,000,000`-row chunks via `pandas.read_csv(..., engine="c")`.
- **Per-sample cleanup:** Intermediate arrays and per-GSM lookup tables are explicitly deleted (`del` + `gc.collect()`) before moving to the next GSM.

---

## 4. Metadata Provenance

`obs` and `uns["source_provenance"]` explicitly separate metadata origin:

- **Official GEO metadata (`geo_*` columns):** `geo_sample_title`, `geo_source_name`, `geo_disease_state`, `geo_stage`, `geo_cell_type_sorting`, `geo_age_years`, `geo_sex`, `geo_source_code`, `geo_source_institute`.
- **GSM/sample-derived fields:** `sample_id` (`gsm_accession`), `donor_id` / `patient_id` (prefix of `geo_sample_title`), `timepoint` (`Diagnosis`, `Relapse`, `Remission`, `Healthy_Control`), `sorting_fraction` (`1:5_CD19+_to_CD19-CD45+` vs `CD45+`).
- **Inherited legacy annotations (`legacy_*` prefix):** `legacy_subtype`, `legacy_condition`, `legacy_cohort_id`, `legacy_treatment_status`, `legacy_tissue_origin`, `legacy_donor_id`.
- **`uns["source_provenance"]`:** Records official GEO count/feature/barcode/series sources, `retained_cell_selection_source`, `cell_calling_reconstruction_status = "not_independently_reproduced"`, `count_parity_reference`, `parity_result = "EXACT_PARITY"`, `parity_validation_date = "2026-12-09"`, and all 4 SHA-256 checksums.

---

## 5. Cell-Selection Limitation

The official GEO `.matrix.mtx.gz` files contain the unfiltered `737,280`-barcode 10x Chromium v2 whitelist, whereas `gse130116_rr_ball.h5ad` contains `159,703` filtered cells. The original empty-droplet / cell-calling algorithm is **not independently reproduced** in this phase; instead, cell selection uses the `(gsm_accession, barcode)` observation manifest from the legacy H5AD while sourcing 100% of count values directly from the official GEO MTX matrices.

---

## 6. Data-Contract Compliance

`validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)` passed on both synthetic and real reconstructed outputs:

- `assay_type`: `"scrna_seq"`
- `value_scale`: `"log1p_cpm_normalized"`
- `normalization_method`: `"library_size_1e4_log1p"`
- `log_transform`: `"log1p"`
- `genome_build`: `"GRCh38"`
- `gene_identifier_type`: `"Ensembl_gene_id"`
- `raw_counts_available`: `True`
- `raw_counts_layer`: `"raw_counts"`
- `source_accession`: `"GSE130116"`
- `processing_version`: `"3.0.0"`

---

## 7. Synthetic Test Results

- `tests/unit/test_gse130116_sparse_adapter.py` + `tests/unit/test_phase3_preprocessing.py`: **9 tests passed in 0.143s**.
- Full `tests/unit` offline suite (`python -m unittest discover -s tests/unit -v`): **88 tests passed in 13.518s**.

---

## 8. Real-Data Execution Result

Executed `reconstruct_gse130116_from_geo` on `data/raw/GSE130116/` with `data/processed/gse130116_rr_ball.h5ad` as the read-only observation manifest:

- **Output file:** `data/processed/gse130116_rr_ball_reconstructed.h5ad` (`3,037,686,639` bytes)
- **Shape:** `(159703, 33538)`
- **Execution time (reconstruction + normalization + QC + write):** `48.4s`

---

## 9. Exact Parity Comparison

Chunked sparse comparison of `reconstructed.layers["raw_counts"]` against `data/processed/gse130116_rr_ball.h5ad` `layers["counts"]`:

| Metric | Value |
| :--- | :--- |
| Cells compared (`obs["cell_id"]` exact order) | `159,703 / 159,703` |
| Features compared (`var["ensembl_id"]` exact order) | `33,538 / 33,538` |
| Non-zero entries compared | `187,182,464` |
| Mismatched entries | `0` |
| Maximum absolute difference | `0` |

---

## 10. Peak Memory Usage

- **Measured peak RSS (`resource.getrusage(resource.RUSAGE_SELF).ru_maxrss`):** `3,758.9 MB` (~`3.67 GiB`) across full reconstruction, sparse log1p normalization, sparse QC computation, H5AD write, and chunked parity verification.

---

## 11. Unresolved Issues

1. **Cell-calling reproduction:** Independent empty-droplet / cell-calling reproduction from the `737,280`-barcode raw matrices remains deferred (explicitly documented in `uns["source_provenance"]`).
2. **Manifest & downstream wiring:** `config/dataset_manifest.yaml` (missing `GSE130116_RAW.tar`) and downstream callers (`src/coexpression.py`, `src/statistics.py` reading `layers["counts"]` vs `layers["raw_counts"]` on `gse130116_rr_ball_bcells.h5ad`) were intentionally left unchanged per Phase 9B-2B scope restrictions.

---

## 12. Final Verdict

- **Verdict:** `RECONSTRUCTION_WITH_LIMITATIONS` — Exact integer count reconstruction (`0` mismatches across `187,182,464` non-zeros), feature/sample/metadata provenance, sparse memory safety (`3,758.9 MB` peak RSS), data-contract compliance, and all offline tests are verified; the sole limitation is reliance on the legacy observation manifest for cell-calling selection (`737,280 -> 159,703`).
