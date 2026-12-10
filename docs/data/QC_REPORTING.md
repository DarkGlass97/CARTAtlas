# CARTAtlas — Quality Control Reporting Specification

## 1. scRNA-seq Technical QC (`src/qc/scrna_qc.py`)

### 1.1 Per-Cell & Per-Sample Metrics (`compute_scrna_qc_metrics`)
Computed strictly from raw counts (`adata.layers["raw_counts"]`):
* `total_counts`: Total UMI/read counts per cell.
* `n_genes_by_counts`: Number of detected genes (`count > 0`) per cell.
* `library_complexity`: `n_genes_by_counts / total_counts` per cell.
* `pct_counts_mt`: Percentage of counts mapping to `MT-` genes. Explicitly tagged `pct_counts_mt_role = "technical_qc_only"` and never used as a biological target.
* `adata.uns["per_sample_qc_summary"]`: Per-sample cell count and medians for `total_counts`, `n_genes_by_counts`, `library_complexity`, and `pct_counts_mt`.

### 1.2 Doublet & Ambient RNA Evaluation (`evaluate_doublets_and_ambient_rna`)
* **Doublet Screening:** Evaluates upper-tail MAD outliers on `total_counts` and `n_genes_by_counts` per sample when `cell_count >= min_cells_for_doublet_eval` (`evaluated_mad_outlier_screen`); otherwise explicitly records `"not_evaluated_insufficient_cells"`.
* **Ambient RNA:** When raw unfiltered empty-droplet matrices are absent (`raw_droplet_matrix_available=False`, as in `GSE182434` and `GSE130116` processed GEO matrices), explicitly records `ambient_rna_status = "not_evaluated_empty_droplets_unavailable"` without fabricating contamination estimates.

### 1.3 Filtering Audit (`apply_qc_filtering`)
Every filtering run records `adata.uns["qc_filtering_audit"]`:
* `cells_before_filtering`
* `cells_failed_min_genes`
* `cells_failed_min_counts`
* `cells_failed_max_pct_mt`
* `cells_flagged_doublets`
* `cells_after_filtering`
* Applied `thresholds` (`min_genes`, `min_counts`, `max_pct_mt`, `drop_doublets`).

---

## 2. Microarray Probe-Mapping Audit (`src/preprocessing/microarray_adapter.py`)

For `GSE32018` (`GPL6480`), `adata.uns["probe_mapping_audit"]` records:
* `total_probes_in_matrix`
* `ambiguous_or_unmapped_probes_excluded` (empty, `---`, or multi-gene `///` / `;` mappings)
* `unambiguous_probes_retained`
* `duplicate_genes_count` and `duplicate_genes`
* `duplicate_probe_rows_collapsed_by_median`
* `unique_hgnc_genes_exported`
* Verified target probes (`CD19`: `A_23_P113572`; `MS4A1`: `A_23_P116371`; `CD22`: `A_23_P209055`, `A_23_P351286`, `A_24_P254106`).
