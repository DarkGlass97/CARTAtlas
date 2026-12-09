# CARTAtlas — Reproducible Input Data Processing Workflow

## 1. Overview & Storage Policy

All raw GEO archives, reference `.h5ad` atlases, and large processed `.h5ad` files are stored outside Git (excluded via `.gitignore`) under `data/raw/` and `data/processed/`, using portable repository-relative paths only. Source integrity is verified against `config/dataset_manifest.yaml` (`schema_version: 2.0`) using SHA-256 checksums via `src/data_acquisition/geo_downloader.py` and `src/provenance.py::verify_source_file_checksums()`.

---

## 2. Mandatory 10-Field Data Contract (`src/qc/data_contract.py`)

Every processed `AnnData` object stores an explicit `data_contract` dictionary in `adata.uns["data_contract"]`:

| Field | Description |
| :--- | :--- |
| `assay_type` | `scrna_seq`, `bulk_microarray`, or `cite_seq` |
| `value_scale` | `raw_counts`, `log1p_cpm_normalized`, `log1p_normalized`, `log2_ratio_normalized`, or `log2_intensity_normalized` |
| `normalization_method` | Exact method (e.g., `library_size_1e4_log1p`, `agilent_gpl6480_normalized_log_ratio`) |
| `log_transform` | `none`, `log1p`, `log2`, or `log10` |
| `genome_build` | `GRCh38` or `hg19_gpl6480` |
| `gene_identifier_type` | `HGNC_symbol` or `Ensembl_gene_id` |
| `raw_counts_available` | Boolean (`True` for scRNA-seq with raw counts; `False` for microarray) |
| `raw_counts_layer` | Layer name (`"raw_counts"`) when `raw_counts_available=True`, else `None` |
| `source_accession` | Registered dataset or reference atlas ID |
| `processing_version` | Pipeline processing version (`3.0.0`) |

**Fail-Fast Scale Enforcement:** `validate_data_contract()` never guesses an expression scale from numerical matrix values and raises `ValueError` if any field is missing, inconsistent, or incompatible with the requested analysis.

---

## 3. Accession-Specific Input Adapters (`src/preprocessing/`)

### 3.1 `GSE182434` (`src/preprocessing/scrna_adapters.py::preprocess_gse182434`)
* **Input Format:** Tab-delimited raw count matrix (`GSE182434_raw_count_matrix.txt.gz`) + cell annotation table (`GSE182434_cell_annotation.txt.gz`).
* **Identifier & Fraction Handling:** Validates `ID`, `Sample`, and `Patient`; records `sorting_fraction` (`CD19+CD20+` for `*B` vs. `CD19-CD20-` for `*NB`) and `timepoint="not_specified_in_geo_metadata"`; preserves `published_CellType`, `published_TumorNormal`, `published_COO`, and `published_Tissue`.
* **Storage:** Raw counts preserved in `adata.layers["raw_counts"]`; `log1p(CP10k)` normalized expression in `adata.X`.

### 3.2 `GSE130116` (`src/preprocessing/scrna_adapters.py::preprocess_gse130116`)
* **Input Format:** 10x Genomics `3' v2` sparse matrix (`barcodes.tsv.gz`, `features.tsv.gz`, `series_matrix.txt.gz`).
* **Identifier & Fraction Handling:** Records `patient_id`, `timepoint` (`Diagnosis`, `Remission`, `Relapse`, `Healthy_Control`), and `sorting_fraction` (`1:5_CD19+_to_CD19-CD45+` for B-ALL vs. `CD45+` for healthy BM).
* **Storage:** Raw counts preserved in `adata.layers["raw_counts"]`; `log1p(CP10k)` normalized expression in `adata.X`.

### 3.3 Normal B-Cell Developmental References (`preprocess_normal_bcell_reference`)
* **Supported Sources:** `JARDINE_2021_FETAL_BM_ATLAS` and `KING_2021_TONSIL_BCELL_ATLAS`.
* **Handling:** Preserves `published_stage_label` and `donor_id` without altering published cell annotations, and attaches an explicit `data_contract`.

### 3.4 `GSE32018` Microarray Adapter (`src/preprocessing/microarray_adapter.py::preprocess_gse32018_microarray`)
* **Input Format:** Normalized `GPL6480` Agilent 4x44K `log2`-ratio series matrix (`GSE32018_series_matrix.txt.gz`) + platform annotation (`GPL6480.annot.gz`).
* **Scale & Probe Handling:** Preserves original `log2_ratio_normalized` scale (`raw_counts_available=False`, `raw_counts_layer=None`); excludes ambiguous/multi-gene (`///`) probes; collapses duplicate probes mapping to the same HGNC gene symbol by mean while recording full counts in `adata.uns["probe_mapping_audit"]`; preserves `MCL` tumor vs. `normal_lymph_node` / `reactive_tonsil` control metadata.
