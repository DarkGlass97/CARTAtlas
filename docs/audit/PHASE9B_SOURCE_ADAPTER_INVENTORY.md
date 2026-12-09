# CARTAtlas — Phase 9B-1 Real Data Source and Adapter Readiness Audit

**Audit Date:** 2026-12-09  
**Branch:** `phase9-release-remediation`  
**HEAD Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`  
**Strict Biological Scope:** `CD19`, `MS4A1` (`CD20`), and `CD22` **ONLY**  
**Audit Mode:** Non-destructive inventory & readiness assessment (zero code, config, data, or report edits)  
**Baseline Documents Reviewed:** `docs/audit/PHASE9_RECOVERY_BASELINE.md`, `docs/audit/PHASE9_RELEASE_READINESS_AUDIT.md`

---

## 1. Repository-State Snapshot

Confirmed prior to and during inspection:

- **Active Branch:** `phase9-release-remediation` (tracking nothing; branched cleanly from `main` at `ed37702`).
- **HEAD Commit:** `ed37702ba37fc7f00904662152135a324680b0b7` (`chore(rebrand): rename project references and Git remote from GenoQC to CARTAtlas`).
- **Remote (`origin`):** `https://github.com/DarkGlass97/CARTAtlas.git` (`fetch`, `push`).
- **Working Tree State:** Preserved verbatim from Phase 9A (`27` modified tracked files, `66` pre-Phase-9B-1 untracked files / `52` collapsed `git status --short` entries, `0` staged files, `84` gitignored files, `0` stashes). Neither `PHASE9_RECOVERY_BASELINE.md` nor `PHASE9_RELEASE_READINESS_AUDIT.md` was modified.

---

## 2. Complete Inventory of All 14 H5AD Files

All `14` `.h5ad` files on disk (`12` under `data/processed/`, `2` under `data/raw/bcell_reference/`) were inspected via read-only backed AnnData and `h5py` dataset sampling without modifying or loading full dense matrices into memory.

| # | Path | Size (MB) | Shape (`obs × var`) | `X` Scale & Dtype | `layers` / `raw.X` | `obsm` Keys | `uns` Keys | Key Metadata (`obs`) | Artifact Class & Provenance Traceability |
| :-: | :--- | :---: | :---: | :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | `data/processed/bcell_development_reference_combined.h5ad` | 4.51 | `29,255 × 30` | CSR `float32`, non-int (`0.10–5.27`), normalized subset | `layers=[]`, `raw=None` | `[]` | `[]` | `bcell_stage`, `donor_id` (9), `tissue_origin` (2), `study_id`, `source_cell_label` | **Legacy intermediate combined** (`30` mixed markers incl. non-targets `ROR1`/`SOX11`); superseded; untraceable to Phase 3 |
| 2 | `data/processed/gse130116_healthy_bm_bcells.h5ad` | 28.49 | `2,664 × 33,538` | CSR `float32`, non-int (`0.72–7.96`), `log1p` | `layers['counts']` & `raw.X` (`2.97M` nnz, integer-valued `float32`, `1–794` sample) | `[]` | `dataset_accession`, `log1p`, `qc_thresholds` | `cell_id`, `donor_id` (`HEALTHY001–004`), `gsm_accession` (4), `sample_title`, `subtype`, `treatment_status`, `condition`, `tissue_origin`, `bcell_stage`, QC cols | **Legacy processed subset** (from #3); lacks `raw_counts`, `data_contract`, `sorting_fraction` |
| 3 | `data/processed/gse130116_rr_ball.h5ad` | 1,373.93 | `159,703 × 33,538` | CSR `float32`, non-int (`0.31–7.08`), `log1p` | `layers['counts']` & `raw.X` (`187.18M` nnz, integer-valued `float32`, `1–1440` sample) | `[]` | `dataset_accession`, `log1p`, `qc_thresholds` | `cell_id` (`GSM*_barcode`), `donor_id` (11), `gsm_accession` (24), `subtype` (3), `treatment_status` (4), `condition` (2), `tissue_origin`, QC cols | **Legacy processed cohort**; holds the **only on-disk `159,703`-cell integer count matrix**; raw `.mtx.gz` absent from `data/raw/GSE130116/` |
| 4 | `data/processed/gse130116_rr_ball_bcells.h5ad` | 334.08 | `28,073 × 33,538` | CSR `float32`, non-int (`0.25–7.08`), `log1p` | `layers['counts']` & `raw.X` (`45.89M` nnz, integer-valued `float32`, `1–608` sample) | `[]` | `dataset_accession`, `log1p`, `qc_thresholds` | Same 12 cols as #3; `leukemia` `25,409` + `healthy_control` `2,664` across `24` GSMs / `11` donors | **Legacy active Phase 4/5 input**; derived from #3; lacks `raw_counts`, `data_contract`, `sorting_fraction` |
| 5 | `data/processed/gse130116_rr_ball_tme_tcells.h5ad` | 380.03 | `53,697 × 33,538` | CSR `float32`, non-int (`0.36–8.15`), `log1p` | `layers['counts']` & `raw.X` (`51.55M` nnz, integer-valued `float32`, `1–528` sample) | `[]` | `dataset_accession`, `log1p`, `qc_thresholds` | Same 12 cols as #3; `7` B-ALL donors, `20` GSMs, `condition='leukemia'` | **Legacy processed TME subset** (from #3); lacks `raw_counts`, `data_contract` |
| 6 | `data/processed/gse182434_lbcl.h5ad` | 373.93 | `28,416 × 49,632` | CSR `float32`, non-int (`0.22–7.07`), `log1p(CP10k)` | `layers['counts']` & `raw.X` (`51.82M` nnz, integer-valued `float32`, `1–1255` sample) | `[]` | `dataset_accession`, `log1p`, `normalization`, `provenance_note` | `cell_id`, `donor_id` (8), `sample_id` (16), `published_*`, `gsm_accession` (16), `geo_*`, `sex`, `age`, `condition`, `subtype`, `bcell_stage`, QC cols | **Legacy processed cohort**; traceable cell-for-cell to `GSE182434_raw_count_matrix.txt.gz` & `cell_annotation.txt.gz`; lacks `raw_counts`, `data_contract`, `sorting_fraction` |
| 7 | `data/processed/gse182434_lbcl_malignant_bcells.h5ad` | 84.88 | `3,353 × 49,632` | CSR `float32`, non-int (`0.22–8.51`), `log1p(CP10k)` | `layers['counts']` & `raw.X` (`11.28M` nnz, integer-valued `float32`, `1–1845` sample) | `[]` | `dataset_accession`, `log1p`, `normalization`, `provenance_note` | Same 21 cols as #6; strictly `DLBCL` `Tumor` `B cells` (`2,526` ABC + `827` GCB; `0` FL) | **Legacy active Phase 4/5 input**; exact raw UMI match (`max diff = 0.0`) verified vs raw GEO file; lacks `raw_counts`, `data_contract`, `sorting_fraction` |
| 8 | `data/processed/gse182434_lbcl_tme_tcells.h5ad` | 122.71 | `10,004 × 49,632` | CSR `float32`, non-int (`0.69–6.44`), `log1p(CP10k)` | `layers['counts']` & `raw.X` (`16.36M` nnz, integer-valued `float32`, `1–266` sample) | `[]` | `dataset_accession`, `log1p`, `normalization`, `provenance_note` | Same 21 cols as #6; `4` DLBCL donors (`CD8`/`CD4`/`Tregs`/`TFH`) | **Legacy processed TME subset** (from #6); lacks `raw_counts`, `data_contract` |
| 9 | `data/processed/gse182434_normal_bcell_atlas.h5ad` | 25.05 | `1,766 × 49,632` | CSR `float32`, non-int (`0.71–6.52`), `log1p(CP10k)` | `layers['counts']` & `raw.X` (`2.61M` nnz, integer-valued `float32`, `1–327` sample) | `[]` | `dataset_accession`, `log1p`, `normalization`, `provenance_note` | Same 21 cols as #6; `T2` (`1,683`: `20` Plasma Cell + `1,663` coarse B) + `DLBCL002` (`83` Normal B) | **Legacy active Phase 6 subset** (`Tonsil_T2` `Plasma Cell` `n=20`); lacks `raw_counts`, `data_contract` |
| 10 | `data/processed/gse184031_mcl_tme.h5ad` | 118.57 | `5,849 × 33,538` | CSR `float32`, non-int (`0.36–8.50`), `log1p` | `layers['counts']` & `raw.X` (`16.21M` nnz, integer-valued `float32`, `1–10882` sample) | `[]` | `dataset_accession`, `depletion_caveat`, `log1p` | `cell_id`, `donor_id` (4), `gsm_accession` (4), `age`, `sex`, `subtype`, `treatment_status`, `tissue_origin`, QC cols | **Legacy processed cohort (`excluded`)**; traceable to `GSE184031_RAW.tar`; lacks `raw_counts`, `data_contract` |
| 11 | `data/processed/gse184031_mcl_tme_tcells.h5ad` | 27.71 | `1,496 × 33,538` | CSR `float32`, non-int (`0.16–7.98`), `log1p` | `layers['counts']` & `raw.X` (`3.28M` nnz, integer-valued `float32`, `1–6026` sample) | `[]` | `dataset_accession`, `depletion_caveat`, `log1p` | Same 13 cols as #10 (`4` Stage IV MCL donors) | **Legacy processed TME subset** (`tme_only_mode`); lacks `raw_counts`, `data_contract` |
| 12 | `data/processed/gse32018_mcl_bulk.h5ad` | 3.81 | `37 × 19,528` | Dense `float32`, signed log ratios (`-7.36` to `7.49` sample; `-10.42` to `10.72` full) | `layers=[]`, `raw=None` | `[]` | `dataset_accession`, `platform`, `value_type` | `sample_title`, `histology_prefix`, `tissue_char`, `condition`, `subtype`, `tissue_origin`, `donor_id` (37), `treatment_status`, `cohort_id` | **Legacy active Phase 4 input**; matches `GSE32018_series_matrix.txt.gz` with **median** collapse on duplicate probes (`CD22` differs from adapter `mean` by `0.804`); lacks `data_contract`, `probe_mapping_audit` |
| 13 | `data/raw/bcell_reference/jardine2021_fetal_bm_citeseq.h5ad` | 170.20 | `8,978 × 35,469` | CSR `float32`, non-int (`log1p(CPM)` ~`1e6` row sum) | `layers=[]`; **`raw.X`** CSR `float32` (`22.13M` nnz, integer-valued `1–9791` sample) | `['X_umap']` | `13` keys incl. `antibody.X`, `antibody_features`, `antibody_raw.X`, `schema_version='7.1.0'` | `21` cols incl. `donor_id` (`'pooled'`), `cell.labels` (32), `cell_type` (28), `tissue` (`'bone marrow'`), `development_stage` (`'fifth LMP month stage'`), `sex` | **CELLxGENE upstream object** (hybrid normalized `X` + raw UMI `.raw.X` + `198`-plex ADT in `uns`); lacks `data_contract` |
| 14 | `data/raw/bcell_reference/king2021_tonsil_bcells.h5ad` | 214.37 | `25,728 × 19,517` | CSR `float32`, non-int (`log1p(CP10k)` ~`1e4` row sum) | `layers=[]`; **`raw.X`** CSR `float32` (`42.28M` nnz, integer-valued `1–572` sample) | `['X_pca', 'X_umap']` | `7` keys (`citation`, `schema_version='7.1.0'`, `title`, etc.) | `58` cols incl. `donor_id` (7), `Sample` (`*_Total` & `*_MBC`, 13), `author_cell_type` (12), `cell_type` (7), `development_stage` (4 ages), `tissue` (`'tonsil'`) | **CELLxGENE upstream object** (hybrid normalized `X` + raw UMI `.raw.X`); lacks `data_contract` |

**Cross-cutting observation:** Zero of the `14` `.h5ad` files have `uns["data_contract"]` or `layers["raw_counts"]`. Every `data/processed/*.h5ad` scRNA file (`#2–#11`) was created pre-Phase-3 (`09:41–11:17 UTC`) with `layers["counts"]` and `raw.X`, whereas both `data/raw/bcell_reference/*.h5ad` files (`#13–#14`) are upstream CELLxGENE downloads containing author-normalized `X` alongside integer `.raw.X`.

---

## 3. Original-Source File Inventory (`data/raw/`)

| Dataset / Resource | Available Local Files (`data/raw/...`) | Expression / Count Matrix Completeness | Scale & Metadata Observed in Source Files | Unambiguous Link to Processed H5AD? |
| :--- | :--- | :--- | :--- | :--- |
| **`GSE182434`** (`LBCL`) | `GSE182434_raw_count_matrix.txt.gz` (`56M`), `GSE182434_cell_annotation.txt.gz` (`174K`), `GSE182434-GPL20301_series_matrix.txt.gz` (`3.2K`), `GSE182434-GPL24676_series_matrix.txt.gz` (`2.9K`) | **Complete** (`49,632` unique genes × `28,416` cells; integer counts) + `28,416 × 7` annotation table | Integer UMIs; `ID`, `Patient` (`8`), `Sample` (`16`: `*B` / `*NB`), `CellType`, `TumorNormal`, `COO` (`ABC`/`GCB`), `Tissue` (`DLBCL`/`FL`/`Tonsil`) | **Yes.** Exact `0.000000e+00` count match verified on `CD19`/`MS4A1`/`CD22` vs `gse182434_lbcl_malignant_bcells.h5ad::layers["counts"]` |
| **`GSE32018`** (`MCL`) | `GSE32018_series_matrix.txt.gz` (`27M`), `GPL6480.annot.gz` (`7.0M`) *(Note: `GSE32018_RAW.tar` not downloaded)* | **Complete processed matrix** (`41,108` probes × `127` GEO samples: `24` MCL, `7` LN, `6` Reactive Tonsils, `90` other NHL) | `!Sample_data_processing`: `"Agilent Feature Extraction Software (version 9.0) was used for background subtraction and LOWESS normalization."` (`GE2-v5_95_Feb07` 2-color). Matrix values are signed continuous log ratios (`-10.42` to `+10.72`); exact log base (`log2`) declared via pipeline manifest, not explicitly named in series matrix text | **Partial/Method Divergence.** `CD19` (`A_23_P113572`) & `MS4A1` (`A_23_P116371`) match `gse32018_mcl_bulk.h5ad` to `<5e-7`, **but `CD22` has 3 probes** where the H5AD used `median` (`diff=1.74e-7`) rather than adapter `mean` (`diff=0.804`) |
| **`GSE130116`** (`R/R B-ALL`) | `GSE130116_series_matrix.txt.gz` (`4.2K`), `GSE130116_barcodes.tsv.gz` (`2.4M`), `GSE130116_features.tsv.gz` (`298K`) | **Partial — Metadata & Barcode Whitelist Only (`NO .mtx.gz`)** (`series_matrix` table is empty; `barcodes.tsv.gz` has `737,280` `-1` whitelist barcodes; `features.tsv.gz` has `33,538` genes) | `!Series_supplementary_file` points to missing `GSE130116_RAW.tar` (`*matrix.mtx` per GSM). `series_matrix` retains all `24` GSM titles (`ETV001–005`, `PH001–002`, `HEALTHY001–004`), Stage (`Diagnosis`/`Relapse`/`Remission`), and `1:5 CD19+:CD19-CD45+` vs `CD45+` sorting annotations | **Indirect Only.** `33,538` Ensembl IDs & `24` GSMs match legacy `gse130116_rr_ball*.h5ad`, which is currently the **only on-disk location** of the `159,703`-cell integer count matrix |
| **`GSE184031`** (`MCL` TME, `excluded`) | `GSE184031_RAW.tar` (`63M`, 4× 10x triplets: `barcodes`, `features`, `matrix.mtx.gz`), `GSE184031_series_matrix.txt.gz` (`2.8K`) | **Complete** (`4` Stage IV MCL `CD19`-depleted PBMC raw 10x matrices) | `GSM5576228`, `GSM5576230`, `GSM5576232`, `GSM5576233`; raw sparse counts aligned to `33,538` features | **Yes** (`gse184031_mcl_tme.h5ad` `5,849` cells; `tcells` `1,496` cells) |
| **`GSE132509`** (Pediatric Ref.) | *None locally* | **Absent** (`pending_download`) | Documented in `config/dataset_manifest.yaml` (`11` samples: `8` ALL + `3` healthy PBMMC) | **No** |
| **`Jardine 2021`** (`Fetal BM`) | `data/raw/bcell_reference/jardine2021_fetal_bm_citeseq.h5ad` (`162M`) | **Complete hybrid CELLxGENE file** (`X` normalized `log1p(CPM)`; integer UMI counts in `.raw.X`; `198`-plex ADT in `uns`) | `donor_id='pooled'`, `tissue='bone marrow'`, `development_stage='fifth LMP month stage'`, `32` `cell.labels` | Direct file (never run through `preprocess_normal_bcell_reference()`) |
| **`King 2021`** (`Pediatric Tonsil`) | `data/raw/bcell_reference/king2021_tonsil_bcells.h5ad` (`204M`) | **Complete hybrid CELLxGENE file** (`X` normalized `log1p(CP10k)`; integer UMI counts in `.raw.X`; `.uns` has no ADT) | `7` donors (`BCP2–BCP9`), `13` `Sample` IDs (`*_Total` & `*_MBC`), `4` ages (`3/5/6/9 yr`), `12` `author_cell_type` labels | Direct file (never run through `preprocess_normal_bcell_reference()`) |
| **RefSeq / GTEx / HPA / Variants** | `data/raw/{CD19,MS4A1,CD22}_*_raw.fasta`, `ncbi_metadata.csv`, `data/raw/reference/{gtex_normal_tissue_tpm,hpa_v26_three_targets_protein}.csv`, `phase7_*.csv.gz` | Complete for their non-H5AD domains | `GTEx v10` (`9` tissues only), `HPA v26.0` (`293` rows), `AlphaMissense` (`32,300`), `AlphaGenome AVI` (`9,000`) | Direct tabular/FASTA inputs (H5AD adapters `NOT_APPLICABLE`) |

---

## 4. Dataset-to-Source-to-Adapter Mapping & Codebase Reality Check

- **Module Path Correction:** The prompt cited `src/preprocessing/data_contract.py`, which **does not exist**. The actual contract module is **`src/qc/data_contract.py`** (`validate_data_contract`, `attach_data_contract`, `REQUIRED_DATA_CONTRACT_FIELDS`), paired with `src/qc/scrna_qc.py`.
- **Actual Adapter Registry (`src/preprocessing/`):**
  - `GSE182434` -> `src/preprocessing/scrna_adapters.py::preprocess_gse182434(count_matrix_df, cell_annotation_df, ...)`
  - `GSE130116` -> `src/preprocessing/scrna_adapters.py::preprocess_gse130116(raw_adata, ...)`
  - `GSE32018` -> `src/preprocessing/microarray_adapter.py::preprocess_gse32018_microarray(expr_df, probe_annot_df, sample_meta_df, ...)`
  - `Jardine 2021` / `King 2021` (and potentially `GSE182434_Tonsil_T2`) -> `src/preprocessing/scrna_adapters.py::preprocess_normal_bcell_reference(adata, ...)`
  - `GSE184031` -> **No adapter implemented** (`excluded` / `tme_only_mode`).
  - `GSE132509` -> **No adapter implemented** (`pending_download`).
- **Downstream Enforcement Gap:** `grep` across all of `src/` and `tests/` confirms `validate_data_contract()` is **never called** by `src/statistics.py`, `src/coexpression.py`, `src/development_atlas.py`, `src/disease_analysis.py`, `src/safety_immunology.py`, or `src/antigen_escape.py`. All downstream pipelines read `.h5ad` files directly (`ad.read_h5ad`) using legacy contracts (`layers["counts"]`, default `sorting_fraction_source='gse130116_protocol_default'`, etc.).

---

## 5. Modality-Specific Data-Contract Assessment

`src/qc/data_contract.py` enforces 10 required fields: `assay_type` (`scrna_seq`, `bulk_microarray`, `cite_seq`), `value_scale`, `normalization_method`, `log_transform`, `genome_build`, `gene_identifier_type`, `raw_counts_available`, `raw_counts_layer`, `source_accession`, `processing_version`.

1. **Count-Based scRNA-seq (`GSE182434`, `GSE130116`, `Jardine/King .raw.X`):**
   - `preprocess_gse182434` and `preprocess_gse130116` populate `layers["raw_counts"]` with unmodified input counts (`raw_counts_available=True`, `raw_counts_layer="raw_counts"`) and `adata.X` with `log1p(CP10k)`.
   - **Contract Gap:** Currently zero active scRNA `.h5ad` files on disk have `layers["raw_counts"]` or `uns["data_contract"]`. Any remediation **must** source `layers["raw_counts"]` strictly from verified integer count matrices (`GSE182434_raw_count_matrix.txt.gz`, `.raw.X` in Jardine/King, or `GSE130116` integer counts—never reverse-transforming normalized `X`).
2. **Bulk Microarray (`GSE32018`):**
   - `preprocess_gse32018_microarray` correctly preserves continuous `log2` ratios (`assay_type="bulk_microarray"`, `value_scale="log2_ratio_normalized"`, `normalization_method="agilent_gpl6480_normalized_log_ratio"`, `log_transform="log2"`, `genome_build="hg19_gpl6480"`, `gene_identifier_type="HGNC_symbol"`, `raw_counts_available=False`, `raw_counts_layer=None`), and logs full probe counts (`total_probes_in_matrix`, `ambiguous_or_unmapped_probes_excluded`, `duplicate_genes`, etc.) in `uns["probe_mapping_audit"]`. Missing `raw_counts` is **proper** for microarray data.
3. **CITE-seq / Embedded ADT (`Jardine 2021`):**
   - `ALLOWED_ASSAY_TYPES` already permits `"cite_seq"`, **but** `preprocess_normal_bcell_reference()` hardcodes default `assay_type="scrna_seq"`, `normalization_method="cellxgene_author_normalized"`, `raw_counts_available=False`, and has no `uns["antibody*"]` or `obsm["protein"]` contract preservation or shape-alignment verification.

---

## 6. GSE130116 Source Reconstruction Assessment

- **What Exists in `data/raw/GSE130116/`:** Only `GSE130116_series_matrix.txt.gz` (`24` GSM metadata records; **empty expression table**), `GSE130116_barcodes.tsv.gz` (`737,280` canonical 10x Chromium 3' v2 whitelist barcodes ending `-1`), and `GSE130116_features.tsv.gz` (`33,538` Ensembl/symbol features).
- **What Is Missing:** `GSE130116_RAW.tar` (named in `GSE130116_series_matrix.txt.gz::!Series_supplementary_file`)—which contains the 24 per-GSM `*matrix.mtx*` sparse count matrices—is **absent** from `data/raw/GSE130116/` and omitted from `config/dataset_manifest.yaml::datasets.GSE130116.downloaded_file_urls` and `source_files`.
- **Where the Count Matrix Currently Resides:** A complete, QC-filtered sparse integer UMI matrix (`159,703 × 33,538`, `nnz=187,182,464`, `layers["counts"]` and `raw.X`, float32 integer-valued, `cell_id` formatted as `GSM37323xx_<barcode>`) resides in the legacy artifact `data/processed/gse130116_rr_ball.h5ad` (and its 3 subset files `#2`, `#4`, `#5`), matching the `24` GSMs and `33,538` `GSE130116_features.tsv.gz` genes.
- **Verdict on Source Reconstruction:**
  - **Rebuilding from `data/raw/GSE130116/` alone:** **`BLOCKED`** (no raw count values exist anywhere in `data/raw/GSE130116/`).
  - **Reprocessing using legacy `gse130116_rr_ball.h5ad::layers["counts"]`:** **`PARTIAL`**—technically possible because `layers["counts"]` preserves exact integer UMIs, **provided** it is explicitly documented as derived from the previously built pre-Phase-3 AnnData rather than directly from `GSE130116_RAW.tar`, OR resolved completely by downloading & verifying `GSE130116_RAW.tar` in Phase 9B-2.

---

## 7. Jardine ADT Preservation Assessment

- **Verified ADT Contents in `data/raw/bcell_reference/jardine2021_fetal_bm_citeseq.h5ad`:**
  - `uns["antibody.X"]`: `numpy.ndarray`, shape `(8978, 198)`, `dtype=float32` (background-subtracted/normalized ADT).
  - `uns["antibody_raw.X"]`: `numpy.ndarray`, shape `(8978, 198)`, `dtype=float32` (raw UMI ADT counts).
  - `uns["antibody_features"]`: `pandas.DataFrame`, shape `(198, 2)`, columns `["bg_mean", "protein"]`.
  - Contains `CD19` (idx `12`), `CD20` (idx `20`), and `CD22` (idx `87`).
- **Behavior Along Existing Code Paths:**
  1. `preprocess_normal_bcell_reference(adata)` preserves `uns` keys ONLY if given the full unsliced `(8978, 35469)` object.
  2. **Critical Slicing Risk Verified Empirically:** Subsetting `jardine_adata[b_mask]` (`1,018` mapped cells or `3,507` B-lineage cells) causes AnnData to copy `uns["antibody.X"]` and `uns["antibody_raw.X"]` **unsliced at `(8978, 198)`** while `obs` drops to `1,018` rows—breaking positional row alignment unless ADT matrices are explicitly sliced with `keep_mask` (e.g., into `obsm["protein"]` / `obsm["protein_raw"]` keyed by `obs_names`).
  3. Downstream `src/development_atlas.py::_extract_embedded_adt()` inspects only `obsm["protein"]` / `obsm["adt"]` and therefore discards/ignores `uns["antibody*"]` altogether.

---

## 8. Dataset-Specific Metadata Completeness Assessment

| Dataset | Required Analytical Metadata | Completeness in Real Sources & Legacy H5ADs | Gaps & Risks |
| :--- | :--- | :--- | :--- |
| **`GSE182434`** (`LBCL`) | Donor (`Patient`), Sample (`*B`/`*NB`), Sorting fraction (`CD19+CD20+` vs `CD19-CD20-`), `CellType`, `TumorNormal`, `COO` (`ABC`/`GCB`), `Tissue` (`DLBCL`/`FL`/`Tonsil`) | **Complete in `GSE182434_cell_annotation.txt.gz`** (`28,416` cells) and in legacy `gse182434_lbcl*.h5ad` | `obs["sorting_fraction"]` is **missing** in legacy H5AD (inferred downstream from `sample_id` suffix `*B`/`*NB`). `treatment_status` / `timepoint` is absent in GEO metadata (`not_specified_in_geo_metadata`). `GCB` has `n=1` donor (`DLBCL007`). |
| **`GSE32018`** (`MCL`) | Sample ID (`GSM*`), Condition (`MCL` vs `normal_b_cell`), Control Tissue (`normal_lymph_node` vs `reactive_tonsil`), `subtype`, `donor_id` | **Complete in `!Sample_title` & legacy `gse32018_mcl_bulk.h5ad`** (`24` MCL, `7` LN, `6` Tonsil) | GEO `!Sample_characteristics_ch1` (`obs["tissue_char"]`) states `"tissue: freshly frozen lymph nodes"` for **all 37 samples**, including the `6` `Reactive Tonsils`; control origin comes from `!Sample_title`. |
| **`GSE130116`** (`R/R B-ALL`) | `patient_id` (`ETV001–005`, `PH001–002`, `HEALTHY001–004`), `timepoint` (`Diagnosis`, `Relapse`, `Remission`, `Healthy_Control`), `sorting_fraction` (`1:5 CD19+:CD19-CD45+` vs `CD45+`) | **Complete in `GSE130116_series_matrix.txt.gz` & `gse130116_rr_ball*.h5ad`** (`7` matched Diagnosis/Relapse pairs verified) | Legacy H5AD uses `treatment_status` (lowercase) instead of `timepoint`, `gsm_accession` instead of `sample_id`, and **omits `obs["sorting_fraction"]`** (downstream assigns `gse130116_protocol_default`). Also `1:5` `CD19+`/`CD19-CD45+` cells were pooled prior to sequencing and cannot be bioinformatically unmixed at raw-sample level without cell-type gating. |
| **`Jardine 2021`** (`Fetal BM`) | `donor_id`, stage (`cell.labels`), `tissue`, `development_stage` | **Partial (`donor_id='pooled'`)** | Individual fetus donor IDs are collapsed as `'pooled'` in CELLxGENE file (`8,978` cells); `2,241` `'pre B progenitor'` + `248` `'pre pro B progenitor'` cells are excluded by `JARDINE_STAGE_MAP`. |
| **`King 2021`** (`Tonsil`) | `donor_id` (7), stage (`author_cell_type`), `tissue`, `development_stage` (4 ages), `Sample` | **Complete in CELLxGENE `.h5ad`**, with library caveat | `obs["Sample"]` mixes unsorted `*_Total` (`11`?) and memory-sorted `*_MBC` (`196–659` cells/donor) libraries; downstream pools both per donor without `Sample`-level stratification. Ages `5` (`BCP6`) and `9` (`BCP9`) have `n=1` donor each. |
| **`GSE184031`** (`MCL` TME) | `donor_id` (`4`), `gsm_accession` (`4`), `CD19`-depleted status | **Complete** (`4` male Stage IV MCL patients) | Permanently `excluded` from malignant B-cell analysis (`CD19`-depleted PBMCs). |
| **`GSE132509`** | Pediatric healthy PBMMC vs diagnosis ALL | **Unavailable** (`pending_download`) | Zero local files. |

---

## 9. Adapter Compatibility Results (Real Inputs vs Synthetic Tests)

1. **`src/preprocessing/scrna_adapters.py::preprocess_gse182434` vs Real `GSE182434`:**
   - **Memory / Scale Risk:** Converts full `mat_df` to **dense `float64` NumPy array** (`mat_df.to_numpy(dtype=float)` on `28,416 × 49,632` = **`11.28 GB`** per array, duplicated inside `_normalize_library_size_log1p()` and `scrna_qc._dense_array()`), whereas synthetic test runs `3 × 4` matrices.
   - **Cohort & Metadata Mismatch:** Outputs one combined 28,416-cell object containing **DLBCL + excluded FL (`10,219` cells) + DLBCL TME T cells + Tonsil T2**, without splitting `gse182434_lbcl_malignant_bcells` (`0` FL) or populating `obs["subtype"]` (`COO`), `obs["condition"]` (`TumorNormal`), `obs["tissue_origin"]` (`Tissue`), or `obs["treatment_status"]` expected by `src/statistics.py` and `src/coexpression.py`.
2. **`src/preprocessing/scrna_adapters.py::preprocess_gse130116` vs Real `GSE130116`:**
   - **No Raw 10x Triplet Loader:** Accepts only an already-constructed `raw_adata`, and **`data/raw/GSE130116/` lacks `matrix.mtx.gz` / `GSE130116_RAW.tar`**.
   - **Dense Memory Risk:** `raw_adata.X.toarray()` on `159,703 × 33,538` = **`42.85 GB`** dense `float64` allocation (synthetic test is `3 × 4`).
   - **Schema Mismatch:** Requires `obs["sample_id"]` and `obs["timepoint"]` and expects raw counts in `raw_adata.X`; legacy `gse130116_rr_ball*.h5ad` stores raw counts in `layers["counts"]`/`raw.X`, normalized values in `X`, and uses `gsm_accession` + `treatment_status`.
3. **`src/preprocessing/microarray_adapter.py::preprocess_gse32018_microarray` vs Real `GSE32018`:**
   - **No Raw GEO / GPL File Parser:** Requires pre-parsed `expr_df`, `probe_annot_df`, `sample_meta_df`; cannot directly ingest `GSE32018_series_matrix.txt.gz` (127 NHL samples requiring filtering to 24 MCL + 13 controls) or `GPL6480.annot.gz` (27 metadata header lines before `!platform_table_begin`).
   - **Metadata & Probe Aggregation Mismatch:** Does not populate `obs["subtype"]` (`MCL`, `normal_lymph_node`, `reactive_tonsil`) required by `src/statistics.py:293-336`; aggregates duplicate probes by **`mean`** whereas existing `gse32018_mcl_bulk.h5ad` used **`median`** (`CD22` discrepancy up to `0.804`). Also synthetic test does not mimic 127-sample GEO series filtering or `!Sample_characteristics_ch1` LN-vs-Tonsil conflict.
4. **`src/preprocessing/scrna_adapters.py::preprocess_normal_bcell_reference` vs Real `Jardine 2021` & `King 2021`:**
   - **Raw UMI `.raw.X` Discarded:** Sets `raw_counts_available=False`, `raw_counts_layer=None` by default, ignoring intact integer UMI matrices in `adata.raw.X` for both Jardine (`8,978 × 35,469`) and King (`25,728 × 19,517`), and assumes `log1p_cpm_normalized` for both even though Jardine `X` sums to `~1e6` (`CPM`) while King `X` sums to `~1e4` (`CP10k`).
   - **Gene Symbol Indexing:** Real `var_names` in both CELLxGENE files are **Ensembl IDs** (`ENSG...`), whereas `data_contract` declares `gene_identifier_type="HGNC_symbol"` and `src/development_atlas.py` relies on `var["feature_name"]`.
   - **CITE-seq Contract & Slicing:** Uses `assay_type="scrna_seq"` instead of `"cite_seq"` for Jardine, and does not extract or slice `uns["antibody*"]`.

---

## 10. Dataset-by-Dataset Readiness Verdicts

| Dataset / Source | Reconstruction / Adapter Verdict | Evidence-Based Explanation |
| :--- | :---: | :--- |
| **`GSE182434`** (`LBCL`) | **`PARTIAL`** | **Source complete (`56M` count matrix + annotation `.txt.gz` verified identical to `counts`),** but `preprocess_gse182434` requires `>11 GB` dense arrays, lacks DLBCL-only malignant B vs TME vs FL vs Tonsil separation, and omits `subtype`/`condition`/`tissue_origin`/`treatment_status` columns needed downstream. |
| **`GSE32018`** (`MCL`) | **`PARTIAL`** | **Original `GSE32018_series_matrix.txt.gz` & `GPL6480.annot.gz` complete (`127` samples, `41,108` probes),** but no GEO/GPL parser exists in `microarray_adapter.py`, `obs["subtype"]` is omitted by the adapter, and the adapter's `mean()` duplicate-probe rule differs from the legacy H5AD's `median()` (`CD22` delta `0.804`). Count contract is **`NOT_APPLICABLE`**. |
| **`GSE130116`** (`R/R B-ALL`) | **`BLOCKED`** *(from raw GEO dir)* / **`PARTIAL`** *(via verified legacy `.raw.X`/`counts`)* | **Raw GEO directory (`data/raw/GSE130116/`) contains NO expression matrix** (`GSE130116_RAW.tar` missing locally & from manifest). An integer UMI matrix (`159,703 × 33,538`, 24 GSMs) exists inside legacy `gse130116_rr_ball.h5ad::layers["counts"]`, but `preprocess_gse130116` currently OOM-risks dense `42.8 GB` allocation and expects `timepoint`/`sample_id` columns. |
| **`JARDINE_2021_FETAL_BM_ATLAS`** | **`PARTIAL`** | **Source `.h5ad` complete with integer `.raw.X` and 198 measured ADT channels in `uns["antibody*"]`,** but `donor_id='pooled'`, `var_names` are Ensembl IDs, `X` is `~1e6` CPM, and `preprocess_normal_bcell_reference` drops `.raw.X`, ignores `uns` ADT (and risks row-mismatch if pre-sliced), and omits `cite_seq` contract typing. Clinical sorting/relapse metadata are **`NOT_APPLICABLE`**. |
| **`KING_2021_TONSIL_BCELL_ATLAS`** | **`PARTIAL`** | **Source `.h5ad` complete with integer `.raw.X` across 7 donors & 4 ages,** but `var_names` are Ensembl IDs, `preprocess_normal_bcell_reference` ignores `.raw.X`, and mixed `*_Total` vs `*_MBC` FACS libraries (`Sample`) are not stratified. ADT protein is **`NOT_APPLICABLE`** (absent in source). |
| **`GSE184031`** (`MCL` TME) | **`PARTIAL`** *(excluded role)* | **`GSE184031_RAW.tar` (`4` 10x `.mtx.gz` triplets) is complete,** but no Phase 3 `preprocess_gse184031` adapter exists; permanently `excluded` from malignant B-cell target quantification (`microenvironment_only` only). |
| **`GSE132509`** | **`BLOCKED`** | `inclusion_status = pending_download`; zero source or processed files exist locally. |
| **GTEx / HPA / AlphaMissense / AlphaGenome / RefSeq** | **`NOT_APPLICABLE`** *(for H5AD adapters)* | Non-AnnData tabular/FASTA sources (`GTEx v10` limited to 9 tissues; `HPA v26` `293` rows; `AlphaMissense` `32,300`; `AlphaGenome AVI` `9,000`). |

---

## Final Phase 9B-1 Recommendation

**`PHASE 9B-2 READY WITH CONDITIONS`**

Phase 9B-2 (sparse-safe adapter fixes, real-data H5AD regeneration with valid 10-field `data_contract`, and downstream `validate_data_contract()` wiring) can proceed once these explicit conditions are addressed cleanly at the start of Phase 9B-2:

1. **GSE130116 Raw Matrix Decision:** Either retrieve & SHA-256-verify `GSE130116_RAW.tar` from GEO into `data/raw/GSE130116/` (updating `config/dataset_manifest.yaml`) **or** explicitly document and ingest the verified integer sparse matrix from `data/processed/gse130116_rr_ball.h5ad::layers["counts"]` (never relabeling it as rebuilt from `data/raw/GSE130116/`).
2. **Sparse Execution & Cohort/Metadata Parity:** Refactor `scrna_adapters.py` and `scrna_qc.py` to operate on `scipy.sparse` matrices (preventing `11–43 GB` dense allocations), emit the required downstream `obs` columns (`subtype`, `condition`, `tissue_origin`, `treatment_status`, `sorting_fraction`, `sample_id`) and cell-subset outputs (`gse182434_lbcl_malignant_bcells`, `gse130116_rr_ball_bcells`, `gse182434_normal_bcell_atlas`), and preserve `GSE182434` zero-FL separation.
3. **GSE32018 GEO Parser & Probe Policy:** Add a deterministic parser for `GSE32018_series_matrix.txt.gz` + `GPL6480.annot.gz` producing `obs["subtype"]`, and lock an explicit duplicate-probe policy (`mean` vs `median`, noting `CD22` differs by up to `0.804` across its 3 probes).
4. **Reference `.raw.X`, Ensembl->HGNC, & Downstream Contract Gate:** Preserve `adata.raw.X` as `layers["raw_counts"]` when regenerating Jardine/King processed `.h5ad` references (without altering `uns["antibody*"]`, whose dedicated extraction belongs to Phase 9C), and wire `validate_data_contract()` into Phases 4–6 `.h5ad` loaders.
