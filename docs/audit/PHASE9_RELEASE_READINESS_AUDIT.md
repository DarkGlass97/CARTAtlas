# CARTAtlas — Phase 9 Final Release Readiness Audit

**Audit Date:** 2026-12-08  
**Audit Type:** Independent Read-Only Scientific & Software Release Audit  
**Repository:** `CARTAtlas` (`/Users/kayfur9705/bioinfo/projects/CARTAtlas`)  
**Git Revision:** `ed37702ba37fc7f00904662152135a324680b0b7` (`branch=main`, `dirty=True`)  
**Strict Biological Scope:** `CD19`, `MS4A1` (`CD20`), and `CD22` **ONLY**  
**FINAL RELEASE READINESS STATUS:** **`NOT_READY_FOR_RELEASE`**

---

## Executive Release Decision

CARTAtlas has made substantial architectural progress across Phases 1–8: three-target validation guards cleanly reject the 8 retired CAR-T targets across active tables and reports, the `GSE130116` paired pseudobulk `PyDESeq2` design passes `18,925` genes across all `n = 7` matched patients, the `GSE32018` `log2`-ratio contrast math is fixed without zero-clipping, AlphaMissense/AlphaGenome provenance is individually traceable, and all `98` local offline tests pass.

However, an independent forensic audit of the raw/processed `.h5ad` objects, statistical modules, generated tables, figures, report prose, provenance logs, and Git state identified **4 CRITICAL** and **6 HIGH** release-blocking defects:

1. **Data Lineage Break (`CRIT-01`):** None of the active `data/processed/*.h5ad` files were produced by the Phase 3 preprocessing adapters (`src/preprocessing/`); all were generated earlier by pre-revision scripts using `layers["counts"]` without `layers["raw_counts"]`, `uns["data_contract"]`, `uns["probe_mapping_audit"]`, or `obs["sorting_fraction"]`.
2. **Missed Measured CITE-seq Surface Protein (`CRIT-02`):** `data/raw/bcell_reference/jardine2021_fetal_bm_citeseq.h5ad` actually contains **198 measured CITE-seq ADT protein channels** (`uns["antibody.X"]`, `uns["antibody_raw.X"]`, `uns["antibody_features"]`)—including **`CD19`**, **`CD20`**, and **`CD22`**—which `src/development_atlas.py::_extract_embedded_adt()` missed by checking only `adata.obsm`, leading to false claims of `"0 CITE-seq ADT protein channels"`.
3. **Prose-vs-Table Numerical Contradiction (`CRIT-03`):** Section 6 of `results/reports/cartatlas_three_target_scientific_report.md` (`src/generate_report.py:1414`) reports hardcoded MCL `log2FC` and `FDR` numbers that directly contradict its own embedded `phase4_mcl_microarray_ebayes.csv` table directly below it.
4. **Unclean Repository & Tracked Local `/Users/` Paths (`CRIT-04`):** `27` tracked files are modified, `40+` files/directories are untracked (including `.github/`, `docs/`, `src/statistics.py`, and all `phase4_*`–`phase8_*` outputs), active provenance logs record `dirty=True`, and `7` Git-tracked legacy provenance JSON files contain hardcoded `/Users/kayfur9705/bioinfo/projects/GenoQC/...` paths.

Because of these blockers (plus unbenchmarked `limma` equivalence, cell-level pseudoreplication in depth p-values, duplicated rows in report tables, broken/colliding Phase 8 figures, missing root `LICENSE`, and unobserved remote GitHub Actions CI), **CARTAtlas is `NOT_READY_FOR_RELEASE`**.

| Severity | Count | Release-Blocking | Summary of Findings |
| :--- | :---: | :---: | :--- |
| **CRITICAL** | 4 | Yes | Legacy `.h5ad` files bypass Phase 3 adapters (`CRIT-01`); missed Jardine CITE-seq ADT channels (`CRIT-02`); Section 6 prose contradicts MCL table (`CRIT-03`); dirty tree + 7 tracked `/Users/` provenance JSONs (`CRIT-04`) |
| **HIGH** | 6 | Yes | Unbenchmarked `limma` equivalence claim (`HIGH-01`); cell-level pseudoreplication in depth p-values (`HIGH-02`); duplicated rows in Report Sections 5 & 7 (`HIGH-03`); missing MCL sensitivity series in `phase8_05` (`HIGH-04`); overlapping labels, inverted `Plasma Cell` order & false `No ADT` in `phase8_04` (`HIGH-05`); missing root `LICENSE` & unobserved remote CI (`HIGH-06`) |
| **MODERATE** | 7 | Recommended | Non-existent `src/preprocessing.py` cited (`MOD-01`); undisclosed partial AlphaGenome genomic window coverage (`MOD-02`); sparse 9-tissue GTEx & omitted `skin_1`/`rectum` HPA findings (`MOD-03`); residual 24-gene `TME_SIGNATURE_GENES` & tracked legacy 11-target artifacts (`MOD-04`); unexplained Jardine `'pre B progenitor'` exclusion & King `*_Total`/`*_MBC` pooling (`MOD-05`); figure annotation gaps in `phase8_08` & `phase8_09` (`MOD-06`); broken `src/coexpression.py` CLI & wrong threshold note in `README.md` (`MOD-07`) |
| **LOW** | 2 | No | Uniform GEO `tissue_char` in `gse32018_mcl_bulk.h5ad` (`LOW-01`); conditional `skipTest`/degradation in Phase 7/8 tests on clean checkout (`LOW-02`) |

---

## 1. Data Lineage Audit

### 1.1 End-to-End Flow Verification

```text
GEO / RefSeq / CELLxGENE / GTEx / HPA / EBI AFDB / AlphaGenome Atlas
   └─> Acquisition: src/fetch_ncbi_data.py, src/data_acquisition/{geo_downloader,hpa_fetcher,variant_fetcher}.py
         │
         ├──[EXPECTED Phase 3 Contract]──> src/preprocessing/{scrna_adapters,microarray_adapter}.py
         │                                 └─ layers["raw_counts"] + X (log1p CP10k) + uns["data_contract"] (NOT RUN ON REAL DATA)
         │
         └──[ACTUAL Runtime Lineage]──────> Legacy pre-Phase-3 .h5ad artifacts (mtime ~09:41–11:17 UTC / 12:41–14:17 local)
                                           + Raw CELLxGENE .h5ad read directly by src/development_atlas.py
               └─> Phase 4–7 Modules (src/{statistics,coexpression,development_atlas,safety_immunology,antigen_escape}.py)
                     │ (NOTE: validate_data_contract() is NEVER called by Phases 4–8)
                     └─> results/tables/phase4..7_*.csv -> src/visualize.py -> results/figures/phase8_*.png
                                                        -> src/generate_report.py -> cartatlas_three_target_scientific_report.md
```

### 1.2 Resolution of `layers["raw_counts"]` vs `layers["counts"]`

- **Code Contract Expectation (Phase 3):** `src/preprocessing/scrna_adapters.py` (`PROCESSING_VERSION = "3.0.0"`, lines `105, 115-129, 175, 185-199`) writes unmodified integer UMI counts into `adata.layers["raw_counts"]`, stores `log1p(CP10k)` in `adata.X`, computes QC metrics via `compute_scrna_qc_metrics(..., counts_layer="raw_counts")`, and attaches a 10-field `adata.uns["data_contract"]` via `src/qc/data_contract.py::attach_data_contract()`.
- **Actual Disk State:** Every processed scRNA-seq `.h5ad` file on disk uses the pre-revision layer name `adata.layers["counts"]`, lacks `adata.layers["raw_counts"]`, lacks `adata.uns["data_contract"]`, and has filesystem modification timestamps between `09:41:55` and `11:17:04 UTC` (`12:41–14:17` local UTC+3)—roughly 10 hours **before** `src/preprocessing/` was written (`21:52` local).
- **Downstream Legacy Coupling:**
  - `src/statistics.py:571, 616` (`aggregate_pseudobulk_raw_counts` and `run_paired_pseudobulk_deseq2`) defaults to `layer="counts"` (explicitly falling back to legacy naming rather than Phase 3 `raw_counts`).
  - `src/coexpression.py:381` prefers `("raw_counts", "counts")` and silently accepts `layers["counts"]` from legacy objects without requiring `data_contract`.
  - `src/development_atlas.py:782-814` reads raw CELLxGENE files directly without calling `preprocess_normal_bcell_reference()`.
  - `src/qc/data_contract.py::validate_data_contract()` has **zero callers** outside `src/qc/data_contract.py` and `tests/unit/test_phase3_preprocessing.py`.

### 1.3 Per-H5AD Active File Audit

| Active `.h5ad` Path | Shape (`obs × var`) | File mtime (UTC) | Generating Origin | Raw / Matrix Layer Integrity | `uns["data_contract"]` | Key Missing Contract / Metadata |
| :--- | :---: | :---: | :--- | :--- | :---: | :--- |
| `data/processed/gse182434_lbcl_malignant_bcells.h5ad` | `3,353 × 49,632` | `2026-12-08 09:42:01` | Legacy pre-Phase-3 script | `layers["counts"]` float32 integer-valued (`0.0–10,184.0`); `X` float32 (`0.0–8.9774`) | **Absent** | No `layers["raw_counts"]`, no `obs["sorting_fraction"]` (`sample_id` `*B`/`*NB` used downstream), no `doublet`/`ambient` flags |
| `data/processed/gse182434_normal_bcell_atlas.h5ad` | `1,766 × 49,632` | `2026-12-08 09:41:56` | Legacy pre-Phase-3 script | `layers["counts"]`; `X` normalized | **Absent** | No `layers["raw_counts"]`, no `data_contract` |
| `data/processed/gse32018_mcl_bulk.h5ad` | `37 × 19,528` | `2026-12-08 11:04:14` | Legacy pre-Phase-3 script | `layers=[]`; `X` float32 (`-10.4236` to `10.7238`, `0` NaNs) | **Absent** | No `uns["probe_mapping_audit"]`, no `uns["value_scale"]` (uses `uns["value_type"]`), `obs["tissue_char"]` uniform LN text |
| `data/processed/gse130116_rr_ball_bcells.h5ad` | `28,073 × 33,538` | `2026-12-08 11:16:12` | Legacy pre-Phase-3 script | `layers["counts"]` sparse float32 (`nnz=45,886,304`, `1.0–26,531.0`, 100% int); `X` normalized | **Absent** | No `layers["raw_counts"]`, no `obs["sorting_fraction"]` (downstream hardcodes `gse130116_protocol_default`) |
| `data/processed/gse184031_mcl_tme_tcells.h5ad` | `1,496 × 33,538` | `2026-12-08 11:04:26` | Legacy pre-Phase-3 script | `layers["counts"]` | **Absent** | No `layers["raw_counts"]`, no `data_contract` |
| `data/raw/bcell_reference/jardine2021_fetal_bm_citeseq.h5ad` | `8,978 × 35,469` | `2026-12-08 11:56:07` | Direct CELLxGENE download | `layers=[]`; `uns["antibody.X"]` + `uns["antibody_raw.X"]` (`8,978 × 198`) present | **Absent** | Never processed through `preprocess_normal_bcell_reference()`; `uns` ADT channels ignored downstream |
| `data/raw/bcell_reference/king2021_tonsil_bcells.h5ad` | `25,728 × 19,517` | `2026-12-08 11:56:20` | Direct CELLxGENE download | `layers=[]`; `.raw` present (`25,728 × 19,517`) | **Absent** | Never processed through `preprocess_normal_bcell_reference()`; `*_Total` & `*_MBC` unstratified |

### 1.4 Execution Status of Phase 3 Adapters

**Conclusion:** Phase 3 adapters (`preprocess_gse182434`, `preprocess_gse130116`, `preprocess_gse32018_microarray`, `preprocess_normal_bcell_reference`) were validated **only on synthetic DataFrames/AnnData fixtures** inside `tests/unit/test_phase3_preprocessing.py` and were **never executed against the real GEO/reference source files** to regenerate the active `.h5ad` objects on disk. Furthermore, `README.md:46`, `docs/FINAL_VALIDATION_REPORT.md:31`, `docs/REVISION_SUMMARY.md`, and `results/reports/cartatlas_three_target_scientific_report.md:46` all reference a non-existent `src/preprocessing.py` file.

---

## 2. Phase 4 Statistical Validity Audit

### 2.1 R/R B-ALL Paired Pseudobulk Analysis (`GSE130116`)

Direct inspection and read-only execution of `src/statistics.py::run_paired_pseudobulk_deseq2()` against `data/processed/gse130116_rr_ball_bcells.h5ad` verified the following:

- **Feature Count Passed to `PyDESeq2`:** **`18,925`** out of `33,538` total genes (`gene_sums >= 10` across the 14 matched samples, plus approved targets forced in). **Confirmed:** `PyDESeq2` size factors and negative-binomial dispersions are estimated across the transcriptome-wide matrix, *not* a 3-gene subset.
- **Matched Pairs & Control Exclusions:** Cross-tabulating `obs["donor_id"] × obs["treatment_status"]` confirms **exactly `n = 7` matched patients** (`ETV001`, `ETV002`, `ETV003`, `ETV004`, `ETV005`, `PH001`, `PH002`), yielding `14` pseudobulk samples (`7 × 2`). All `4` healthy bone marrow controls (`HEALTHY001`–`HEALTHY004`, `2,664` cells) and all `6` remission samples (`6,528` cells) are verified excluded prior to dispersion fitting.
- **Count Integrity & Design Rank:** Aggregated pseudobulk matrix values are exact integers (`min=0`, `max=864,657`). Design matrix `~patient_id + timepoint` has shape `(14, 8)` and matrix rank **`8`** (`full_rank = True`, residual df = `6`), returning **0 warnings**.
- **Contrast Orientation & Results:** `contrast=["timepoint", "relapse", "diagnosis"]` (`group_a="relapse"`, `group_b="diagnosis"`, negative `log2FC` indicates lower expression at relapse):
  - `CD19`: `log2FoldChange = -0.526203`, `lfcSE = 0.2732`, `Wald stat = -1.925786`, `p = 0.054131`, 3-target BH `fdr_bh = 0.162393`, genome-wide `padj = 0.9999`.
  - `MS4A1`: `log2FoldChange = +0.293503`, `lfcSE = 0.3974`, `Wald stat = 0.738637`, `p = 0.460127`, `fdr_bh = 0.460127`, genome-wide `padj = 0.9999`.
  - `CD22`: `log2FoldChange = +0.177400`, `lfcSE = 0.2379`, `Wald stat = 0.745838`, `p = 0.455765`, `fdr_bh = 0.460127`, genome-wide `padj = 0.9999`.
- **Caveats Noted:** (1) `pb_meta["sorting_fraction_source"]` records `gse130116_protocol_default` (`1:5_CD19+_to_CD19-CD45+`) because `obs["sorting_fraction"]` is absent in the legacy `.h5ad`. (2) Target-agnostic `mean_a`/`mean_b` columns match `pydeseq2` normalized counts (`545.08` vs `742.93` for `CD19`).

### 2.2 MCL Agilent Microarray Analysis (`GSE32018`)

- **Scale & Zero-Clipping Verification (`src/statistics.py::smyth_ebayes_moderated_t`):** `data/processed/gse32018_mcl_bulk.h5ad` contains `37` samples (`24` MCL, `7` normal lymph node, `6` reactive tonsil) across `19,528` genes (`X` range `-10.4236` to `+10.7238`, `0` NaNs). Target means remain strictly on the original Agilent `log2` ratio scale (`CD19` MCL `4.070` vs Ctrl `4.877`, `MS4A1` `6.353` vs `5.842`, `CD22` `3.053` vs `2.701`), with contrasts computed directly as `mean(log2_A) - mean(log2_B)` without zero-clipping or cross-platform pooling against scRNA-seq. Smyth empirical Bayes variance moderation runs across all `19,528` genes (`d0 = 2.4487`, `s0^2 = 0.0715`).
- **Control Origin Sensitivity:** Separate testing families verify strong control-site dependence (`CD19` vs tonsil `n=6`: `log2FC = -1.463`, `FDR = 0.01076`; `CD19` vs lymph node `n=7`: `log2FC = -0.245`, `FDR = 0.6032`; normal LN vs tonsil baseline `MS4A1`: `log2FC = -0.7585`, `FDR = 0.01511`).
- **Unbenchmarked `limma` Equivalence Claim (`HIGH-01`):** `src/statistics.py:496` sets `statistical_method = "limma_equivalent_smyth_ebayes_python"`, `README.md:35` claims `"an exact pure-Python Smyth (2004) empirical Bayes moderated t-test implementation"`, and `docs/FINAL_VALIDATION_REPORT.md:43` states `"Smyth (2004) empirical Bayes math is reproduced cleanly in pure Python"`, yet `Rscript` is not installed (`r_limma_environment: not_installed_python_smyth_ebayes_used`) and **zero independent numerical parity tests against R/Bioconductor `limma::lmFit`/`eBayes`** (including `fitFDist` edge behavior, probe-level missingness, or `robust=TRUE`) have ever been performed.

---

## 3. Phase 5 Statistical Validity Audit

### 3.1 Verified Strengths (`src/coexpression.py`)

- **Donor-Level Aggregation:** `analyze_single_cell_rna_detection()` and `analyze_target_coexpression()` compute per-donor detection fractions (`detected_cells / total_cells`) first and report unweighted donor `mean`, `median`, and `IQR`, preventing high-cell-count donors from dominating group averages.
- **Sorting-Fraction Stratification & Disease Purity:** `GSE182434` separates `CD19+CD20+_enriched_B_fraction` (`2,498` ABC cells across 3 donors; `825` GCB cells across 1 donor `DLBCL007`) from `CD19-CD20-_non_B_fraction` (`28` ABC, `2` GCB). Inspection of `gse182434_lbcl_malignant_bcells.h5ad` confirms `obs["published_tissue"] == "DLBCL"` (`2,526` ABC + `827` GCB) with **0 Follicular Lymphoma (`FL`) cells** included. `GSE130116` explicitly propagates `unseparated_1_to_5_CD19+_and_CD19-CD45+_mix` and separates `CD45+_healthy_bm`.
- **True Zeros vs Missing Genes & Epistemic Guardrails:** `gene_presence_status` separates `measured` zeros from `not_measured`; sensitivity sweeps run across both raw UMI counts (`>0.0`, `>1.0`, `>4.0`) and normalized log1p expression (`>0.0`, `>0.5`); all outputs embed explicit `False` flags for `rna_proves_surface_antigen_positivity`, `rna_non_detection_proves_antigen_loss`, `surface_protein_coexpression_inferred`, and `dual_target_superiority_proven`.

### 3.2 Statistical Defect Identified (`HIGH-02`)

- **Cell-Level Pseudoreplication in Sequencing-Depth Correlation P-Values:** In `src/coexpression.py:928-935` (`analyze_sequencing_depth_sensitivity`), cells from all donors within a `(stratum_label, sorting_fraction)` are pooled into flat arrays (`depths`, `all_det`) and passed to `scipy.stats.spearmanr(depths, all_det)`. This treats thousands of correlated single cells from `1–5` donors as independent statistical observations, producing severely anti-conservative p-values in `results/tables/phase5_depth_and_threshold_sensitivity.csv` (e.g., `LBCL ABC CD19`: `r = 0.2903, p = 1.07e-49` across `2,498` cells from only **`3` donors**; `LBCL ABC MS4A1` threshold `4.0`: `r = 0.2958, p = 1.28e-51` across **`3` donors**; `LBCL GCB CD19`: `r = 0.3516, p = 2.06e-25` across `825` cells from **`n = 1` donor** `DLBCL007`). Effect-size correlation direction is informative as a technical QC diagnostic, but pooled-cell p-values are statistically invalid and should be replaced by within-donor Spearman summaries or omitted.

---

## 4. Phase 6 Evidence Validity Audit

### 4.1 CRITICAL Defect: Missed Measured CITE-seq ADT Surface Protein Data in `Jardine 2021` (`CRIT-02`)

`src/development_atlas.py:146-154` (`_extract_embedded_adt()`) checks **only** `adata.obsm["protein"]` and `adata.obsm["adt"]`. Because CELLxGENE stores CITE-seq ADT matrices inside `adata.uns`, `generate_phase6_bcell_development_outputs()` missed **198 measured surface protein channels** inside `data/raw/bcell_reference/jardine2021_fetal_bm_citeseq.h5ad`:

- **Actual `AnnData.uns` Contents:** `uns["antibody.X"]` `(8978, 198, float32)`, `uns["antibody_raw.X"]` `(8978, 198, float32)`, and `uns["antibody_features"]` `(198 rows × ['bg_mean', 'protein'])`, containing **`CD19`** (col `12`), **`CD20`** (col `20`), and **`CD22`** (col `87`).
- **Empirically Measured Fetal BM B-Lineage Surface ADT vs RNA Detection:**

| Jardine 2021 Stage (`cell.labels`) | Cells | `CD19` ADT Raw Mean (`%>0` / Norm Mean) | `CD19` RNA Detected | `CD20` ADT Raw Mean (`%>0` / Norm Mean) | `MS4A1` RNA Detected | `CD22` ADT Raw Mean (`%>0` / Norm Mean) | `CD22` RNA Detected |
| :--- | :---: | :--- | :---: | :--- | :---: | :--- | :---: |
| `pro B progenitor` (`Pro-B`) | 366 | `10.15` (`98.9%` / `5.448`) | `17.21%` | `0.16` (`9.6%` / `0.439`) | `5.46%` | `3.10` (`89.9%` / `4.027`) | `20.77%` |
| `pre B progenitor` *(unmapped)* | 2,241 | `15.24` (`98.4%` / `7.100`) | *excluded* | `0.89` (`36.0%` / `3.076`) | *excluded* | `3.89` (`90.5%` / `4.726`) | *excluded* |
| `immature B cell` (`Immature B`) | 403 | `12.91` (`97.8%` / `6.349`) | `36.72%` | `0.81` (`35.2%` / `2.841`) | `74.94%` | `3.83` (`91.6%` / `4.779`) | `42.18%` |
| `naive B cell` (`Mature Naive B`) | 249 | `16.75` (`98.0%` / `7.587`) | `41.77%` | `5.78` (`88.8%` / `15.911`) | `98.39%` | `8.64` (`95.2%` / `8.272`) | `50.20%` |

- **Scientific Consequence:** Ignoring these channels caused Phase 6 outputs (`phase6_bcell_development_protein_summary.csv`), Figure 4 (`phase8_04_bcell_development_atlas.png`), Report Sections 1/4/11 (`"0 ADT features in both .h5ad files"`), `README.md:105, 113`, and `docs/FINAL_VALIDATION_REPORT.md:41` to assert a factually incorrect claim—missing a critical biological finding where `CD19` (`98.9%` ADT > 0 vs `17.2%` RNA) and `CD22` (`89.9%` ADT > 0 vs `20.8%` RNA) demonstrate high surface protein presence in Pro-B cells despite high RNA dropout.

### 4.2 Developmental Stratification & Normal-Tissue Safety (`src/development_atlas.py`, `src/safety_immunology.py`)

- **Stratification & Small-N Safeguards (PASS with MODERATE caveats):** Fetal BM (`Jardine_2021_Fetal_BM`, `donor_id='pooled'`), pediatric tonsil (`King_2021_Tonsil`, 7 donors across 3/5/6/9-yr stages), and adult tonsil (`GSE182434_Tonsil_T2`, `n=20` Plasma Cells) are strictly separated without cross-compartment pooling. Missing canonical stages (`Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, `Transitional B`) are explicitly `not_sampled_in_dataset`. Single/pooled strata properly set `population_level_estimate_permitted = False`.
  - **`MOD-05`:** `Jardine 2021` `pre B progenitor` (`2,241` cells—largest B-lineage subset) is silently dropped because `JARDINE_STAGE_MAP` excludes unsplit Pre-B without mentioning the excluded cell count in Report Section 4 prose; `King 2021` mixes `*_Total` and memory-enriched `*_MBC` FACS libraries within donors without `Sample`-level stratification.
- **GTEx v10 & HPA v26.0 Provenance & Interpretation (`MOD-03`, `MOD-04`):**
  - `phase6_safety_normal_tissue_protein_hpa_v26.csv` retains `293` live `HPA_v26` cell-type records with antibody reliability (`enhanced`), source release, and explicit `missing_protein_evidence` markers (`whole_blood`, `granulocytes_neutrophils`, `activated_t_cells`, `vascular_endothelium`), and neither code nor report overstates HPA IHC as direct CAR-accessible surface epitope density.
  - **`MOD-03`:** `data/raw/reference/gtex_normal_tissue_tpm.csv` covers only **9 tissues**, leaving `38/47` (`81%`) HPA tissues (including `ovary`, `testis`, `skin`, `thyroid_gland`, `colon`/`rectum` full panel) labeled `tissue_not_sampled` despite full GTEx v10 availability. Furthermore, Report Section 10 prose omits empirical live `HPA_v26` non-B-cell staining for `MS4A1` in **`skin_1` (`Melanocytes: medium`, `Keratinocytes: low`, `enhanced`)** and `CD19`/`MS4A1` in **`rectum` (`Mucosal lymphoid cells: medium`)**, while `_UNIPROT_TOPOLOGY_AND_LIABILITIES` (`src/safety_immunology.py:111,117,123`) hardcodes `non_bcell_liability_flag: False` for all 3 targets.
  - **`MOD-04`:** `src/safety_immunology.py:54-87` retains `24` non-target genes in `TME_SIGNATURE_GENES` and stale 11-target CLI help (`--all-surface-safety` referencing 11 targets, lines `1061-1064`).

---

## 5. Phase 7 Variant Evidence Audit

| Check Domain | Verified Artifact / Function | Audit Findings | Status |
| :--- | :--- | :--- | :---: |
| **MANE Select Integrity** | `src/antigen_escape.py::run_canonical_three_target_transcript_qc()`, `results/tables/phase7_transcript_integrity_qc.csv` | `CD19` (`NM_001770.6`/`NP_001761.3`, 1918 mRNA / 1671 CDS / 556 aa), `MS4A1` (`NM_152866.3`/`NP_690605.1`, 3556 / 894 / 297 aa), `CD22` (`NM_001771.4`/`NP_001762.2`, 3274 / 2544 / 847 aa); `cds_boundaries_verified_in_mrna=True`, `cds_valid_orf=True`, `tumor_specific_variation_inferred=False` | **PASS** |
| **AlphaMissense Provenance & 82,593 Audit** | `src/data_acquisition/variant_fetcher.py::fetch_alphamissense_three_targets()`, `results/tables/phase7_alphamissense_total_audit.csv`, `data/raw/reference/phase7_alphamissense_three_targets_variants.csv.gz` | Authentic EBI AFDB CSVs (`AlphaMissense_v1_AFDB_v4`); strict 3-target count `32,300` (`10,564 + 5,643 + 16,093`); legacy 11-target sum reconciled at `82,593` (`4,347 aa × 19`, `+5,000` vs stale `77,593`); all 14 provenance columns non-null | **PASS** |
| **AlphaGenome Versioning** | `src/data_acquisition/variant_fetcher.py`, `results/tables/phase7_variant_impact_summary.csv` | SDK (`2.1.0`), model (`AlphaGenome 1 (AG1 / v1)`), and Atlas release (`AlphaGenome Atlas (GENCODE v46 / GRCh38)`) cleanly separated across schemas | **PASS** |
| **GRCh38 Coordinates, Strand & Windows** | `data/raw/reference/phase7_alphagenome_input_variants.csv.gz` & `phase7_alphagenome_avi_variant_scores.csv.gz` | All 3 genes on `+` strand. Contiguous `500 bp` 1-based windows verified: `CD19` `chr16:28931965-28932464` & `28933750-28934249`; `MS4A1` `chr11:60455752-60456251` & `60465700-60466199`; `CD22` `chr19:35319261-35319760` & `35331850-35332349` | **PASS** |
| **SNV Generation & Purity** | `phase7_alphagenome_avi_variant_scores.csv.gz` (`9,000 × 34`) | `3,000` SNVs/gene (`1,000` unique positions × `3` alternate alleles), `0` duplicates, `0` `ref == alt`, `0` multi-reference positions, valid `ACGT` alleles, per-variant URLs + ISO UTC timestamps (`2026-12-08T19:39:07.539773+00:00`) | **PASS** |
| **Theoretical vs Observed Framing** | `phase7_variant_impact_summary.csv`, Report Section 9 | `is_theoretically_enumerated=True`, `is_observed_human_or_tumor_variant=False`, `evidence_category=predicted_structural_or_regulatory_impact`, `0` entries promoted to `experimentally_demonstrated_antigen_escape` | **PASS** |
| **Partial Window Disclosure (`MOD-02`)** | `cartatlas_three_target_scientific_report.md` Section 9, `README.md` | Exact genomic window coordinates and coverage fractions (`1,000 bp` scanned per gene = only **`13.6%`** of `CD19` [`7,378 bp`], **`6.7%`** of `MS4A1` [`15,001 bp`], and **`3.6%`** of `CD22` [`28,101 bp`]) are **not disclosed** in Report Section 9 or `README.md` | **MODERATE** |

---

## 6. Final Report & Phase 8 Figures Audit

### 6.1 Scientific Report (`results/reports/cartatlas_three_target_scientific_report.md`, `src/generate_report.py`)

- **CRITICAL (`CRIT-03`) — Prose Directly Contradicts Table in Section 6 (`src/generate_report.py:1414`, report lines `183–198`):**
  - Report prose asserts: `CD19` is lower vs tonsil (`log2FC = -1.07`, `FDR = 0.044`), vs all controls (`log2FC = -0.81`, `FDR = 0.062`), and vs lymph node (`log2FC = -0.58`, `FDR = 0.436`), while `MS4A1` and `CD22` vs combined controls have `FDR = 0.258`.
  - Embedded Table 6 (`phase4_mcl_microarray_ebayes.csv`) directly below shows: `CD19` vs tonsil `log2FC = -1.463`, `FDR = 0.01076`; `CD19` vs lymph node `log2FC = -0.245`, `FDR = 0.6032`; `MS4A1` vs combined `FDR = 0.1171`; `CD22` vs combined `FDR = 0.06159`; and `CD22` vs lymph node `log2FC = +0.5505`, `FDR = 0.02146` (which is FDR-significant!). Likely stale pre-fix hardcoded text left inside `generate_report.py`.
- **HIGH (`HIGH-03`) — Duplicated Rows in Sections 5 & 7 (`src/generate_report.py:1180-1194, 1229-1242`):**
  - Filtering `phase5_rna_detection_summary.csv` only by `detection_threshold == 0.0` (without `detection_basis == "raw_counts"`) and dropping the `detection_basis` column prints **12 identical duplicate rows** in Section 5 (`lines 154–177`, 24 rows total) and **21 identical duplicate rows** in Section 7 (`lines 216–257`, 42 rows total) because `raw_counts > 0.0` and `normalized_expression > 0.0` produce identical `detected_cells` counts at threshold `0.0`.
- **MODERATE (`MOD-01`, `MOD-02`, `MOD-03`, `MOD-05`):** Cites non-existent `src/preprocessing.py` (Section 3, line `46`); omits genomic window bounds/coverage % (Section 9); omits live HPA v26 `skin_1` and `rectum` staining from Section 10 prose; falsely states `"0 ADT features"` (Sections 1, 4, 11); omits explanation of excluded `2,241` Jardine `pre B progenitor` cells.
- **Confirmed Clean:** All 12 required sections present; `0` retired targets (`CD79B`, `CD37`, `TNFRSF13C`, `CD72`, `ROR1`, `CD40`, `CD38`, `CD24`) leaked; all `14` Markdown tables have matched header/row columns (`validate_markdown_tables` passes).

### 6.2 Visual & Code Inspection of `results/figures/phase8_*.png`

| Figure File | Code / Visual Audit Findings | Status |
| :--- | :--- | :---: |
| `phase8_01_sequence_length_comparison.png`, `phase8_02_gc_percentage_comparison.png`, `phase8_03_nucleotide_composition_qc.png` | Clean titles, accurate 3-target labels (`CD19`, `CD20 (MS4A1)`, `CD22`), verified bp/% labels (`1918/1671`, `3556/894`, `3274/2544`), zero retired targets | **PASS** |
| `phase8_04_bcell_development_atlas.png` | **1. Text collision:** Bottom italic caveat overlaps rotated x-axis tick labels. **2. Non-biological ordering:** `GSE182434_Tonsil_T2 \| Plasma Cell` appears leftmost *before* `Pro-B` (alphabetical `source_dataset` sort overrides `stage_order`). **3. Factual error:** Panel B shows `No ADT` for `Jardine_2021_Fetal_BM` (`CRIT-02`). **4. Stale label:** Suptitle uses `"Phase 8: ..."` prefix (`src/visualize.py:1900`) | **HIGH (`HIGH-05`)** |
| `phase8_05_disease_target_profiles.png` | **1. Broken Panel B:** `src/visualize.py:1793-1794` queries `mcl_vs_lymph_node_controls` and `mcl_vs_tonsil_controls`, whereas `phase4_mcl_microarray_ebayes.csv` uses `mcl_vs_normal_lymph_node` and `mcl_vs_reactive_tonsil`—so **both LN and Tonsil sensitivity points are silently missing (`NaN`)** despite appearing in the legend! **2. Legend overlap:** Panel A legend partially covers `MS4A1 (CD20)` and `CD22` bars | **HIGH (`HIGH-04`)** |
| `phase8_07_target_coexpression_combinations.png` | Accurate donor-level fractions (`Raw Counts > 0`), explicit caveats, `0` retired targets; slight minor y-axis label length crowding | **PASS** |
| `phase8_08_antigen_escape_analysis.png` | Panel B (`Pre-treatment vs. Relapse`) omits error bars, `n=7` sample size, expression unit (`log1p(CP10k)`), and paired DESeq2 FDR; entire figure omits AlphaMissense/AlphaGenome AVI summary metrics | **MODERATE (`MOD-06`)** |
| `phase8_09_normal_tissue_safety.png` | Sparse `39/47` grey `N/S` cells in Panel A1 (`gtex_normal_tissue_tpm.csv` only has 9 tissues); spleen TPM text (`182.9`, `297.7`, `205.5`) overflows column widths (`MOD-03`, `MOD-06`) | **MODERATE (`MOD-06`)** |

---

## 7. Software, Provenance & Git Release Audit

- **Offline Test Execution vs Remote CI:**
  - Verified locally in read-only audit: `MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v` -> **`Ran 98 tests in 13.006s — OK`**.
  - **CRITICAL / HIGH Distinction:** Remote GitHub Actions CI (`.github/workflows/ci.yml`) has **never been observed running** (`.github/` is untracked, and `origin/main` sits at pre-Phase-1 commit `ed37702`). Thus `docs/FINAL_VALIDATION_REPORT.md:18` (`"runs cleanly in GitHub Actions .github/workflows/ci.yml"`) asserts an unverified remote run. Pin availability on `ubuntu-latest` Python 3.11 (including `numpy==2.4.6`, `matplotlib==3.11.2`, `biopython==1.88`, `requests==2.34.2`, `alphagenome==2.1.0`) remains unverified on GitHub runners.
- **Conditional Tests on Clean Checkout (`LOW-02`):** `tests/unit/test_phase8_integration_validation.py:130-133` calls `skipTest` when `results/tables/phase7_transcript_integrity_qc.csv` is absent, and `tests/unit/test_phase7_transcript_variants.py:84-86` silently skips per-variant `phase7_alphamissense_three_targets_variants.csv.gz` cross-checking in CI (`am_records = None`) because `.csv.gz` is gitignored.
- **Git Working Tree & Hardcoded Paths (`CRIT-04`):**
  - `git status --short`: `27` modified tracked files + `40+` untracked files/directories; active Phase 4–8 provenance JSONs record `git_commit = ed37702ba37fc7f00904662152135a324680b0b7`, `git_dirty = True`.
  - **7 Git-tracked legacy provenance JSON files contain hardcoded local filesystem paths** (`/Users/kayfur9705/bioinfo/projects/GenoQC/...`): `results/reports/genoqc_cart_research_report_provenance.json` and `results/tables/{antigen_escape,bcell_development_atlas,coexpression,disease_analysis,safety_immunology,target_discovery}_provenance.json`.
- **Legacy 11-Target Artifacts & Tracked Large Binary (`MOD-04`):** Pre-revision 11-target modules/files remain tracked in Git (`src/target_discovery.py`, `tests/unit/test_target_discovery.py`, `data/raw/all_surface_targets_*.fasta`, `data/raw/reference/alphamissense_surface_targets.csv`, `data/raw/reference/alphagenome_avi_surface_targets.csv`, `results/tables/genoqc_all_surface_summary_statistics.csv`, `results/tables/target_discovery_evidence_matrix.{csv,json}`, `results/figures/05_disease_target_profiles.png` [`1,160,843` bytes > 1 MB], `results/figures/06_target_discovery_matrix.png`, `results/reports/genoqc_cart_research_report.md`).
- **Licensing (`HIGH-06`):** No root `LICENSE` file exists (`docs/LICENSING_AND_DATA_TERMS.md:9`), leaving code reuse terms undefined for public GitHub distribution. Third-party terms (`CC BY 4.0`, `CC BY-SA 3.0`, GTEx, AlphaGenome Research-Only ToS) are documented cleanly.
- **Secrets & `.gitignore`:** Secret scan across tracked/untracked files found **0 exposed API keys/tokens**; `.gitignore` properly excludes `.env`, `*.h5ad`, and `data/raw/**/*.gz`.
- **Broken CLI / Threshold Docs (`MOD-07`):** `README.md:79` instructs `python src/coexpression.py`, which raises `ValueError: Provide --run-phase5-validation OR all of --disease, --h5ad, and --dataset-accession` (`src/coexpression.py:1666`), and `README.md:60` cites thresholds `> 0, > 1, > 2` instead of actual `0.0, 1.0, 4.0`.

---

## 8. Severity-Classified Findings Ledger

| ID | Severity | File / Function | Empirical Evidence | Consequence | Recommended Action | Blocks Release? |
| :--- | :--- | :--- | :--- | :--- | :--- | :---: |
| `CRIT-01` | **CRITICAL** | `src/preprocessing/{scrna_adapters,microarray_adapter}.py`, `src/qc/data_contract.py`, `data/processed/*.h5ad` | All processed `.h5ad` mtimes (`09:41–11:17 UTC`) precede Phase 3 code (`~18:52 UTC`); `layers["raw_counts"]` and `uns["data_contract"]` absent on all 7 `.h5ad` files; `validate_data_contract()` has 0 callers in Phases 4–8 | Downstream statistical/scRNA results run on legacy pre-Phase-3 objects rather than the audited Phase 3 pipeline | Execute Phase 3 adapters on real GEO/reference sources (`--h5ad`), regenerate `data/processed/*.h5ad`, enforce `validate_data_contract()` in Phases 4–6, and rerun Phases 4–8 | **Yes** |
| `CRIT-02` | **CRITICAL** | `src/development_atlas.py::_extract_embedded_adt` (`L146-154`, `L850`), `jardine2021_fetal_bm_citeseq.h5ad` | `uns["antibody.X"]` (`8978×198`) and `uns["antibody_features"]` contain measured `CD19`, `CD20`, and `CD22` ADT (`CD19` `98.9%` raw > 0 in Pro-B), yet code reports `0` ADT channels and `measured_protein_available=False` | Factually false assertion of absent CITE-seq protein across Phase 6 CSVs, Figure 4, Report Sections 1/4/11, `README.md`, and `FINAL_VALIDATION_REPORT.md` | Extend `_extract_embedded_adt()` to read `adata.uns['antibody.X']` / `antibody_raw.X` / `antibody_features`, recompute Phase 6 ADT tables, and update Figure 4 and report text | **Yes** |
| `CRIT-03` | **CRITICAL** | `src/generate_report.py:1414`, `cartatlas_three_target_scientific_report.md:183-198` | Section 6 prose states `CD19` vs tonsil `-1.07 (FDR=0.044)`, vs LN `-0.58 (FDR=0.436)`, `MS4A1`/`CD22` `FDR=0.258`; embedded table shows `-1.463 (0.01076)`, `-0.245 (0.6032)`, `0.1171`, `0.06159`, and `CD22` vs LN `+0.5505 (0.02146)` | Direct internal numerical contradiction in published primary scientific report | Derive all prose statistics dynamically from `mcl_disp` DataFrame in `src/generate_report.py` and verify exact parity | **Yes** |
| `CRIT-04` | **CRITICAL** | Git repository (`git status`, `results/**/*provenance*.json`) | `27` modified tracked files, `40+` untracked files/dirs, active provenance shows `dirty=True`; 7 tracked legacy provenance JSONs expose `/Users/kayfur9705/bioinfo/projects/GenoQC/...` | Non-reproducible dirty provenance, broken relative references on GitHub, leakage of local workstation paths | Remediate/remove or regenerate legacy provenance JSONs with relative paths (`validate_provenance_json`), commit all clean Phase 1–8 changes, and rerun provenance generation on clean tree | **Yes** |
| `HIGH-01` | **HIGH** | `src/statistics.py:496, 1288`, `README.md:35`, `FINAL_VALIDATION_REPORT.md:43` | Emits `limma_equivalent_smyth_ebayes_python` and claims `"exact pure-Python Smyth (2004)"` while `Rscript` is absent and 0 R `limma::eBayes` numerical parity benchmarks exist | Unverified statistical equivalence claim | Rename method to `python_smyth2004_ebayes_unbenchmarked_against_r_limma` or run an R container benchmark vs `limma::lmFit`/`eBayes` and document numerical tolerance | **Yes** |
| `HIGH-02` | **HIGH** | `src/coexpression.py:928-935`, `phase5_depth_and_threshold_sensitivity.csv` | Pooled-cell `stats.spearmanr(depths, all_det)` across correlated donors (`n=3` ABC -> `p=1.28e-51`; `n=1` GCB -> `p=2.06e-25`) | Invalid statistical inference due to cell-level pseudoreplication | Replace pooled-cell p-values with within-donor median/range Spearman `r` (or mixed-effects depth test) and document explicitly | **Yes** |
| `HIGH-03` | **HIGH** | `src/generate_report.py:1180-1194, 1229-1242`, report lines `154-177, 216-257` | Omits `detection_basis == "raw_counts"` filter and drops `detection_basis` column | Prints 12 duplicated rows in Section 5 (LBCL) and 21 duplicated rows in Section 7 (R/R B-ALL) | Filter `detection_basis == "raw_counts"` (or include `detection_basis` column) in `src/generate_report.py` and regenerate report | **Yes** |
| `HIGH-04` | **HIGH** | `src/visualize.py:1791-1797`, `phase8_05_disease_target_profiles.png` | Queries `mcl_vs_lymph_node_controls` / `mcl_vs_tonsil_controls` instead of `mcl_vs_normal_lymph_node` / `mcl_vs_reactive_tonsil`; Panel A legend covers bars | Both MCL sensitivity series silently absent from Panel B despite legend entries; visual bar occlusion | Fix `testing_family` filter keys, fail-fast on empty series in `plot_phase8_disease_profiles()`, move Panel A legend cleanly | **Yes** |
| `HIGH-05` | **HIGH** | `src/visualize.py:1897-1901`, `phase8_04_bcell_development_atlas.png` | Caveat text overlaps x-ticks; `Tonsil_T2 \| Plasma Cell` appears leftmost before `Pro-B`; Panel B shows false `No ADT` for Jardine; title says `"Phase 8: ..."` | Misleading non-biological developmental order, illegible axes, false missing-protein visual | Sort columns by `stage_order` first, raise bottom margin (`bbox`/caption spacing), plot Jardine ADT in Panel B, and remove `"Phase 8:"` prefix | **Yes** |
| `HIGH-06` | **HIGH** | Root directory (`LICENSE` absent), `.github/workflows/ci.yml`, `FINAL_VALIDATION_REPORT.md:18` | No root `LICENSE` file (`docs/LICENSING_AND_DATA_TERMS.md:9`); remote GitHub Actions CI never observed running (`.github/` untracked) | Ambiguous open-source code licensing; unverified remote CI build/test pass on `ubuntu-latest` | Obtain owner approval and add root `LICENSE`; push to GitHub/PR branch and confirm Actions CI passes green | **Yes** |
| `MOD-01` | **MODERATE** | `README.md:46`, `FINAL_VALIDATION_REPORT.md:31`, `cartatlas_three_target_scientific_report.md:46` | References `src/preprocessing.py`, which does not exist (`src/preprocessing/{scrna_adapters,microarray_adapter}.py` exist) | Broken documentation pointers for external users and reviewers | Replace `src/preprocessing.py` with `src/preprocessing/` module paths across docs and report generator | No (Fix strongly recommended) |
| `MOD-02` | **MODERATE** | `cartatlas_three_target_scientific_report.md` Section 9, `README.md:45, 107, 116` | Reports `9,000` AVI SNVs (`3,000`/gene) without disclosing `1,000 bp`/gene (`13.6%` `CD19`, `6.7%` `MS4A1`, `3.6%` `CD22`) or exact window bounds | Readers could misinterpret AlphaGenome AVI coverage as whole-locus saturation | Disclose exact GRCh38 window coordinates and % locus coverage in Report Section 9 and `README.md` | No (Fix strongly recommended) |
| `MOD-03` | **MODERATE** | `data/raw/reference/gtex_normal_tissue_tpm.csv`, `src/safety_immunology.py:111-123`, Report Section 10 | Only `9/47` tissues sampled in GTEx CSV; Report Section 10 omits live HPA v26 `MS4A1` `skin_1` (`Melanocytes: med`, `Keratinocytes: low`) & `rectum` staining; `non_bcell_liability_flag=False` | Incomplete normal-tissue RNA comparison and under-reported empirical skin/rectum IHC findings | Fetch full 54-tissue GTEx v10 median TPM for `CD19`/`MS4A1`/`CD22`; update Section 10 prose and review `non_bcell_liability_flag` | No (Fix strongly recommended) |
| `MOD-04` | **MODERATE** | `src/safety_immunology.py:54-87, 1061`, Git-tracked legacy 11-target files | `24` non-target genes in `TME_SIGNATURE_GENES`; stale `--all-surface-safety` help text; `src/target_discovery.py` + `results/figures/05_*` (`1.16 MB`) + `06_*` + `alphamissense_surface_targets.csv` remain tracked | Scope ambiguity and bloated Git repository (`>1 MB` obsolete PNG tracked) | Clarify/archive legacy 11-target scripts & outputs out of active release branch and remove stale 11-target CLI text | No (Fix recommended) |
| `MOD-05` | **MODERATE** | `src/development_atlas.py:51-55`, `king2021_tonsil_bcells.h5ad`, Report Section 4 | Excludes `2,241` Jardine `pre B progenitor` cells without explanation in prose; `King 2021` merges `*_Total` and `*_MBC` FACS fractions per donor | Opaque developmental filtering and potential FACS enrichment bias in King Memory B proportions | Disclose `2,241` excluded Jardine `pre B progenitor` cells and stratify `King 2021` by `Total` vs `MBC` sorting fraction | No (Fix recommended) |
| `MOD-06` | **MODERATE** | `src/visualize.py`, `phase8_08_antigen_escape_analysis.png`, `phase8_09_normal_tissue_safety.png` | `phase8_08` Panel B lacks CI/n/units/FDR & variant panels; `phase8_09` has 39/47 `N/S` GTEx columns and overflowing spleen TPM labels | Reduced publication readability and incomplete visual synthesis | Add 95% CI, `n=7`, FDR, and units to `phase8_08` Panel B; widen/reformat `phase8_09` spleen labels | No (Fix recommended) |
| `MOD-07` | **MODERATE** | `README.md:60, 79`, `src/coexpression.py:1666` | `python src/coexpression.py` fails without `--run-phase5-validation`; `README.md` says thresholds `>0, >1, >2` vs actual `0.0, 1.0, 4.0` | Quickstart CLI command fails out of the box | Update `README.md` to `python src/coexpression.py --run-phase5-validation` and thresholds `0, 1, 4` | No (Fix strongly recommended) |
| `LOW-01` | **LOW** | `data/processed/gse32018_mcl_bulk.h5ad` | All `37` samples carry `obs['tissue_char'] == 'tissue: freshly frozen lymph nodes'`, including 6 tonsils (`obs['tissue_origin']='tonsil'`) | Minor metadata ambiguity between `tissue_char` and `sample_title`-derived `tissue_origin` | Document `sample_title` vs GEO `tissue_char` resolution in Phase 3 microarray adapter docs | No |
| `LOW-02` | **LOW** | `tests/unit/test_phase7_transcript_variants.py:84`, `test_phase8_integration_validation.py:130` | Conditional `skipTest` / fallback to `None` when gitignored `.csv.gz` or `phase7_*` tables are absent | CI exercises fewer integration checks than local workspace | Add small synthetic fixture for `test_three_target_12_section_report` so CI tests full report path deterministically | No |

---

## 9. Final Release Readiness Verdict & Pre-Release Checklist

**FINAL RELEASE READINESS STATUS:** **`NOT_READY_FOR_RELEASE`**

CARTAtlas **must not** be published or tagged for public release until all **4 CRITICAL** and **6 HIGH** release blockers are resolved:

1. **[Data Lineage — `CRIT-01`]** Execute `src/preprocessing/scrna_adapters.py` and `src/preprocessing/microarray_adapter.py` on the verified GEO and reference archives to regenerate active `data/processed/*.h5ad` objects with `layers["raw_counts"]`, `uns["data_contract"]`, `uns["probe_mapping_audit"]`, and `obs["sorting_fraction"]`, then enforce `validate_data_contract()` in Phases 4–6 and rerun Phases 4–8.
2. **[Jardine ADT Protein Integration — `CRIT-02`]** Update `src/development_atlas.py::_extract_embedded_adt()` to extract `adata.uns["antibody.X"]` / `adata.uns["antibody_raw.X"]` / `adata.uns["antibody_features"]` (`CD19`, `CD20`, `CD22`), recompute Phase 6 developmental protein summaries, and update Figure 4, the scientific report, `README.md`, and `FINAL_VALIDATION_REPORT.md`.
3. **[Report & Figure Corrections — `CRIT-03`, `HIGH-03`, `HIGH-04`, `HIGH-05`, `MOD-01`, `MOD-02`, `MOD-06`, `MOD-07`]** Compute Report Section 6 prose dynamically from `phase4_mcl_microarray_ebayes.csv`, deduplicate Sections 5 & 7 (`detection_basis == "raw_counts"`), fix the broken MCL `testing_family` filter and legend placement in `phase8_05_disease_target_profiles.png`, fix x-axis biological ordering (`stage_order`) and label overlap in `phase8_04_bcell_development_atlas.png`, disclose exact AlphaGenome window coordinates/coverage %, and fix `README.md` CLI/module references.
4. **[Statistical Rigor — `HIGH-01`, `HIGH-02`]** Remove pooled-cell Spearman p-values from `analyze_sequencing_depth_sensitivity()` in favor of within-donor summaries, and either benchmark `smyth_ebayes_moderated_t()` against R/Bioconductor `limma::eBayes` or remove the unverified `limma_equivalent` claim.
5. **[Git Hygiene, Licensing & Observed CI — `CRIT-04`, `HIGH-06`]** Obtain repository owner confirmation and add a root `LICENSE`, clean/remove or regenerate the `7` tracked legacy provenance JSONs containing `/Users/` paths (and obsolete 11-target artifacts), commit all Phase 1–8 changes cleanly, regenerate provenance on a clean working tree (`git_dirty = False`), push to GitHub, and verify `.github/workflows/ci.yml` passes remotely.
