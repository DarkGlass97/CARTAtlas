# CARTAtlas — Stage 4 Data Integration, Remediation, Analysis & Figure Reconstruction Report

**Branch:** `release/r1` (built on `phase9-release-remediation`)  
**Primary Biological Target Scope:** `CD19`, `MS4A1` (`CD20`), `CD22`  
**Disease Scope:** Relapsed/Refractory B-ALL (`R/R B-ALL`), Large B-Cell Lymphoma (`LBCL`/`DLBCL`), Mantle Cell Lymphoma (`MCL`)  
**Conditional Secondary Expression Layer:** `TNFRSF13C`, `CD79B`, `ROR1`, `CD37` (evaluated strictly where eligible per `docs/release/stage3_target_data_eligibility.csv` and stored strictly separately from primary outputs)  

---

## 1. Audit Remediation Status (`CRIT`, `HIGH`, Phase 9C Findings)

| Finding | Severity | Remediation Implemented & Verified | Code / Test Evidence | Status |
| :--- | :--- | :--- | :--- | :--- |
| `CRIT-01` | CRITICAL | Switched `generate_phase4_validated_outputs()` and `generate_phase5_validated_outputs()` strictly to reconstructed `.h5ad` inputs (`gse32018_mcl_bulk_reconstructed.h5ad`, `gse182434_lbcl_malignant_bcells_reconstructed.h5ad`, derived `gse130116_rr_ball_bcells_reconstructed.h5ad` [`28073 x 33538`, `0` count mismatches vs. legacy]) with `validate_data_contract()` and explicit `raw_counts` layer usage (`subtype_col="published_coo"` for reconstructed `GSE182434`). | `src/statistics.py`, `src/coexpression.py`, `src/preprocessing/scrna_adapters.py` (`derive_gse130116_bcells_subset`), `tests/unit/test_stage4_remediation.py` | **FIXED** |
| `CRIT-02` | CRITICAL | Switched `generate_phase6_bcell_development_outputs()` to reconstructed `jardine2021_fetal_bm_blineage_reconstructed.h5ad` (preserving measured `CD19`/`CD20`/`CD22` CITE-seq ADT via `extract_jardine_target_adt()`), `king2021_tonsil_bcells_reconstructed.h5ad`, and `gse182434_lbcl_reconstructed.h5ad` (Tonsil `T2`); removed `"0 CITE-seq ADT"` text from `src/visualize.py` and `src/generate_report.py`; Figure 4 Panel B renders Jardine ADT signal while marking King/T2 `Not meas.`. | `src/development_atlas.py`, `src/visualize.py`, `src/generate_report.py`, `results/tables/phase6_bcell_development_protein_summary.csv` | **FIXED** |
| `CRIT-03` | CRITICAL | Replaced hardcoded MCL microarray numbers and stale R/R B-ALL / ADT claims in `generate_three_target_scientific_report()` with dynamic extraction from `phase4_mcl_microarray_ebayes.csv` and `phase4_rr_ball_paired_pseudobulk_stats.csv`. | `src/generate_report.py`, `tests/unit/test_stage4_remediation.py` | **FIXED** |
| `HIGH-01` | HIGH | Renamed Python Smyth empirical Bayes method label to `python_smyth2004_ebayes_unbenchmarked_against_r_limma` (`Rscript`/`limma` not installed in environment). | `src/statistics.py`, `results/tables/phase4_mcl_microarray_ebayes.csv`, `tests/unit/test_phase4_statistics.py` | **FIXED** |
| `HIGH-02` | HIGH | Removed invalid cell-level pooled Spearman *p*-values in `analyze_sequencing_depth_sensitivity()`; computes descriptive within-donor median Spearman *r* with `depth_detection_spearman_p = NaN`, `p_value_status = omitted_cell_level_pseudoreplication_avoided`, `biological_unit_of_observation = donor`. | `src/coexpression.py`, `results/tables/phase5_depth_and_threshold_sensitivity.csv`, `tests/unit/test_stage4_remediation.py` | **FIXED** |
| `HIGH-03` | HIGH | Added explicit `detection_basis == "raw_counts"` filter in `generate_three_target_scientific_report()` (Sections 5 and 7) and `plot_phase8_disease_profiles()`. | `src/generate_report.py`, `src/visualize.py`, `tests/unit/test_stage4_remediation.py` | **FIXED** |
| `HIGH-04` | HIGH | Fixed `plot_phase8_disease_profiles()` Panel B `testing_family` filter (`mcl_vs_normal_lymph_node`, `mcl_vs_reactive_tonsil`), added fail-fast check if contrast slices are empty, and moved Panel A legend to `upper left` (`ylim 0..128`). | `src/visualize.py`, `results/figures/phase8_05_disease_target_profiles.png`, `tests/unit/test_stage4_remediation.py` | **FIXED** |
| `HIGH-05` | HIGH | Ordered Figure 4 by biological `stage_order` before `source_dataset`, stratified `Total` vs `MBC_enriched`, removed `"Phase 8:"` title prefix, moved bottom caveat cleanly inside `xlabel`, and standardized figure outputs strictly to 300 DPI `.png`. | `src/visualize.py`, `results/figures/phase8_04_bcell_development_atlas.png` | **FIXED** |
| `F-02` | PHASE 9C | Preserved donor-aggregate `king_paired_fraction_comparison.csv` (flagged `donor_aggregate_all_stages_pooled_see_stage_stratified`) and added stage-stratified paired table `king_paired_stage_stratified_comparison.csv` (`150` within-stage donor/target pairs excluding unpaired `BCP2`). | `src/development_atlas.py`, `results/phase9c_normal_bcell_atlas/king_paired_stage_stratified_comparison.csv` | **FIXED** |
| `F-04` | PHASE 9C | Updated `_summarize_rna_donor_and_dataset()` to return `NaN` for `donor_iqr_detection_fraction` whenever `n_donors <= 1` (`18/18` single/pooled strata now `NaN`). | `src/development_atlas.py`, `results/phase9c_normal_bcell_atlas/target_gene_rna_summary.csv` | **FIXED** |

---

## 2. Dataset Intake & Validation Summary

All local source checksums (`48/48` registered files across `datasets`, `complementary_stage4_datasets`, and `reference_atlases`) passed `verify_source_file_checksums(strict=True)` with `0` mismatches. Free disk space after reconstruction: `12.62 GiB`. Full details live in [`docs/release/stage4_data_inventory.csv`](stage4_data_inventory.csv) and [`docs/release/stage4_dataset_validation_report.md`](stage4_dataset_validation_report.md).

| Dataset ID | Accession / Source | Shape (cells x vars) | Validation Status | Key Provenance & Limitation Summary |
| :--- | :--- | :--- | :--- | :--- |
| Primary LBCL scRNA | `GSE182434` | `28416 x 49632` (full) / `3353 x 49632` (malignant B) | **VALIDATED_WITH_LIMITATIONS** | Reconstructed sparse raw counts; CD19+/CD20+ FACS sorting bias; GCB `n=1` donor. |
| Primary MCL Microarray | `GSE32018` | `37 x 19528` (`24` MCL vs `13` ctrl) | **VALIDATED_WITH_LIMITATIONS** | Reconstructed GEO Agilent `log2` ratios (`0` mismatches); Smyth eBayes unbenchmarked against R `limma`. |
| Primary R/R B-ALL scRNA | `GSE130116` | `159703 x 33538` (full) / `28073 x 33538` (B-lineage) | **VALIDATED_WITH_LIMITATIONS** | Reconstructed sparse subset (`0` count diff vs. legacy); 1:5 CD19+/CD19-CD45+ sort; `7` paired dx/rel patients. |
| Normal Fetal BM CITE-seq | `Jardine 2021` | `8978 x 35469` (full) / `3507 x 35469` (B-lineage) | **VALIDATED_WITH_LIMITATIONS** | `donor_id='pooled'` descriptive only; raw/normalized `CD19`/`CD20`/`CD22` ADT in `obsm`. |
| Normal Pediatric Tonsil | `King 2021` | `25728 x 19517` | **VALIDATED_WITH_LIMITATIONS** | `7` donors; `Total` vs `MBC_enriched` kept separate (`150` stage-stratified paired rows); RNA only (`no ADT`). |
| B-ALL CITE-seq Complement | `GSE153358` | `42621 x 21215` + ADT `(42621, 3)` | **VALIDATED_WITH_LIMITATIONS** | Non-independent cohort (`GSE134759` SuperSeries shared with `GSE130116`); `4` donors (`ETV003`, `PH002`, `PH003`, `MLL001`); 1:5 sort. |
| MCL scRNA Complement | `GSE303064` | `125203 x 36601` (`20` samples / `11` patients) | **VALIDATED_WITH_LIMITATIONS** | Public GEO CellRanger HDF5 matrices (`4` paired P/R patients: `MC3`, `MC202`, `MC205`, `MC206`); raw FASTQs controlled at SND; no author cell labels. |
| Post-CAR-T Case Study | `GSE153697` | `2919 x 33538` | **VALIDATED_WITH_LIMITATIONS** | Descriptive `n=1` patient only (`T1-CD19pos`, `T1-CD19neg`, `T2-CD19pos`, `T2-CD19neg`); no population inference. |
| Pediatric B-ALL Diagnosis | `GSE132509` | `26339 x 33694` | **VALIDATED_WITH_LIMITATIONS** | `4` `ETV6-RUNX1` + `2` `HHD` diagnosis samples; `5,686` `Pre-T ALL` cells excluded; PMID corrected to `32415257`. |
| Healthy Pediatric BM Ref | `GSE132509` | `6897 x 33694` | **VALIDATED_WITH_LIMITATIONS** | `PBMMC_1..3` healthy pediatric bone marrow mononuclear controls separated strictly from leukemia; cluster `B cells + Mono` mixes monocytes. |
| Unsorted DLBCL / rLN | `ROIDER_2020_HEIDATA` | `16214 x 32991` | **VALIDATED** | Unsorted nodal `DLBCL1-3` (`8,691` `MalignantB`) + `rLN1-3` (`3,424` `HealthyB`) across common Ensembl genes (`FL`/`tFL` excluded). |
| MCL TME-only scRNA | `GSE184031` | `5849` cells | **REJECTED_WITH_REASON** | CD19-depleted PBMCs; excluded from malignant B-cell quantification (TME-only mode permitted). |

---

## 3. Verified Quantitative Results (Recomputed Core + Stage 4 Complementary)

### 3.1 Recomputed Core Three-Target Outputs (`CD19`, `MS4A1` [CD20], `CD22`)

- **LBCL (`GSE182434` malignant B cells, `raw_counts > 0`, `CD19+CD20+` sorted):**
  - `ABC` (`n=3` donors, `2,498` cells): `CD19` `82.4%`, `MS4A1` `94.9%`, `CD22` `60.7%`.
  - `GCB` (`n=1` donor descriptive only, `825` cells): `CD19` `80.6%`, `MS4A1` `97.9%`, `CD22` `52.4%`.
- **MCL (`GSE32018` Agilent `log2` ratios, `python_smyth2004_ebayes_unbenchmarked_against_r_limma`, `24` MCL vs `13` ctrl):**
  - `vs_all_normal_controls`: `CD19` `log2FC = -0.807` (`FDR = 0.062`), `MS4A1` `log2FC = +0.510` (`FDR = 0.117`), `CD22` `log2FC = +0.351` (`FDR = 0.062`).
  - Control sensitivity confirms site dependence (`CD19` vs tonsil `log2FC = -1.463`, `FDR = 0.011` vs LN `log2FC = -0.245`, `FDR = 0.603`).
- **R/R B-ALL (`GSE130116` B-lineage, `n=7` paired patients, `pydeseq2_paired_pseudobulk_wald`, `~ patient_id + timepoint`):**
  - `CD19` `log2FC = -0.5262` (`p = 0.0541`, `FDR = 0.1624`), `MS4A1` `log2FC = +0.2935` (`FDR = 0.4601`), `CD22` `log2FC = +0.1774` (`FDR = 0.4601`).
- **Normal B-Cell Development CITE-seq ADT (`Jardine 2021` Fetal BM, background-normalized ADT):**
  - `Pro-B`: `CD19` `5.45`, `CD22` `4.03`, `MS4A1/CD20` `0.44`.
  - `Immature B`: `CD19` `6.35`, `CD22` `4.78`, `MS4A1/CD20` `2.84`.
  - `Mature Naive B`: `CD19` `7.59`, `CD22` `8.27`, `MS4A1/CD20` `15.91`.

### 3.2 Stage 4 Complementary Cohorts (Modality-Separated)

- **`GSE153358` (`B` cells, `n=4` donors; non-independent `GSE134759`):**
  - RNA detection (`raw_counts > 0`): Diagnosis vs Relapse mean `CD19` `39.8% -> 26.5%`, `CD22` `41.3% -> 24.8%`, `MS4A1` `17.0% -> 13.5%`.
  - Paired CITE-seq normalized ADT (Diagnosis vs Relapse): `CD19` `2.05 -> 1.69`, `CD22` `1.97 -> 1.31`, `MS4A1/CD20` `0.24 -> 0.12`.
- **`GSE303064` MCL scRNA-seq (`n=11` patients / `20` unsorted whole samples; no author cell labels):**
  - Equal-weight patient-level mean RNA detection across all sample cells (`Primary n=8 patients` vs `Relapse n=7 patients`, `4` matched pairs; **unsorted whole-sample cells, not malignant B-cell specific**): `CD19` `25.0% -> 39.6%`, `MS4A1` `49.9% -> 60.2%`, `CD22` `27.0% -> 33.1%` (`results/tables/stage4_gse303064_mcl_primary_targets_summary.csv`, `stage4_gse303064_mcl_codetection_summary.csv`).
- **`ROIDER_2020_HEIDATA` Unsorted DLBCL vs rLN (Cross-Check for `GSE182434` FACS Sorting Bias):**
  - Unsorted `MalignantB` (`DLBCL1-3`): `CD19` `68.7%`, `CD22` `42.3%`, `MS4A1` `39.3%` vs sorted `GSE182434` `80.6–97.9%`, quantifying the upward effect of `CD19+CD20+` FACS selection in `GSE182434`.
  - Unsorted `HealthyB` (`rLN1-3`): `CD19` `56.7%`, `CD22` `61.1%`, `MS4A1` `97.1%`.
- **`GSE153697` Post-CD19 CAR-T Case Study (`n=1` patient, descriptive only):**
  - Pre-CAR-T `T1-CD19pos` (`n=1,189`) vs `T1-CD19neg` (`n=524`) `CD19` RNA: `71.4%` vs `4.8%`; post-CAR-T `T2-CD19pos` (`n=442`) vs `T2-CD19neg` (`n=764`) `CD19` RNA: `36.2%` vs `46.5%` (consistent with surface epitope loss despite retained transcript).
- **`GSE132509` Diagnosis B-ALL vs Healthy Pediatric BM (`Pre-T` excluded):**
  - Diagnosis clusters (`ETV6-RUNX1` / `HHD` mean): `CD19` `34.1%` / `30.2%`, `CD22` `21.4%` / `29.3%`, `MS4A1` `19.4%` / `27.6%`. Healthy `PBMMC` cluster summaries kept strictly separate in `stage4_gse132509_pediatric_ball_and_healthy_summary.csv`.

### 3.3 Conditional Secondary Expression Layer (Strictly Gated & Isolated)

From `results/tables/stage4_secondary_targets_eligible_summary.csv` (strictly filtered to `ELIGIBLE_FOR_EXPRESSION_REVIEW` per `docs/release/stage3_target_data_eligibility.csv`):
- **LBCL (`TNFRSF13C`, `CD79B`, `ROR1`, `CD37`):** In `GSE182434` sorted vs `ROIDER_2020` unsorted `MalignantB`, `CD37` (`96.5%` vs `94.5%`) and `CD79B` (`93.6%` vs `99.0%`) are broadly detected; `TNFRSF13C` is moderate (`30.7%` vs `28.6%`); `ROR1` is near-absent (`0.35%` vs `0.12%`).
- **MCL (`TNFRSF13C`, `CD79B`, `ROR1`; `CD37` withheld pending subgroup verification):** In `GSE32018` (`log2FC` MCL vs Ctrl) & `GSE303064` (scRNA detection), `ROR1` shows `+2.28` bulk `log2` enrichment (`34.6%` scRNA), `TNFRSF13C` `+0.84` (`37.7%` scRNA), `CD79B` `+0.12` (`46.1%` scRNA).
- **R/R B-ALL (`TNFRSF13C` only; `CD79B`, `ROR1`, `CD37` excluded):** `TNFRSF13C` donor-mean detection is `19.1%` (`GSE130116`, `n=7`) and `14.9%` (`GSE132509` diagnosis B-ALL blasts, `n=6`).

---

## 4. Figure & Report Traceability and Test Verification

- **Figures & Visual Inspection:** All 8 Phase 8 figures (`phase8_01`–`05`, `07`–`09`) and 2 complementary Stage 4 figures (`stage4_01`, `stage4_02`) generated strictly as 300 DPI `.png` (PDF exports disabled and obsolete PDFs removed per owner output policy) and tracked with SHA-256 checksums in [`docs/release/stage4_figure_traceability_manifest.csv`](stage4_figure_traceability_manifest.csv). Visual inspection via `read_file` verified layout fixes in `phase8_04` (King `Total` vs `MBC_enriched` stratified cleanly without collision; bottom note relocated into `xlabel`; Jardine ADT displayed) and `stage4_01` (Panel B y-limit raised to clear `1.97` ADT bar label; Panel C clearly labeled patient-level unsorted whole-sample cells).
- **Scientific Report:** [`results/reports/cartatlas_three_target_scientific_report.md`](../../results/reports/cartatlas_three_target_scientific_report.md) regenerated and validated via `validate_markdown_tables()` (`17` validated input tables, `0` retired alternative symbols).
- **Path Hygiene Scan:** `0` user-specific absolute home-directory paths in `config/`, `docs/release/stage4_*`, `docs/release/STAGE_4_DATA_ANALYSIS_REPORT.md`, `results/phase9c_normal_bcell_atlas/`, `results/tables/phase4*`, `phase5*`, `phase6*`, `stage4*`, or `results/reports/cartatlas_three_target_scientific_report*`. (Legacy provenance JSONs and prior stage docs remain untouched for Stage 5 `archive/`.)
- **Offline Unit Test Suite:**
  - Command: `MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v`
  - Result: **`Ran 126 tests in 18.038s`** — **`OK`** (`0` failures, `0` errors, `0` skipped).

---

## 5. Remaining Limitations

1. **R/`limma` unbenchmarked:** `Rscript` and Bioconductor `limma` remain absent in this runtime; `GSE32018` differential statistics explicitly carry `python_smyth2004_ebayes_unbenchmarked_against_r_limma`.
2. **Normal B-cell developmental reference coverage:** Active developmental atlas uses `Jardine 2021` (fetal BM RNA+ADT, `donor_id='pooled'`) and `King 2021` (pediatric tonsil RNA, `7` donors), leaving `Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, and `Transitional B` explicitly `not_sampled_in_dataset`.
3. **`GSE303064` public tier constraints:** Author cell-type annotations are absent from the public GEO HDF5 bundle (detection reported over unsorted whole-sample cells and never labeled malignant B-cell specific), and raw FASTQs require controlled SND access (`doi:10.48723/kfy8-5r05`).
4. **Cohort independence & sample size:** `GSE153358` overlaps `GSE130116` (`GSE134759` SuperSeries); `GSE153697` is `n=1`; `GSE182434` GCB is `n=1` with `CD19+/CD20+` FACS bias (demonstrated directly against unsorted `ROIDER_2020_HEIDATA`).
5. **Legacy artifacts:** Historical `archive/` relocation and final `README.md` / repo cleanup are deferred to Stage 5 per prompt gating.
