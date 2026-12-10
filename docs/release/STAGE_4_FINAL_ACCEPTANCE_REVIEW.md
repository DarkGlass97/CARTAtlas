# CARTAtlas — Stage 4 Final Acceptance Review & Output Consolidation

**Branch:** `release/r1` | **Date:** `2026-12-10` | **Verdict:** **`APPROVED`**

## 1. Executive Verdict & Target Scope Governance

Stage 4 data integration, validation, statistical recomputation, figure consolidation, and traceability verification are **`APPROVED`** for release-candidate progression to Stage 5 archival/repository cleanup.

- **Primary Biological Target Scope (`strict`):** `CD19`, `MS4A1` (`CD20`), and `CD22` only across all Phase 4–8 primary modules, tables, figures (`phase8_01`–`05`, `07`–`09`, `stage4_01`), and `results/reports/cartatlas_three_target_scientific_report.md`.
- **Conditional Secondary Expression Layer (`isolated`):** `TNFRSF13C` (`BAFF-R`), `CD79B`, `ROR1`, and `CD37` remain isolated inside `results/tables/stage4_secondary_targets_eligible_summary.csv` and `results/figures/stage4_02_secondary_targets_eligible_layer.png`, strictly filtered by disease-specific clinical/expression eligibility (`docs/release/stage3_target_data_eligibility.csv`). B-ALL `CD79B`/`CD37`/`ROR1` and MCL `CD37` remain withheld.
- **Disease & Normal Reference Scope:** R/R B-ALL (`GSE130116`, `GSE153358`, `GSE153697`, `GSE132509`), LBCL/DLBCL (`GSE182434`, `ROIDER_2020_HEIDATA`), MCL (`GSE32018`, `GSE303064`), and normal B-cell development (`Jardine 2021` fetal BM RNA+ADT, `King 2021` pediatric tonsil RNA, `GSE182434` tonsil `T2` Plasma Cell control, `GSE132509` separated healthy pediatric `PBMMC`).

---

## 2. Locked Output Policy Compliance (CSV + PNG Only)

- **Generated PDF Removal (`10/10` deleted):** All 10 generated PDF exports under `results/figures/` (`phase8_01_sequence_length_comparison.pdf`, `phase8_02_gc_percentage_comparison.pdf`, `phase8_03_nucleotide_composition_qc.pdf`, `phase8_04_bcell_development_atlas.pdf`, `phase8_05_disease_target_profiles.pdf`, `phase8_07_target_coexpression_combinations.pdf`, `phase8_08_antigen_escape_analysis.pdf`, `phase8_09_normal_tissue_safety.pdf`, `stage4_01_complementary_primary_cohorts.pdf`, `stage4_02_secondary_targets_eligible_layer.pdf`) were deleted. Zero source/reference PDFs existed in the repository; `0` `.pdf` files remain anywhere in the working tree.
- **Code Prevention:** Removed all `.pdf` `savefig()` calls from `generate_phase8_figures()` and `generate_stage4_complementary_figures()` in `src/visualize.py`, and updated `tests/unit/test_stage4_remediation.py` (`assertNotIn(".pdf", src_viz)`) so future runs emit strictly `.png` figures and `.csv` tables.

---

## 3. `GSE303064` Decision & Reporting Alignment

`GSE303064` (`125,203` cells across `20` samples / `11` patients, `4` paired Primary/Relapse cases) remains in Stage 4 with accepted absence of author-provided cell-type annotations:

- **No Synthetic Cell-Type Inference:** No automated or heuristic malignant B-cell classification was added.
- **Patient-Level Whole-Sample Aggregation & Explicit Disclosure:** All prose and figure labels (`results/figures/stage4_01_complementary_primary_cohorts.png` Panel C and `docs/release/STAGE_4_DATA_ANALYSIS_REPORT.md` Section 3.2) are aligned strictly to equal-weight patient-level `raw_counts > 0` detection means across unsorted whole-sample cells (**not malignant B-cell specific**):
  - **Primary MCL (`n=8` patients):** `CD19` `25.0%`, `MS4A1` `49.9%`, `CD22` `27.0%`.
  - **Relapse MCL (`n=7` patients):** `CD19` `39.6%`, `MS4A1` `60.2%`, `CD22` `33.1%`.
- **Controlled Raw Access:** Documentation preserves that GEO provides processed 10x HDF5 matrices while raw FASTQs are controlled-access on SND (`doi:10.48723/kfy8-5r05`).

---

## 4. Normal B-Cell Developmental Atlas & Complete Removal of `BoneMarrowMap`

- **Complete `CELLXGENE_BONEMARROWMAP` Removal:** Removed every entry and reference from `config/dataset_manifest.yaml`, `docs/release/stage3_dataset_inventory.csv`, `docs/release/stage3_dataset_selection_matrix.csv`, `docs/release/stage3_search_strategy.md`, `docs/release/STAGE_3_DATA_DISCOVERY_REPORT.md`, `docs/release/stage4_data_inventory.csv`, `docs/release/stage4_dataset_validation_report.md`, and `docs/release/STAGE_4_DATA_ANALYSIS_REPORT.md`. `load_dataset_manifest()` validates cleanly (`['GSE130116', 'GSE132509', 'GSE182434', 'GSE184031', 'GSE32018']`) with `0` remaining occurrences across active configuration, code, tests, or Stage 3/4 release tables/reports.
- **Active Developmental Coverage & Explicit Unsampled Stages:** Normal B-cell developmental reference analyses use `Jardine 2021` (fetal BM RNA + `CD19`/`CD20`/`CD22` CITE-seq ADT, `donor_id='pooled'`), `King 2021` (pediatric tonsil RNA across `n=7` donors, `Total` `23,796` vs `MBC_enriched` `1,932` strictly separated), and single-donor `GSE182434` Tonsil `T2` (`Plasma Cell`, `n=20`). Stages **`Pre-BI`**, **`Large Pre-BII`**, **`Small Pre-BII`**, and **`Transitional B`** remain explicitly documented and rendered as `not_sampled_in_dataset` (`N/S` in `phase8_04`).
- **Sorting-Fraction Collision Defect Resolved:** Fixed `src/development_atlas.py` (`sorting_fraction` added to unsampled rows, `rna_cols`, and `protein_cols`) and `src/visualize.py` (`"sorting_fraction"` included in `plot_bcell_development_atlas()` merge keys). Regenerated `results/tables/phase6_bcell_development_rna_summary.csv` (`213` rows, `0` duplicate stratification keys; King `Total=60`, `MBC_enriched=60`, `not_applicable=21`) and visually verified `results/figures/phase8_04_bcell_development_atlas.png` cleanly separates `Total` and `MBC_enriched` columns.

---

## 5. Independent Verification of Phase 4, 5, 6, 7 & Report Real-Data Execution

| Pipeline Stage | Verification Status | Reconstructed / Validated Input Sources | Key Output Tables & Audit Notes |
|---|---|---|---|
| **Phase 4 (`stats_engine`)** | `VERIFIED_REAL_DATA` | `data/processed/gse32018_mcl_bulk_reconstructed.h5ad`, `data/processed/gse130116_rr_ball_bcells_reconstructed.h5ad`, `data/processed/gse182434_lbcl_malignant_bcells_reconstructed.h5ad` | `phase4_statistics_provenance.json` (`2026-12-10T08:22:37Z`); strictly `CD19`, `MS4A1`, `CD22`; MCL method explicitly labeled `python_smyth2004_ebayes_unbenchmarked_against_r_limma`; R/R B-ALL paired DESeq2 (`n=7`). |
| **Phase 5 (`coexpression`)** | `VERIFIED_REAL_DATA` | `data/processed/gse182434_lbcl_malignant_bcells_reconstructed.h5ad`, `data/processed/gse130116_rr_ball_bcells_reconstructed.h5ad` | `phase5_rna_detection_coexpression_provenance.json` (`2026-12-10T08:22:43Z`); strictly `CD19`, `MS4A1`, `CD22` + 4 approved RNA co-detection combinations; `CD19+CD20+` and `1:5` sorting caveats preserved. |
| **Phase 6 (`development_atlas` & `safety`)** | `VERIFIED_REAL_DATA` | `data/processed/jardine2021_fetal_bm_blineage_reconstructed.h5ad`, `data/processed/king2021_tonsil_bcells_reconstructed.h5ad`, `data/processed/gse182434_lbcl_reconstructed.h5ad` | Regenerated `phase6_development_safety_provenance.json` (`2026-12-10T09:23:17Z`) with `generate_figure=False` default; `213` stratified RNA/protein rows (`0` colliding keys); GTEx v10 + HPA v26.0 across 53 tissues. |
| **Phase 7 (`antigen_escape`)** | `VERIFIED_REAL_DATA` | Verified MANE Select RefSeq FASTA/metadata (`NM_001770.6`, `NM_152866.3`, `NM_001771.4`) + curated AlphaMissense/AlphaGenome inputs | `phase7_antigen_escape_provenance.json`; all 3 ORFs `cds_valid_orf=True`; theoretical saturation predictions explicitly isolated from experimental escape. |
| **Integrated Scientific Report** | `VERIFIED_REGENERATED` | 17 validated CSVs (`phase4_*`, `phase5_*`, `phase6_*`, `phase7_*`, `genoqc_sequence_metrics.csv`) | Regenerated `results/reports/cartatlas_three_target_scientific_report.md` (`2026-12-10T09:23:24Z`); `validate_markdown_tables()` passed with `0` retired symbols. |

---

## 6. 22-PNG Visual Inspection & Consolidation Log

All `22` pre-consolidation PNG figures in `results/figures/` were visually inspected via `read_file` and catalogued prior to deletion in [`docs/release/figure_inventory.csv`](figure_inventory.csv):

- **Retained Final Figures (`10` PNGs — `KEEP_FINAL`):**
  1. `results/figures/phase8_01_sequence_length_comparison.png` (`2333x1609`)
  2. `results/figures/phase8_02_gc_percentage_comparison.png` (`2287x1609`)
  3. `results/figures/phase8_03_nucleotide_composition_qc.png` (`2659x1778`)
  4. `results/figures/phase8_04_bcell_development_atlas.png` (`10261x3133`, regenerated & re-inspected)
  5. `results/figures/phase8_05_disease_target_profiles.png` (`4286x1873`)
  6. `results/figures/phase8_07_target_coexpression_combinations.png` (`4013x6816`)
  7. `results/figures/phase8_08_antigen_escape_analysis.png` (`4296x1864`)
  8. `results/figures/phase8_09_normal_tissue_safety.png` (`3734x2563`)
  9. `results/figures/stage4_01_complementary_primary_cohorts.png` (`3705x3144`, regenerated & re-inspected)
  10. `results/figures/stage4_02_secondary_targets_eligible_layer.png` (`3937x1889`)

- **Deleted Non-Final PNGs (`12` deleted):**
  - `OUTDATED` (7 legacy `>3`-target / intracellular marker renders): `results/figures/01_sequence_length_comparison.png`, `02_gc_percentage_comparison.png`, `03_nucleotide_composition_qc.png`, `04_bcell_development_atlas.png`, `06_target_discovery_matrix.png`, `08_antigen_escape_analysis.png`, `09_safety_and_tme_context.png`.
  - `SCIENTIFICALLY_UNSUPPORTED` (1 cross-platform mixed-scale heatmap): `results/figures/05_disease_target_profiles.png`.
  - `DUPLICATE` (4 redundant/stale renders): `results/figures/07_target_coexpression_combinations.png`, `results/figures/phase6_04_bcell_development_atlas.png`, `results/figures/phase6_09_normal_tissue_safety.png`, `results/figures/phase7_08_antigen_escape_analysis.png`.

---

## 7. Traceability & Final Consolidated Output Inventory

- [`docs/release/figure_inventory.csv`](figure_inventory.csv): Full `22`-PNG pre-deletion visual review audit log (`10 KEEP_FINAL`, `7 OUTDATED`, `1 SCIENTIFICALLY_UNSUPPORTED`, `4 DUPLICATE`).
- [`docs/release/stage4_figure_traceability_manifest.csv`](stage4_figure_traceability_manifest.csv): PNG-only manifest for all `10` retained figures with exact byte sizes and live SHA-256 checksums.
- [`docs/release/figure_to_data_traceability.csv`](figure_to_data_traceability.csv): End-to-end lineage mapping each of the `10` final PNGs from `original_dataset -> processed_input -> analysis_function -> source_csv -> png_figure -> verified_displayed_numbers -> supported_interpretation`.
- [`docs/release/final_output_inventory.csv`](final_output_inventory.csv): Consolidated inventory of **`57`** active Stage 4 final deliverables (`10` PNG figures, `1` sequence QC CSV, `6` Phase 4 CSVs, `5` Phase 5 CSVs, `7` Phase 6 CSVs, `3` Phase 7 CSVs, `7` Stage 4 complementary CSVs, `9` Phase 9C normal atlas CSVs, `8` Stage 2–4 release CSVs, and `1` integrated Markdown scientific report). Legacy unprefixed pre-Phase-4/8 CSVs in `results/tables/` and `data/processed/` remain untouched for Stage 5 archival.

---

## 8. Offline Test Suite & Hygiene Verification

- **Offline Unit Test Suite:** `MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v` -> **`Ran 126 tests in 18.038s`** — **`OK`** (`0` failures, `0` errors, `0` skipped).
- **Markdown Table Schema Integrity:** `validate_markdown_tables()` verified on `docs/release/STAGE_4_FINAL_ACCEPTANCE_REVIEW.md`, `docs/release/STAGE_4_DATA_ANALYSIS_REPORT.md`, `docs/release/stage4_dataset_validation_report.md`, and `results/reports/cartatlas_three_target_scientific_report.md`.
- **Portable Relative Path Hygiene:** Zero user-specific absolute home-directory paths detected across updated configuration, source, tests, active Stage 4/Phase 4–8 tables, figures, scientific report, or Stage 4 acceptance documentation.

---

## 9. Remaining Limitations (Preserved Explicitly)

1. **`R`/`limma` unavailable in runtime:** `GSE32018` differential contrasts use `python_smyth2004_ebayes_unbenchmarked_against_r_limma`.
2. **Unsampled early BM / Transitional B stages:** `Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, and `Transitional B` remain explicitly `not_sampled_in_dataset` in active references (`Jardine 2021` `donor_id='pooled'`; `King 2021` lacks CITE-seq ADT).
3. **Sorting & annotation caveats:** `GSE182434` (`CD19+CD20+` FACS enrichment, `n=1` GCB), `GSE130116` (`1:5` `CD19+`/`CD19-CD45+` post-chemotherapy mix, `n=7` pairs), `GSE153358` (SuperSeries `GSE134759` overlap, not independent), `GSE153697` (`n=1` case study), and `GSE303064` (whole-sample scRNA without author cell-type labels; FASTQs controlled on SND).
4. **Stage 5 Deferred Scope:** Relocation of historical legacy artifacts into `archive/`, final `README.md` consolidation, commit, and branch push remain gated for Stage 5 pending user review.

---

## 10. Acceptance Criteria Checklist

- [x] CSV + PNG output policy enforced; `0` `.pdf` files remain; automatic `.pdf` exports disabled in `src/visualize.py`.
- [x] `GSE303064` retained without fabricated cell labels and aligned to patient-level whole-sample means (`Primary n=8`: `25.0%`, `49.9%`, `27.0%`; `Relapse n=7`: `39.6%`, `60.2%`, `33.1%`).
- [x] `CELLXGENE_BONEMARROWMAP` removed from active manifests, configs, inventories, and reports; normal atlas references restricted strictly to `Jardine 2021` and `King 2021` (+ `GSE182434 T2`).
- [x] `phase8_04` King `Total` vs `MBC_enriched` collision fixed and visually verified.
- [x] Phase 4, 5, 6, 7, and Report provenance verified against reconstructed `.h5ad` / curated inputs.
- [x] All `22` pre-consolidation PNGs visually reviewed and classified; `12` obsolete/duplicate PNGs deleted; `10` final PNGs retained cleanly.
- [x] Full traceability and consolidated output inventories created (`figure_inventory.csv`, `stage4_figure_traceability_manifest.csv`, `figure_to_data_traceability.csv`, `final_output_inventory.csv`).
- [x] Full offline test suite passed (`Ran 126 tests in 18.038s — OK`).
