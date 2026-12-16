# CARTAtlas — Release Preparation Project Summary

**Repository:** `DarkGlass97/CARTAtlas`  
**Active Branch:** `main` (single consolidated primary branch per [`docs/audit/GIT_BRANCH_AUDIT.md`](../audit/GIT_BRANCH_AUDIT.md))  
**Release Status:** `READY_FOR_RELEASE`  
**Primary Biological Scope:** `CD19`, `MS4A1` (`CD20`), and `CD22`  
**Conditional Secondary Expression Layer (Gated & Isolated):** `TNFRSF13C` (`BAFF-R`), `CD79B`, `ROR1`, `CD37`

---

## 1. Stage-by-Stage Work Completed

| Stage | Status | Summary of Work & Deliverables |
| :--- | :--- | :--- |
| **Phase 0** (Read-Only Verification) | Complete (`6eac4ac`) | Verified macOS arm64 environment, Python `3.11.18` stack, SHA-256 hashes, local `.h5ad` baseline, and audit items `E1`–`E8`; temporary `audit/` scratch directory removed during Stage 6 release cleanup. |
| **Stage 1** (Verify & Fix Open Findings) | Complete (`89e0193`, `c995b39`) | Added root MIT `LICENSE` (`2026 DarkGlass97`); superseded pre-audit pass claims in `docs/FINAL_VALIDATION_REPORT.md` & `docs/REVISION_SUMMARY.md`; fixed `MOD-01` (`docs/release/STAGE_1_REPORT.md`). |
| **Stage 2** (Clinical Evidence Table) | Complete (`82570d7`) | Queried NCBI PubMed E-utilities and ClinicalTrials.gov API v2 across LBCL, MCL, and R/R B-ALL; built 4-tier evidence table (`docs/release/stage2_clinical_evidence_table.csv`, `docs/release/STAGE_2_REPORT.md`); proposed `TNFRSF13C`, `CD79B`, `ROR1`, `CD37`. |
| **Stage 3** (Data Discovery & Adequacy) | Complete (`docs/release/STAGE_3_DATA_DISCOVERY_REPORT.md`) | Screened public human cohorts and built `docs/release/stage3_dataset_inventory.csv`, `stage3_dataset_selection_matrix.csv`, and `stage3_target_data_eligibility.csv` gating secondary disease-target pairs. |
| **Stage 4** (Integration, Remediation & Figures) | Complete & `APPROVED` (`docs/release/STAGE_4_FINAL_ACCEPTANCE_REVIEW.md`) | Remediated `CRIT-01`–`CRIT-03`, `HIGH-01`–`HIGH-05`, `F-02`, and `F-04`; ingested/reconstructed `GSE153358`, `GSE303064`, `GSE153697`, `GSE132509`, and `ROIDER_2020_HEIDATA` (`48/48` raw source SHA-256s verified); fixed King `Total` vs `MBC_enriched` collision; removed `CELLXGENE_BONEMARROWMAP`; deleted all `10` PDFs and `12` obsolete/duplicate PNGs leaving `10` final PNGs. |
| **Stage 5** (Repository Cleanup & Readiness) | Complete (`b88bd5f`, `docs/release/STAGE_5_REPOSITORY_CLEANUP_REPORT.md`) | Archived `25` legacy pre-Phase-4 outputs with path-sanitized provenance JSONs (`archive/ARCHIVE_MANIFEST.md`); deleted `.DS_Store` files; hardened `.gitignore`; fixed `GSE153697`/`ROIDER_2020` manifest citations; audited all `10` remaining PNGs; aligned core docs. |
| **Stage 5B** (Storage Minimization & Figure Correction) | Complete (`b88bd5f`, `docs/release/STAGE_5B_STORAGE_AND_FIGURE_CORRECTION_REPORT.md`) | Fixed measurement-aware rendering in `phase8_04` and `phase8_09` (omitting unsampled/unmeasured placeholders; added `tests/unit/test_stage5b_measurement_aware_figures.py`); deleted legacy H5ADs and `archive/legacy_pre_phase4/` while preserving SHA-256 records in `archive/archive_manifest.csv`. |
| **Stage 5C** (Final Storage Audit & Traceability) | Complete (`b88bd5f`, `docs/release/STAGE_5C_FINAL_STORAGE_AUDIT.md`) | Audited all `48` raw source entries (`docs/release/stage5c_raw_source_inventory.csv`); removed publicly recoverable local raw archives to minimize disk footprint while preserving URLs, sizes, and SHA-256 checksums. |
| **Branch Consolidation** | Complete (`docs/audit/GIT_BRANCH_AUDIT.md`) | Consolidated `release/r1` and `phase9-release-remediation` into a single primary `main` branch (`origin/main`), enabling `.github/workflows/ci.yml` triggers on `main`. |
| **Stage 6** (Final Consistency & Release Cleanup) | Complete (current working tree on `main`) | Removed `8` unused secondary-target FASTA files in `data/raw/` and the obsolete `audit/` scratch directory; sanitized personal paths in historical `docs/audit/` reports; reconciled `config/dataset_manifest.yaml`, `docs/data/DATA_PROVENANCE.md`, `README.md`, `docs/FINAL_VALIDATION_REPORT.md`, `docs/REVISION_SUMMARY.md`, and `PROJECT_SUMMARY.md`; regenerated `results/reports/cartatlas_three_target_scientific_report.md` and validated all outputs and `130` offline tests. |

---

## 2. Audit Findings Status (`PHASE9_RELEASE_READINESS_AUDIT.md` & `PHASE9C2_INDEPENDENT_AUDIT.md`)

| Finding | Severity | Status | Evidence (`file:line` / Deliverable) |
| :--- | :--- | :--- | :--- |
| `CRIT-01` | CRITICAL | `FIXED` | `src/statistics.py` and `src/coexpression.py` read strictly reconstructed `.h5ad` files (`gse32018_mcl_bulk_reconstructed.h5ad`, `gse182434_lbcl_malignant_bcells_reconstructed.h5ad`, `gse130116_rr_ball_bcells_reconstructed.h5ad`) with `validate_data_contract()`. |
| `CRIT-02` | CRITICAL | `FIXED` | `src/development_atlas.py::generate_phase6_bcell_development_outputs()` reads reconstructed Jardine (`CD19`/`CD20`/`CD22` CITE-seq ADT preserved in `obsm`), King (`Total` vs `MBC_enriched` stratified), and `GSE182434` T2 (`phase8_04` Panel B renders Jardine ADT). |
| `CRIT-03` | CRITICAL | `FIXED` | `src/generate_report.py::generate_three_target_scientific_report()` computes MCL numbers dynamically from `phase4_mcl_microarray_ebayes.csv`. |
| `CRIT-04` | CRITICAL | `FIXED` | Legacy provenance JSONs were sanitized and deleted in Stage 5B (checksums preserved in `archive/archive_manifest.csv`); historical `docs/audit/` personal paths sanitized in Stage 6; zero personal usernames remain in tracked files. |
| `HIGH-01` | HIGH | `FIXED` | `src/statistics.py` explicitly records `python_smyth2004_ebayes_unbenchmarked_against_r_limma` (`Rscript`/`limma` absent in runtime). |
| `HIGH-02` | HIGH | `FIXED` | `src/coexpression.py` (`analyze_sequencing_depth_sensitivity()`) omits invalid pooled cell-level p-values (`biological_unit_of_observation = donor`). |
| `HIGH-03` | HIGH | `FIXED` | `src/generate_report.py` and `src/visualize.py` apply `detection_basis == "raw_counts"` filter cleanly. |
| `HIGH-04` | HIGH | `FIXED` | `src/visualize.py::plot_phase8_disease_profiles()` queries `mcl_vs_normal_lymph_node` and `mcl_vs_reactive_tonsil` cleanly. |
| `HIGH-05` | HIGH | `FIXED` | `src/visualize.py::plot_bcell_development_atlas()` orders columns by `stage_order`, stratifies `sorting_fraction` (`Total` vs `MBC_enriched`), and avoids text overlap. |
| `HIGH-06` | HIGH | `FIXED` | Root MIT `LICENSE` committed; `130` deterministic offline tests pass; repository consolidated on `main` (activating `.github/workflows/ci.yml`). |
| `MOD-01` | MODERATE | `FIXED` | Non-existent `src/preprocessing.py` references replaced with `src/preprocessing/`. |
| `MOD-02`–`MOD-07` | MODERATE | `FIXED` | Stage 5B measurement-aware figure corrections and Stage 6 cross-document consistency reconciliation completed. |
| `9C2 F-01..F-05` | MEDIUM/LOW | `FIXED` | Added `king_paired_stage_stratified_comparison.csv`, fixed `n<=1` IQR -> `NaN`, added `phase6_development_safety_provenance.json`, set `generate_figure=False` default on legacy Phase 6 call. |

---

## 3. Dataset Acceptance, Exclusion & Reference Summary (`config/dataset_manifest.yaml`)

| Dataset / Source | Manifest Status | Decision Rationale |
| :--- | :--- | :--- |
| `GSE182434` (LBCL scRNA-seq) | `included` (reconstructed) | `4` DLBCL (`3` ABC, `1` GCB; `3,353` malignant B cells) + Tonsil `T2` (`20` Plasma Cells); `FL` excluded; `CD19+/CD20+` FACS bias cross-checked via `ROIDER_2020_HEIDATA`. |
| `GSE32018` (MCL bulk microarray) | `included` (reconstructed) | `24` MCL tumors vs `7` reactive lymph nodes and `6` reactive tonsils on `GPL6480` (`log2_ratio_normalized`, median probe collapse). |
| `GSE130116` (R/R B-ALL scRNA-seq) | `included` (reconstructed) | `7` matched diagnosis/relapse patients + `4` healthy BM (`159,703` total / `28,073` B-lineage); `1:5` `CD19+:CD19-CD45+` sort flagged. |
| `GSE153358` (B-ALL CITE-seq) | `included` (complementary, reconstructed) | `4` B-ALL patients x `3` timepoints (`42,621` cells, RNA + `CD19`/`CD20`/`CD22` ADT); overlaps `GSE130116` (`GSE134759`), not independent. |
| `GSE303064` (MCL scRNA-seq) | `included` (complementary, reconstructed) | `20` samples / `11` patients (`125,203` cells, `4` P/R pairs); whole-sample GEO HDF5 without author cell labels (accepted limitation; FASTQs on SND). |
| `ROIDER_2020_HEIDATA` (Unsorted DLBCL/rLN) | `included` (complementary, reconstructed) | `3` unsorted DLBCL + `3` reactive LN (`16,214` cells, `CC BY 4.0`, `FL`/`tFL` excluded); quantifies `GSE182434` FACS bias. |
| `GSE132509` (Pediatric ALL + PBMMC) | `reference_only` (reconstructed) | `26,339` diagnosis B-ALL (`ETV6-RUNX1`, `HHD`) separated strictly from `6,897` healthy pediatric `PBMMC`; `5,686` `PRE-T` excluded; not paired relapse. |
| `GSE153697` (Post-CAR-T B-ALL) | `reference_only` (reconstructed) | `n=1` patient (`2,919` cells, `4` hashed `T1`/`T2` `CD19+`/`CD19-` groups); strictly single-patient descriptive case study. |
| `JARDINE_2021` & `KING_2021` | `reference_only` (reconstructed) | `Jardine` fetal BM (`3,507` B-lineage, `pooled`, RNA + ADT) & `King` pediatric tonsil (`25,728` cells, `7` donors, `Total` vs `MBC_enriched`, RNA only). Zero-loss reference in `results/phase9c_normal_bcell_atlas/`; Phase 6 (`phase6_bcell_development_rna_summary.csv`, `phase8_04`) drops `2,489` Jardine and `788` King cells (`unknown_stage_policy="exclude"`). `Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, `Transitional B` unsampled. |
| `GTEX_V10`, `HPA_V26`, `ALPHAMISSENSE`, `ALPHAGENOME` | `reference_only` | Normal-tissue RNA/IHC (`HPA v26.0` active) and theoretical variant impact (`sdk==2.1.0`). |
| `GSE184031` (MCL TME scRNA-seq) | `excluded` (`tme_only_mode`) | `CD19`-depleted PBMCs (`5,849` cells); blocked from B-cell target quantification. |
| `CELLXGENE_BONEMARROWMAP` | `excluded` (removed) | Explicitly excluded from active manifests, code, and reports per owner decision. |

---

## 4. Final Verification & Release Status

- **Offline `unittest` suite (`MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests`):** **`Ran 133 tests` — `OK`** (`0` failures, `0` errors, `0` skipped; includes `tests/unit/test_phase5_slice_safety.py`).
- **Count Reconciliation & Fix Reports:** [`docs/release/COUNT_RECONCILIATION.md`](COUNT_RECONCILIATION.md) and [`docs/release/COUNT_FIX_REPORT.md`](COUNT_FIX_REPORT.md).
- **Phase 8 Integration Validation (`run_phase8_full_validation()`):** **`status = passed`** (`22` CSVs, `5` provenance JSONs, `8` Phase 8 PNGs + `2` Stage 4 PNGs = `10` retained PNGs, `14` Markdown tables validated, `0` retired targets leaked).
- **Release Verdict:** **`READY_FOR_RELEASE`** on `main`.
