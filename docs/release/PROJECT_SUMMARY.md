# CARTAtlas — Release Preparation Project Summary

**Repository:** `DarkGlass97/CARTAtlas`  
**Active Branch:** `release/r1` (branched from `phase9-release-remediation`)  
**Primary Biological Scope:** `CD19`, `MS4A1` (`CD20`), and `CD22`  
**Conditional Secondary Expression Layer (Gated & Isolated):** `TNFRSF13C` (`BAFF-R`), `CD79B`, `ROR1`, `CD37`

---

## 1. Stage-by-Stage Work Completed

| Stage | Status | Summary of Work & Deliverables |
|---|---|---|
| **Phase 0** (Read-Only Verification) | Complete (`6eac4ac` on `phase9-release-remediation`) | Verified macOS arm64 environment (8 CPUs, 8 GB RAM, `18Gi` free disk), Python `3.11.18` stack, SHA-256 hashes, local `.h5ad` baseline, and specific audit items `E1`–`E8` (`audit/PHASE0_REPORT.md`). |
| **Stage 1** (Verify & Fix Open Findings) | Complete (`89e0193`, `c995b39`, pushed to `origin/release/r1`) | Created `release/r1`; added root MIT `LICENSE` (`2026 DarkGlass97`); superseded pre-audit pass claims in `docs/FINAL_VALIDATION_REPORT.md` & `docs/REVISION_SUMMARY.md`; fixed `MOD-01` (`docs/release/STAGE_1_REPORT.md`). |
| **Stage 2** (Clinical Evidence Table) | Complete (`82570d7`) | Queried NCBI PubMed E-utilities and ClinicalTrials.gov API v2 across LBCL, MCL, and R/R B-ALL; built 4-tier evidence table (`docs/release/stage2_clinical_evidence_table.csv`, `docs/release/STAGE_2_REPORT.md`); proposed `TNFRSF13C`, `CD79B`, `ROR1`, `CD37`. |
| **Stage 3** (Data Discovery & Adequacy) | Complete (`docs/release/STAGE_3_DATA_DISCOVERY_REPORT.md`) | Screened public human cohorts and built `docs/release/stage3_dataset_inventory.csv`, `stage3_dataset_selection_matrix.csv`, and `stage3_target_data_eligibility.csv` gating secondary disease-target pairs. |
| **Stage 4** (Integration, Remediation & Figures) | Complete & `APPROVED` (`docs/release/STAGE_4_FINAL_ACCEPTANCE_REVIEW.md`) | Remediated `CRIT-01`–`CRIT-03`, `HIGH-01`–`HIGH-05`, `F-02`, and `F-04`; ingested/reconstructed `GSE153358`, `GSE303064`, `GSE153697`, `GSE132509`, and `ROIDER_2020_HEIDATA` (`48/48` raw source SHA-256s verified); fixed King `Total` vs `MBC_enriched` collision; removed `CELLXGENE_BONEMARROWMAP`; deleted all `10` PDFs and `12` obsolete/duplicate PNGs leaving `10` final PNGs. |
| **Stage 5** (Repository Cleanup & Readiness) | Complete (uncommitted on `release/r1`, `docs/release/STAGE_5_REPOSITORY_CLEANUP_REPORT.md`) | Archived `25` legacy pre-Phase-4 outputs to `archive/legacy_pre_phase4/` with path-sanitized provenance JSONs (`archive/ARCHIVE_MANIFEST.md`); deleted `7` `.DS_Store` files; hardened `.gitignore`; fixed `GSE153697`/`ROIDER_2020` manifest citations; audited all `10` remaining PNGs; aligned docs (`README.md`, `DATA_PROVENANCE.md`, `PROCESSING_WORKFLOW.md`, `QC_REPORTING.md`, `LICENSING_AND_DATA_TERMS.md`, `PROJECT_SUMMARY.md`). |
| **Stage 6** (Final Scientific Report & Release) | Pending | Final integrated scientific report review, any optional non-blocking figure label polish, final CI verification, PR/release tagging after owner review. |

---

## 2. Audit Findings Status (`PHASE9_RELEASE_READINESS_AUDIT.md` & `PHASE9C2_INDEPENDENT_AUDIT.md`)

| Finding | Severity | Status | Evidence (`file:line` / Deliverable) |
|---|---|---|---|
| `CRIT-01` | CRITICAL | `FIXED` | `src/statistics.py` and `src/coexpression.py` read strictly reconstructed `.h5ad` files (`gse32018_mcl_bulk_reconstructed.h5ad`, `gse182434_lbcl_malignant_bcells_reconstructed.h5ad`, `gse130116_rr_ball_bcells_reconstructed.h5ad`) with `validate_data_contract()`. |
| `CRIT-02` | CRITICAL | `FIXED` | `src/development_atlas.py::generate_phase6_bcell_development_outputs()` reads reconstructed Jardine (`CD19`/`CD20`/`CD22` CITE-seq ADT preserved in `obsm`), King (`Total` vs `MBC_enriched` stratified), and `GSE182434` T2 (`phase8_04` Panel B renders Jardine ADT). |
| `CRIT-03` | CRITICAL | `FIXED` | `src/generate_report.py::generate_three_target_scientific_report()` computes MCL numbers dynamically from `phase4_mcl_microarray_ebayes.csv`. |
| `CRIT-04` | CRITICAL | `FIXED` | All 7 legacy provenance JSONs were moved to `archive/legacy_pre_phase4/` and sanitized to portable repo-relative paths (`archive/archive_manifest.csv`); active Phase 4–8 and Stage 4 provenance JSONs contain zero personal paths. |
| `HIGH-01` | HIGH | `FIXED` | `src/statistics.py` explicitly records `python_smyth2004_ebayes_unbenchmarked_against_r_limma` (`Rscript`/`limma` absent in runtime). |
| `HIGH-02` | HIGH | `FIXED` | `src/coexpression.py` (`analyze_sequencing_depth_sensitivity()`) omits invalid pooled cell-level p-values (`biological_unit_of_observation = donor`). |
| `HIGH-03` | HIGH | `FIXED` | `src/generate_report.py` and `src/visualize.py` apply `detection_basis == "raw_counts"` filter cleanly. |
| `HIGH-04` | HIGH | `FIXED` | `src/visualize.py::plot_phase8_disease_profiles()` queries `mcl_vs_normal_lymph_node` and `mcl_vs_reactive_tonsil` cleanly. |
| `HIGH-05` | HIGH | `FIXED` | `src/visualize.py::plot_bcell_development_atlas()` orders columns by `stage_order`, stratifies `sorting_fraction` (`Total` vs `MBC_enriched`), and avoids text overlap. |
| `HIGH-06` | HIGH | `FIXED` (root `LICENSE`) / `PENDING_STAGE_6` (remote CI check) | Root MIT `LICENSE` committed (`c995b39`); local offline suite (`126` tests) passes cleanly; remote GitHub Actions CI run on PR awaits Stage 6 push. |
| `MOD-01` | MODERATE | `FIXED` | Non-existent `src/preprocessing.py` references replaced with `src/preprocessing/`. |
| `MOD-02`–`MOD-07` | MODERATE | `MOSTLY_FIXED` (minor Stage 6 report/plot polish open) | Documentation aligned across `README.md` & `docs/`; minor visual polish items noted in `docs/release/STAGE_5_REPOSITORY_CLEANUP_REPORT.md` for Stage 6 without blocking acceptance. |
| `9C2 F-01..F-05` | MEDIUM/LOW | `FIXED` (Stage 4) | Added `king_paired_stage_stratified_comparison.csv`, fixed `n<=1` IQR -> `NaN`, added `phase6_development_safety_provenance.json`, set `generate_figure=False` default on legacy Phase 6 call. |

---

## 3. Dataset Acceptance, Exclusion & Reference Summary (`config/dataset_manifest.yaml`)

| Dataset / Source | Manifest Status | Decision Rationale |
|---|---|---|
| `GSE182434` (LBCL scRNA-seq) | `included` (reconstructed) | `4` DLBCL (`3` ABC, `1` GCB; `3,353` malignant B cells) + Tonsil `T2` (`20` Plasma Cells); `FL` excluded; `CD19+/CD20+` FACS bias cross-checked via `ROIDER_2020_HEIDATA`. |
| `GSE32018` (MCL bulk microarray) | `included` (reconstructed) | `24` MCL tumors vs `7` reactive lymph nodes and `6` reactive tonsils on `GPL6480` (`log2_ratio_normalized`, median probe collapse). |
| `GSE130116` (R/R B-ALL scRNA-seq) | `included` (reconstructed) | `7` matched diagnosis/relapse patients + `4` healthy BM (`159,703` total / `28,073` B-lineage); `1:5` `CD19+:CD19-CD45+` sort flagged. |
| `GSE153358` (B-ALL CITE-seq) | `included` (complementary, reconstructed) | `4` B-ALL patients x `3` timepoints (`42,621` cells, RNA + `CD19`/`CD20`/`CD22` ADT); overlaps `GSE130116` (`GSE134759`), not independent. |
| `GSE303064` (MCL scRNA-seq) | `included` (complementary, reconstructed) | `20` samples / `11` patients (`125,203` cells, `4` P/R pairs); whole-sample GEO HDF5 without author cell labels (accepted limitation; FASTQs on SND). |
| `ROIDER_2020_HEIDATA` (Unsorted DLBCL/rLN) | `included` (complementary, reconstructed) | `3` unsorted DLBCL + `3` reactive LN (`16,214` cells, `CC BY 4.0`, `FL`/`tFL` excluded); quantifies `GSE182434` FACS bias. |
| `GSE132509` (Pediatric ALL + PBMMC) | `reference_only` (reconstructed) | `26,339` diagnosis B-ALL (`ETV6-RUNX1`, `HHD`) separated strictly from `6,897` healthy pediatric `PBMMC`; `5,686` `PRE-T` excluded; not paired relapse. |
| `GSE153697` (Post-CAR-T B-ALL) | `reference_only` (reconstructed) | `n=1` patient (`2,919` cells, `4` hashed `T1`/`T2` `CD19+`/`CD19-` groups); strictly single-patient descriptive case study. |
| `JARDINE_2021` & `KING_2021` | `reference_only` (reconstructed) | `Jardine` fetal BM (`3,507` B-lineage, `pooled`, RNA + ADT) & `King` pediatric tonsil (`25,728` cells, `7` donors, `Total` vs `MBC_enriched`, RNA only). `Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, `Transitional B` unsampled. |
| `GTEX_V10`, `HPA_V26`, `ALPHAMISSENSE`, `ALPHAGENOME` | `reference_only` | Normal-tissue RNA/IHC (`HPA v26.0` active) and theoretical variant impact (`sdk==2.1.0`). |
| `GSE184031` (MCL TME scRNA-seq) | `excluded` (`tme_only_mode`) | `CD19`-depleted PBMCs (`5,849` cells); blocked from B-cell target quantification. |
| `CELLXGENE_BONEMARROWMAP` | `excluded` (removed) | Explicitly excluded from active manifests, code, and reports per owner decision. |

---

## 4. Final Test Count & Open Decisions for Stage 6

- **Offline `unittest` suite (`MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v`):** **`Ran 126 tests in 17.652s` — `OK`** (`0` failures, `0` errors, `0` skipped; re-verified after Stage 5 edits in `STAGE_5_REPOSITORY_CLEANUP_REPORT.md`).
- **Open Owner Decisions Before Stage 6 Commit/Release:**
  1. Confirm disposition of legacy local non-reconstructed `.h5ad` files (`12` files in `data/processed/`, already gitignored) and extra non-scope FASTAs (`data/raw/CD24_*`..`TNFRSF13C_*`, `all_*`), preserved intact during Stage 5.
  2. Decide whether any minor visual label polish items (`phase8_07` row spacing, `phase8_08` CI/FDR annotations, `phase8_09` spleen label width, `stage4_02` MCL panel annotation position) should be updated in Stage 6 before finalizing the scientific report and release PR.
