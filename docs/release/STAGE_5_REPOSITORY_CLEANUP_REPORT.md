# CARTAtlas — Stage 5 Repository Cleanup & Release Readiness Report

**Branch:** `release/r1` | **Base HEAD Commit:** `82570d74d690c8f9baf6c605184b6f29c0eaa3d7` | **Date:** `2026-12-10`  
**Stage 5 Verdict:** **`READY_FOR_STAGE_5_ACCEPTANCE`** (uncommitted on `release/r1`; awaiting owner review before Stage 6)

---

## 1. Initial Repository State

Prior to Stage 5 cleanup modifications on branch `release/r1` (`82570d7`):

- **Branch & Remote State:** Checked out on `release/r1` (branched from `phase9-release-remediation`), with Stage 4 output consolidation changes unstaged in the working tree (`M`, `D`, `??` entries). No commits, pushes, or branch operations were executed.
- **Directory Structure:** Top-level directories `.github/`, `.licenses/`, `audit/`, `config/`, `data/`, `docs/`, `results/`, `src/`, and `tests/`, plus root `LICENSE` (MIT, `2026 DarkGlass97`), `README.md`, `environment.yml`, `requirements.txt`, `.gitignore`, and `.env.example`.
- **Figures & PDFs at Stage 5 Start:** `10` PNG figures in `results/figures/` (`phase8_01`–`05`, `07`–`09`, `stage4_01`, `stage4_02`); `0` `.pdf` files anywhere in the working tree.
- **H5AD Files on Disk vs. Git:** `28` `.h5ad` files existed on disk (`14` reconstructed Stage 4 / Phase 9B H5ADs + `12` legacy non-reconstructed H5ADs under `data/processed/`, plus `2` raw reference H5ADs under `data/raw/bcell_reference/`); `0` `.h5ad` files tracked by Git.
- **Tracked Files `> 1 MB`:** Exactly `2` validated figures (`results/figures/phase8_04_bcell_development_atlas.png` at `1.90 MB` and `results/figures/phase8_07_target_coexpression_combinations.png` at `1.20 MB`).
- **System / Temp Clutter:** `7` untracked, gitignored `.DS_Store` files (`./`, `data/`, `data/raw/`, `docs/`, `results/`, `src/`, `tests/`).
- **Superseded Legacy Artifacts in Active Output Folders:** `25` pre-Phase-4 / multi-target outputs remained alongside active Phase 4–8 & Stage 4 deliverables, including `7` tracked legacy provenance JSONs containing local user home-directory prefixes.
- **Active Excluded-Dataset References:** `0` occurrences of `CELLXGENE_BONEMARROWMAP` across `config/`, `src/`, `tests/`, `README.md`, or Stage 3/4 outputs; only historical deletion-log mentions in `docs/release/STAGE_4_FINAL_ACCEPTANCE_REVIEW.md`.

---

## 2. Cleanup Actions Performed

1. **Archived `25` Legacy Pre-Phase-4 / Multi-Target Outputs to `archive/legacy_pre_phase4/`:**
   - Moved `7` legacy provenance JSONs (`genoqc_cart_research_report_provenance.json`, `antigen_escape_provenance.json`, `bcell_development_atlas_provenance.json`, `coexpression_provenance.json`, `disease_analysis_provenance.json`, `safety_immunology_provenance.json`, `target_discovery_provenance.json`) into `archive/legacy_pre_phase4/{reports,tables}/` and sanitized every local absolute path prefix (`original_sha256` and `post_archive_sha256` recorded in [`archive/archive_manifest.csv`](../../archive/archive_manifest.csv)).
   - Moved `2` superseded legacy Markdown reports (`results/reports/genoqc_cart_research_report.md`, `results/reports/qc_report.md`) that referenced already-deleted `01_`–`09_` PNGs into `archive/legacy_pre_phase4/reports/`.
   - Moved `16` superseded legacy multi-target CSV/JSON files (`antigen_escape_*`, `bcell_development_*`, `coexpression_*`, `disease_*`, `genoqc_all_surface_*`, `immunology_tme_cart_context.csv`, `safety_normal_tissue_profile.csv`, `target_discovery_evidence_matrix.{csv,json}`) into `archive/legacy_pre_phase4/{tables,processed}/`.
   - Retained `results/tables/genoqc_summary_statistics.csv` in `results/tables/` because it summarizes the `3` valid approved target MANE Select sequences.
   - Created [`archive/ARCHIVE_MANIFEST.md`](../../archive/ARCHIVE_MANIFEST.md) and [`archive/archive_manifest.csv`](../../archive/archive_manifest.csv).
2. **Removed Local OS Clutter:** Deleted all `7` untracked, gitignored `.DS_Store` files.
3. **Hardened `.gitignore`:** Appended defensive ignore rules for `*.tar`, `*.zip`, `*.h5`, `results/figures/*.pdf`, `*.log`, `*.tmp`, and `*.bak` while preserving all existing `.h5ad` and raw-data exclusions.
4. **Fixed Manifest Citation Discrepancies (`config/dataset_manifest.yaml`):**
   - Updated `GSE153697` against `GSE153697_series_matrix.txt.gz` (`!Series_pubmed_id "33558546"`, `DOI: 10.1038/s41467-021-21168-6`, *Nature Communications* 2021, `release_date: "2020-12-11"`, `version: "GEO_2021-02-16"`).
   - Updated `ROIDER_2020_HEIDATA` publication PMID to `32541878` while preserving the heiDATA repository DOI `10.11588/data/VRJUNV` and publication DOI `10.1038/s41556-020-0532-x`.

---

## 3. Files Retained, Archived, Deleted & Flagged for Owner Review

| Action / Status | Count | Scope & Dependency Assessment |
|---|---:|---|
| **Moved to `archive/legacy_pre_phase4/`** | `25` | Zero live-disk dependencies in `run_phase8_full_validation()`, active Phase 4–8/Stage 4 pipelines, or offline unit tests (tests using legacy filenames generate synthetic inputs in `TemporaryDirectory`). |
| **Deleted (`.DS_Store`)** | `7` | Untracked macOS Finder metadata files (`0` code/test/data impact). |
| **Retained Validated Primary & Stage 4 Outputs** | `60` | `10` PNGs (`results/figures/`), `21` Phase 4–7 CSVs (`results/tables/phase4_*`–`phase7_*`), `1` Phase 7 audit CSV, `7` Stage 4 CSVs, `9` Phase 9C normal atlas CSVs, `1` sequence QC CSV (`data/processed/genoqc_sequence_metrics.csv`), `1` primary sequence summary (`results/tables/genoqc_summary_statistics.csv`), `9` release/archive CSVs, and `1` three-target report (`results/reports/cartatlas_three_target_scientific_report.md`) tracked in [`docs/release/final_output_inventory.csv`](final_output_inventory.csv). |
| **Ambiguous Items Preserved (Flagged for Owner Decision)** | `3` groups | (1) `12` legacy non-reconstructed `.h5ad` files in `data/processed/` (already gitignored, zero active dependencies after Stage 4); (2) `20` legacy non-primary FASTAs in `data/raw/` (`CD24_*`–`TNFRSF13C_*`, `all_*`, tracked in baseline commit; some genes `TNFRSF13C`, `CD79B`, `ROR1`, `CD37` correspond to conditional secondary targets); (3) historical `audit/` & `docs/audit/` reports preserving read-only audit records and legacy path diagnostics. Zero destructive deletion performed without explicit approval. |

---

## 4. Remaining Figure Inventory & Scientific Justification

All `10` remaining PNG figures in `results/figures/` were visually inspected in full and cross-checked against their CSV tables and source functions in [`docs/release/final_retained_figures.csv`](final_retained_figures.csv) and [`docs/release/figure_inventory.csv`](figure_inventory.csv) (preserving audit records of the `12` removed PNGs):

| Figure File | Subject & Datasets | Target Scope | Generating Code & Underlying CSVs | Stage 5 Audit Verdict |
|---|---|---|---|---|
| `phase8_01_sequence_length_comparison.png` | MANE Select mRNA & CDS lengths (RefSeq) | `CD19`, `MS4A1`, `CD22` | `src/visualize.py::plot_length_comparison` -> `genoqc_sequence_metrics.csv` | **RETAINED_VERIFIED** |
| `phase8_02_gc_percentage_comparison.png` | MANE Select mRNA & CDS GC% (RefSeq) | `CD19`, `MS4A1`, `CD22` | `src/visualize.py::plot_gc_comparison` -> `genoqc_sequence_metrics.csv` | **RETAINED_VERIFIED** |
| `phase8_03_nucleotide_composition_qc.png` | MANE Select A/T/G/C base completeness | `CD19`, `MS4A1`, `CD22` | `src/visualize.py::plot_nucleotide_composition` -> `genoqc_sequence_metrics.csv` | **RETAINED_VERIFIED** |
| `phase8_04_bcell_development_atlas.png` | Stratified RNA dot plot + Jardine ADT heatmap (`Jardine 2021`, `King 2021`, `GSE182434 T2`) | `CD19`, `MS4A1`, `CD22` | `src/visualize.py::plot_bcell_development_atlas` -> `phase6_bcell_development_rna_summary.csv`, `protein_summary.csv` | **RETAINED_VERIFIED** |
| `phase8_05_disease_target_profiles.png` | Platform-separated LBCL (`GSE182434`), MCL (`GSE32018`), R/R B-ALL (`GSE130116`) | `CD19`, `MS4A1`, `CD22` | `src/visualize.py::plot_phase8_disease_profiles` -> `phase5_rna_detection_summary.csv`, `phase4_mcl_microarray_ebayes.csv`, `phase4_rr_ball_paired_pseudobulk_stats.csv` | **RETAINED_VERIFIED** |
| `phase8_07_target_coexpression_combinations.png` | Same-cell RNA co-detection (`GSE182434`, `GSE130116`) | `CD19`, `MS4A1`, `CD22` | `src/visualize.py::plot_target_coexpression` -> `phase5_coexpression_summary.csv` | **RETAINED_VERIFIED** *(minor Stage 6 row-spacing polish optional)* |
| `phase8_08_antigen_escape_analysis.png` | MANE Select ORF QC + R/R B-ALL treatment shifts (`GSE130116`) | `CD19`, `MS4A1`, `CD22` | `src/visualize.py::plot_antigen_escape_profiles` -> `phase7_transcript_integrity_qc.csv`, `phase4_antigen_escape_treatment_shifts.csv` | **RETAINED_VERIFIED** *(minor Stage 6 CI/FDR label polish optional)* |
| `phase8_09_normal_tissue_safety.png` | Separated GTEx v10 RNA TPM + HPA v26.0 IHC across 53 tissues | `CD19`, `MS4A1`, `CD22` | `src/visualize.py::plot_safety_and_tme_context` -> `phase6_safety_normal_tissue_profile.csv` | **RETAINED_VERIFIED** *(minor Stage 6 spleen TPM label width polish optional)* |
| `stage4_01_complementary_primary_cohorts.png` | Complementary RNA/ADT (`GSE153358`), whole-sample MCL (`GSE303064`), unsorted DLBCL/rLN (`ROIDER_2020`) | `CD19`, `MS4A1`, `CD22` | `src/visualize.py::generate_stage4_complementary_figures` -> `stage4_gse153358_*`, `stage4_gse303064_*`, `stage4_roider2020_*`, `stage4_gse153697_*` | **RETAINED_VERIFIED** |
| `stage4_02_secondary_targets_eligible_layer.png` | Gated conditional secondary targets in LBCL, MCL, and B-ALL | `TNFRSF13C`, `CD79B`, `ROR1`, `CD37` (isolated) | `src/visualize.py::generate_stage4_complementary_figures` -> `stage4_secondary_targets_eligible_summary.csv` | **RETAINED_VERIFIED** *(minor Stage 6 MCL bar-annotation offset polish optional)* |

Zero figures contain obsolete 11-target panels, mixed-scale colorbars, or duplicates; none required regeneration in Stage 5.

---

## 5. PDF & H5AD Status

- **PDF Files:** `0` `.pdf` files exist anywhere in the repository (`find . -path ./.git -prune -o -name '*.pdf' -print` returned empty). Automatic `.pdf` figure exports remain disabled in `src/visualize.py` (`assertNotIn(".pdf", src_viz)` verified by unit test).
- **H5AD Files:** `28` `.h5ad` files remain locally under `data/raw/bcell_reference/` (`2`) and `data/processed/` (`14` reconstructed + `12` legacy). `git ls-files '*.h5ad'` confirmed **`0` H5AD files tracked by Git**. None were modified during Stage 5.

---

## 6. `CELLXGENE_BONEMARROWMAP` Exclusion Verification

- `grep -rn -i bonemarrowmap` across `config/`, `src/`, `tests/`, `README.md`, `docs/data/`, `docs/LICENSING_AND_DATA_TERMS.md`, `docs/release/PROJECT_SUMMARY.md`, `docs/release/stage3_*`, `docs/release/STAGE_3_*`, `docs/release/stage4_*`, and `docs/release/STAGE_4_DATA_ANALYSIS_REPORT.md` returned **`0` active matches**.
- `CELLXGENE_BONEMARROWMAP` does not appear in `config/dataset_manifest.yaml`, analysis code, active data inventories, or output figures/tables; normal B-cell development remains scoped strictly to `Jardine 2021`, `King 2021`, and `GSE182434` tonsil `T2` with `Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, and `Transitional B` explicitly `not_sampled_in_dataset`.

---

## 7. Git & Large-File Policy Verification

- **Git Tracking Hygiene:** No `.h5ad`, `.tar`, `.zip`, `.h5`, `.gz`, `.pdf`, or `.DS_Store` files are tracked by Git. Only `2` tracked files exceed `1 MB` (`phase8_04_bcell_development_atlas.png` `1.90 MB`, `phase8_07_target_coexpression_combinations.png` `1.20 MB`), both approved final figures.
- **Raw Data Integrity:** `src.provenance.verify_source_file_checksums(strict=True)` verified **`48/48`** registered raw source files with `0` mismatches and `0` missing files.
- **Git History Safety:** Zero commits, pushes, resets, rebases, or branch deletions performed; branch `release/r1` remains intact on base commit `82570d74d690c8f9baf6c605184b6f29c0eaa3d7`.

---

## 8. Documentation Consistency Review

Updated and aligned all stale repository documentation without altering `results/reports/cartatlas_three_target_scientific_report.md` (reserved for Stage 6):

1. [`README.md`](../../README.md) — Updated project scope (isolated conditional secondary layer), corrected `"0 CITE-seq ADT"` claim, recorded `python_smyth2004_ebayes_unbenchmarked_against_r_limma` & median probe collapse, expanded provenance table to Stage 4 cohorts, updated CLI commands, removed deleted `04_`–`09_` PNG references, and documented all `10` final PNGs and `archive/legacy_pre_phase4/`.
2. [`docs/release/PROJECT_SUMMARY.md`](PROJECT_SUMMARY.md) — Updated from Stage 2 snapshot to current Stage 5 state (`FIXED` audit statuses for `CRIT-01`–`CRIT-04`, `HIGH-01`–`HIGH-05`, `F-02`, `F-04`; complete dataset table without `BoneMarrowMap`; `126` offline tests).
3. [`docs/data/DATA_PROVENANCE.md`](../data/DATA_PROVENANCE.md) — Synced all Cohort/Reference rows (`GSE153358`, `GSE303064`, `GSE153697` `PMID: 33558546`, `GSE132509` `PMID: 32415257`, `ROIDER_2020_HEIDATA` `PMID: 32541878`, `HPA v26.0`, `*_reconstructed.h5ad` filenames).
4. [`docs/data/PROCESSING_WORKFLOW.md`](../data/PROCESSING_WORKFLOW.md) & [`docs/data/QC_REPORTING.md`](../data/QC_REPORTING.md) — Corrected `GSE32018` duplicate probe aggregation from `mean` to `median`, added target probe IDs, and documented Jardine ADT / King sorting-fraction handling and Stage 4 complementary adapters.
5. [`docs/LICENSING_AND_DATA_TERMS.md`](../LICENSING_AND_DATA_TERMS.md) — Updated Section 1 from `"Pending Owner Confirmation"` to committed root MIT `LICENSE` (`2026 DarkGlass97`, code/config/docs only) and added `GSE153358`, `GSE303064` (SND controlled FASTQs), `GSE153697`, `GSE132509`, and `ROIDER_2020_HEIDATA` (`CC BY 4.0`).
6. [`docs/release/STAGE_4_DATA_ANALYSIS_REPORT.md`](STAGE_4_DATA_ANALYSIS_REPORT.md) — Removed stale PDF mention in `HIGH-05` row (`line 21`).

---

## 9. Offline Tests & Deterministic Validation Results

- **Offline Unit Test Suite:**
  - Command: `MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v`
  - Result: **`Ran 126 tests in 17.652s` — `OK`** (`0` failures, `0` errors, `0` skipped).
  - Warnings: `1` non-fatal library warning inside `test_matched_patients_prevent_silent_unpaired_welch_and_run_pydeseq2_pseudobulk` (`pydeseq2/dds.py:822: UserWarning: The dispersion trend curve fitting did not converge. Switching to a mean-based dispersion trend.`).
  - Scope Note: Offline unit tests validate schemas, contracts, adapters, statistics, visualization, and reporting logic on deterministic fixtures; they do **not** claim to rerun real-data biological pipelines (real-data outputs from Stage 4 remain intact on disk).
- **Phase 8 Full Validation (`src.validation.run_phase8_full_validation()`):** `status: passed` (`csv_validated: 22`, `provenance_validated: 5`, `figures_validated: 8`, `markdown_tables_validated: 14`, `retired_targets_leaked: []`).
- **Stage 4 Complementary Provenance (`validate_provenance_json`):** `results/tables/stage4_complementary_provenance.json` -> `passed`.
- **Source SHA-256 Integrity (`verify_source_file_checksums(strict=True)`):** `48` verified, `0` mismatches, `0` missing files.

---

## 10. Remaining Blockers & Open Decisions Before Stage 6

- **Zero technical blockers** prevent proceeding to Stage 6 after user review.
- **Pending Stage 6 Scope & Owner Decisions:**
  1. **Final Integrated Scientific Report & Stage 4 Summary Sync:** Review/update `results/reports/cartatlas_three_target_scientific_report.md` in Stage 6 so complementary Stage 4 cohort summaries (`stage4_*`, `GSE153358`, `GSE303064`, `GSE153697`, `GSE132509`, `ROIDER_2020`, conditional secondary layer) are integrated alongside Sections 1–12.
  2. **Optional Minor Figure Polish:** Confirm whether optional label-layout improvements (`phase8_07`, `phase8_08`, `phase8_09`, `stage4_02`) should be rendered in Stage 6.
  3. **Optional Deletion of Ambiguous Local Legacy Data:** Decide whether the `12` legacy non-reconstructed `.h5ad` files in `data/processed/` and `20` legacy non-scope FASTAs in `data/raw/` should remain or be pruned/archived.
  4. **Git Commit, Push & Remote CI:** Stage, commit, push `release/r1` to `origin`, and verify GitHub Actions CI (`ci.yml`) runs cleanly once Stage 6 finalizes.
