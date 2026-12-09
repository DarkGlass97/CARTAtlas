# Phase 9C-2 — Independent Post-Implementation Audit

**Repository:** `/Users/kayfur9705/bioinfo/projects/CARTAtlas`  
**Audited Branch:** `phase9-release-remediation`  
**Audited HEAD SHA:** `891d5e4bfd16f58201b33588d1a4626536b204d0` (`massive changes`)  
**Parent / `main` SHA:** `ed37702ba37fc7f00904662152135a324680b0b7`  
**Biological Target Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22`  
**Audit Mode:** Strictly Read-Only  
**Executive Verdict:** `APPROVED_WITH_CONDITIONS`

---

## Executive Summary & Findings Overview

Phase 9C-2 (`integrate_normal_bcell_atlas` in `src/development_atlas.py`) successfully integrates the reconstructed Jardine 2021 (`3,507` B-lineage cells) and King 2021 (`25,728` cells across 7 donors and 2 sorting fractions) H5ADs without matrix concatenation, batch correction, raw-file fallback, or target-scope expansion. Zero CRITICAL and zero HIGH findings were identified. Three MEDIUM and two LOW findings are documented below for targeted remediation.

| ID | Severity | Area | Summary | Location |
|---|---|---|---|---|
| F-01 | MEDIUM | Git / Legacy Path | Report cites parent SHA `ed37702` instead of `891d5e4`; legacy `generate_phase6_bcell_development_outputs` still reads raw H5ADs | `docs/audit/PHASE9C_NORMAL_BCELL_ATLAS_INTEGRATION.md`, `src/development_atlas.py` |
| F-02 | MEDIUM | King Paired Stats | `king_paired_fraction_comparison.csv` pools cells across all stages within `donor x sorting_fraction`, conflating stage composition with expression | `src/development_atlas.py` (`_build_king_sorting_and_paired_tables`) |
| F-03 | MEDIUM | Test Coverage | Phase 9C-2 unit tests omit negative/failure-path tests for `adt_contract`, unmapped stages, and invalid manifest scope | `tests/unit/test_phase9c_normal_bcell_atlas.py` |
| F-04 | LOW | Jardine Stats | `donor_iqr_detection_fraction` is `0.0` instead of `NaN` when `n_donors == 1` (`pooled`) | `src/development_atlas.py` (`_summarize_rna_donor_and_dataset`) |
| F-05 | LOW | Provenance | `results/phase9c_normal_bcell_atlas/` lacks a run-level provenance JSON with input H5AD SHA-256s and Git SHA | `src/development_atlas.py` (`integrate_normal_bcell_atlas`) |

---

## Audit 1 — Git and Repository State

- **Verified Facts:**
  - Local branch `phase9-release-remediation` is at `891d5e4bfd16f58201b33588d1a4626536b204d0` (`massive changes`), matching `origin/phase9-release-remediation`.
  - `main` and `origin/main` are at `ed37702ba37fc7f00904662152135a324680b0b7`.
  - `git status --porcelain=v1 -uall` is completely clean; all Phase 9C-2 files (`config/normal_bcell_atlas_manifest.yaml`, `src/development_atlas.py`, `tests/unit/test_phase9c_normal_bcell_atlas.py`, `results/phase9c_normal_bcell_atlas/*`, and `docs/audit/PHASE9C_NORMAL_BCELL_ATLAS_INTEGRATION.md`) are committed in `891d5e4`.
  - All `data/processed/*reconstructed.h5ad` files are properly gitignored (`!!`).
- **Finding (F-01, MEDIUM):** `docs/audit/PHASE9C_NORMAL_BCELL_ATLAS_INTEGRATION.md` states `**Commit:** ed37702ba37fc7f00904662152135a324680b0b7`, which was the pre-commit parent SHA rather than `891d5e4`.

---

## Audit 2 — Jardine Donor-Level Validity

- **Verified Facts:**
  - Inspected `data/raw/bcell_reference/jardine2021_fetal_bm_citeseq.h5ad` (`8,978` cells) and `data/processed/jardine2021_fetal_bm_blineage_reconstructed.h5ad` (`3,507` cells) in backed read-only mode.
  - In the raw CELLxGENE source, `obs['donor_id']` is `'pooled'` for all `8,978` cells, `obs['lanes']` is `'SIGAH2_SIGAH12'` for all `8,978` cells, and `obs['sex']` contains mixed `'male'` (`5,751`), `'female'` (`2,609`), and `'unknown'` (`618`) cells—confirming `donor_id='pooled'` is a faithful representation of unavailable per-donor metadata in the original source.
  - `results/phase9c_normal_bcell_atlas/donor_level_rna_summary.csv` contains `15` Jardine rows (`5` source stages x `3` target genes) flagged `is_pooled_donor=True`.
  - In `target_gene_rna_summary.csv`, Jardine rows report `n_donors=1`, `is_pooled_donor=True`, and `statistical_estimate_scope='single_donor_or_pooled_descriptive_only'`. No p-values or inferential tests are computed.
- **Finding (F-04, LOW):** `donor_iqr_detection_fraction` is computed as `0.0` for Jardine (`np.percentile([x], 75) - np.percentile([x], 25)`) rather than `NaN`, which should be `NaN` when `n_donors <= 1`.

---

## Audit 3 — King Donor-Level Statistical Validity

- **Verified Facts:**
  - `donor_level_rna_summary.csv` contains `402` King rows (`7` donors x `12` stages in `Total` x `3` genes = `252` rows, plus `6` donors across `9+7+9+9+8+8 = 50` stage strata in `MBC_enriched` x `3` genes = `150` rows; `252 + 150 = 402`).
  - `king_sorting_fraction_summary.csv` contains `13` rows (`7` `Total` + `6` `MBC_enriched`), retaining `BCP2` (`Total` only, `1,353` cells across `12` stages).
  - `king_paired_fraction_comparison.csv` contains `18` rows (`6` paired donors `BCP3`, `BCP4`, `BCP5`, `BCP6`, `BCP8`, `BCP9` x `3` genes) with `eligible_paired_donors=6`, `excluded_unpaired_donors='BCP2'`, and `biological_equivalence_assumed=False`.
  - No pooled-cell p-values are computed; `target_gene_rna_summary.csv` aggregates donor-level detection fractions via `np.median` and IQR across donors (`n_donors=7` for `Total`, `1..6` for `MBC_enriched`), avoiding cell-level pseudoreplication.
- **Finding (F-02, MEDIUM):** In `_build_king_sorting_and_paired_tables` (`src/development_atlas.py`), `total_detection_fraction` and `mbc_enriched_detection_fraction` sum `detected_cells` and `total_cells` across all stages within each `donor_id x sorting_fraction`. Because `MBC_enriched` and `Total` have different stage compositions, `delta_detection_fraction_mbc_minus_total` conflates sorting-fraction stage enrichment with within-stage expression differences.

---

## Audit 4 — Data Integrity and Modality Contracts

- **Verified Facts:**
  - `jardine2021_fetal_bm_blineage_reconstructed.h5ad`: shape `(3507, 35469)`; `layers['raw_counts']` dtype `int32`, min `1`, max `3118`, `all_int=True`; `X` dtype `float32` (`log1p_normalized`); `obsm['adt_raw_counts']` and `obsm['adt']` are `(3507, 3)` DataFrames with `index.equals(obs_names) == True` and columns `['CD19', 'CD20', 'CD22']`; `uns['adt_contract']['row_alignment'] == 'obs_names_1to1'`.
  - `king2021_tonsil_bcells_reconstructed.h5ad`: shape `(25728, 19517)`; `layers['raw_counts']` dtype `int32`, min `1`, max `4951`, `all_int=True`; `X` dtype `float32`; `obsm` is empty `[]`; `adt_available=False` and `adt_modality_status='not_measured_in_dataset'` (no zero imputation).
  - `validate_data_contract` (`src/qc/data_contract.py`) validates allowed `assay_type`, `value_scale`, `log_transform`, non-empty strings, and `raw_counts_available`/`raw_counts_layer` consistency.
  - `load_reconstructed_reference_anndata` fails fast with `FileNotFoundError` and never falls back to raw H5ADs.
- **Finding (F-01 part 2, MEDIUM):** Legacy `generate_phase6_bcell_development_outputs` (`src/development_atlas.py`) still references `data/raw/bcell_reference/jardine2021_fetal_bm_citeseq.h5ad` and `king2021_tonsil_bcells.h5ad` directly; while not called by `integrate_normal_bcell_atlas`, it remains an active legacy bypass in the same module.

---

## Audit 5 — Biological Interpretation and Target Scope

- **Verified Facts:**
  - `target_gene_rna_summary.csv` (81 rows), `donor_level_rna_summary.csv` (417 rows), and `king_paired_fraction_comparison.csv` (18 rows) contain strictly `['CD19', 'CD22', 'MS4A1']`.
  - `jardine_target_adt_summary.csv` (15 rows) contains strictly ADT channels `['CD19', 'CD20', 'CD22']`.
  - `results/phase9c_normal_bcell_atlas/normal_bcell_atlas_coverage_report.md` explicitly states: *"Neither RNA detection nor ADT signal proves clinical surface antigen positivity or CAR-accessible epitope density; RNA non-detection does not prove antigen loss."*
  - RNA detection (`layers['raw_counts'] > 0`) and normalized expression (`X`) are strictly separated, and no unsupported causal or antigen-escape claims appear.

---

## Audit 6 — Tests, Determinism, and Reproducibility

- **Verified Full Offline Test Suite:**
  - Command: `MPLCONFIGDIR=/tmp/mpl /opt/homebrew/Caskroom/miniforge/base/envs/bioinfo/bin/python -m unittest discover -s tests -v`
  - Result: Exit code `0`, **`Ran 118 tests in 14.533s — OK`** (`118 passed, 0 failed, 0 skipped`).
- **Findings:**
  - **F-03 (MEDIUM):** `tests/unit/test_phase9c_normal_bcell_atlas.py` verifies `FileNotFoundError` on missing reconstructed H5AD and happy-path determinism, but lacks negative tests for invalid `adt_contract`, unmapped source stage labels, and manifest scope violations.
  - **F-05 (LOW):** `results/phase9c_normal_bcell_atlas/` lacks a run-level provenance JSON recording input H5AD SHA-256 checksums, Git commit SHA, and package versions.

---

## Prioritized Remediation List

1. **[MEDIUM — F-02]** Either stratify `king_paired_fraction_comparison.csv` by `original_stage` (or `canonical_stage`) within `donor_id`, or add an explicit `stage_composition_unadjusted=True` caveat column documenting that pooled fraction comparisons reflect stage-enrichment differences.
2. **[MEDIUM — F-03]** Add negative unit tests in `tests/unit/test_phase9c_normal_bcell_atlas.py` for malformed `adt_contract`, unmapped stage categories, and manifest violations (`concatenate_matrices: true`, `batch_correction: true`, out-of-scope genes).
3. **[MEDIUM — F-01]** Update the commit SHA reference in `docs/audit/PHASE9C_NORMAL_BCELL_ATLAS_INTEGRATION.md` and either deprecate or route `generate_phase6_bcell_development_outputs` through reconstructed H5ADs.
4. **[LOW — F-04]** Set `donor_iqr_detection_fraction` to `NaN` when `n_donors <= 1` in `_summarize_rna_donor_and_dataset`.
5. **[LOW — F-05]** Emit a run-level `atlas_provenance.json` (via `record_analysis_provenance`) in `results/phase9c_normal_bcell_atlas/` recording input H5AD SHA-256s and Git revision.
