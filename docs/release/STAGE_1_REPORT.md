# Release Stage 1 Report — Verify and Fix Open Findings

**Branch:** `release/r1` (branched from `phase9-release-remediation`)  
**Biological Scope:** Primary targets `CD19`, `MS4A1` (`CD20`), `CD22`  
**Test Suite (`python -m unittest discover -s tests`):** `Ran 118 tests in 14.518s` (`OK`)

---

## 1. Branch & License Status

- Created branch `release/r1` from `phase9-release-remediation`.
- **Root `LICENSE` (MIT):** Pending user confirmation of the **copyright holder name** before writing `LICENSE` and referencing it in `README.md`.

---

## 2. Re-Check of Phase 9 Audit Findings (`docs/audit/PHASE9_RELEASE_READINESS_AUDIT.md`)

| Finding | Severity | Current Status | File & Line Evidence |
|---|---|---|---|
| `CRIT-01` | CRITICAL | `STILL_OPEN` (partial) | Reconstructed H5ADs exist and Phase 9C-2 (`src/development_atlas.py`) uses them, but Phases 4 (`src/statistics.py:1230-1247`) and 5 (`src/coexpression.py:1464-1467`) still read legacy `.h5ad` files. |
| `CRIT-02` | CRITICAL | `FIXED` (Phase 9C-2) / `STILL_OPEN` (legacy Phase 6) | `src/development_atlas.py::extract_jardine_target_adt` extracts `CD19`, `CD20`, `CD22` ADT; legacy `generate_phase6_bcell_development_outputs` (`src/development_atlas.py:817-853`) and `src/visualize.py` / `src/generate_report.py` await Stage 4/6 regeneration. |
| `CRIT-03` | CRITICAL | `STILL_OPEN` | `src/generate_report.py:1414` still contains hardcoded MCL `log2FC = -1.07` / `FDR = 0.044` prose contradicting `phase4_mcl_microarray_ebayes.csv`. |
| `CRIT-04` | CRITICAL | `STILL_OPEN` (partial) | Working tree is clean on `release/r1`, but 7 tracked legacy pre-revision provenance JSONs (`results/reports/genoqc_cart_research_report_provenance.json`, `results/tables/{antigen_escape,bcell_development_atlas,coexpression,disease_analysis,safety_immunology,target_discovery}_provenance.json`) still contain local absolute paths (slated for `archive/` in Stage 5). |
| `HIGH-01` | HIGH | `STILL_OPEN` | `src/statistics.py:496, 1288` still emit `limma_equivalent_smyth_ebayes_python` without an R `limma::eBayes` parity benchmark. |
| `HIGH-02` | HIGH | `STILL_OPEN` | `src/coexpression.py:933` (`analyze_sequencing_depth_sensitivity`) still runs `stats.spearmanr(depths, all_det)` on pooled cells across donors. |
| `HIGH-03` | HIGH | `STILL_OPEN` | `src/generate_report.py:1180-1194, 1229-1242` omit `detection_basis == "raw_counts"` filter, duplicating rows in Sections 5 & 7. |
| `HIGH-04` | HIGH | `STILL_OPEN` | `src/visualize.py:1793` queries `mcl_vs_lymph_node_controls` instead of `mcl_vs_normal_lymph_node`, omitting MCL sensitivity points. |
| `HIGH-05` | HIGH | `STILL_OPEN` | `src/visualize.py:1900` retains `"Phase 8: ..."` title, non-biological `stage_order` sorting, and false `No ADT` panel. |
| `HIGH-06` | HIGH | `STILL_OPEN` | Root `LICENSE` awaits copyright holder name; remote CI on `release/r1` not yet observed. |
| `MOD-01` | MODERATE | `FIXED` | Replaced non-existent `src/preprocessing.py` references in `README.md:46`, `src/generate_report.py:1384`, `docs/FINAL_VALIDATION_REPORT.md`, and `docs/REVISION_SUMMARY.md`. |
| `MOD-02` | MODERATE | `STILL_OPEN` | Exact AlphaGenome 500 bp window bounds and locus coverage % not yet added to `README.md` and `src/generate_report.py`. |
| `MOD-03` | MODERATE | `STILL_OPEN` | `data/raw/reference/gtex_normal_tissue_tpm.csv` covers 9 tissues; `src/safety_immunology.py:111-123` and Section 10 prose omit `skin_1`/`rectum` HPA v26 findings. |
| `MOD-04` | MODERATE | `STILL_OPEN` | `src/safety_immunology.py:54-87, 1061` retains 24-gene `TME_SIGNATURE_GENES` and legacy 11-target artifacts remain tracked (Stage 5 cleanup). |
| `MOD-05` | MODERATE | `FIXED` (Phase 9C-2) / `STILL_OPEN` (legacy Phase 6) | Phase 9C-2 (`src/development_atlas.py::integrate_normal_bcell_atlas`) retains all 5 Jardine stages (`pre B progenitor` `n=2,241`) and stratifies King `Total` vs `MBC_enriched`. |
| `MOD-06` | MODERATE | `STILL_OPEN` | `phase8_08` / `phase8_09` visual annotation gaps in `src/visualize.py`. |
| `MOD-07` | MODERATE | `STILL_OPEN` | `README.md:60, 79` CLI (`--run-phase5-validation`) and threshold (`0, 1, 4`) docs need update. |

---

## 3. Small Open Fixes Applied in Stage 1

1. **`README.md:46`:** Replaced non-existent `src/preprocessing.py` with `src/preprocessing/` (`scrna_adapters.py`, `microarray_adapter.py`).
2. **`src/generate_report.py:1384`:** Replaced `src/preprocessing.py` with `src/preprocessing/scrna_adapters.py, src/preprocessing/microarray_adapter.py`.
3. **`docs/FINAL_VALIDATION_REPORT.md` & `docs/REVISION_SUMMARY.md`:** Replaced contradicted Phase 8 pass claims (and removed `src/preprocessing.py` and local path strings) with superseding notices linking to `docs/audit/PHASE9_RELEASE_READINESS_AUDIT.md`, `docs/audit/PHASE9C2_INDEPENDENT_AUDIT.md`, `audit/PHASE0_REPORT.md`, and `docs/release/STAGE_1_REPORT.md`.

### Tracked Files Containing Absolute Paths or Personal Username

- **7 Legacy Pre-Revision Provenance JSONs** (generated pre-Phase 1, including retired 11-target outputs; slated for `archive/` in Stage 5 rather than re-running retired 11-target code):
  - `results/reports/genoqc_cart_research_report_provenance.json`
  - `results/tables/antigen_escape_provenance.json`
  - `results/tables/bcell_development_atlas_provenance.json`
  - `results/tables/coexpression_provenance.json`
  - `results/tables/disease_analysis_provenance.json`
  - `results/tables/safety_immunology_provenance.json`
  - `results/tables/target_discovery_provenance.json`
- **Historical Audit Documents** (`audit/PHASE0_REPORT.md`, `audit/data_inventory.csv`, `audit/e8_leftover_paths.txt`, `docs/audit/*.md`): Document the local workspace path and `CRIT-04`/`E8` findings.
- **Intentional Guardrail Regex & Unit Test Fixtures** (`src/validation.py:21`, `tests/unit/test_provenance.py:175`, `tests/unit/test_phase8_integration_validation.py:124`): Synthetic `"/Users/someone/..."` strings used to test rejection of absolute paths.

---

## 4. Phases 4 and 5 H5AD Input Evidence (No Statistics Modified)

**Decision:** Both **Phase 4 (`src/statistics.py`)** and **Phase 5 (`src/coexpression.py`)** currently read the **legacy `.h5ad` files**, NOT the Phase 9B reconstructed `.h5ad` files:

- **Phase 4 (`src/statistics.py`):**
  - `generate_phase4_statistical_outputs` (`src/statistics.py:1230, 1236, 1247, 1282-1284`): Reads `gse32018_mcl_bulk.h5ad`, `gse130116_rr_ball_bcells.h5ad`, and `gse182434_lbcl_malignant_bcells.h5ad`.
  - `aggregate_pseudobulk_raw_counts` (`src/statistics.py:563`) & `run_paired_pseudobulk_deseq2`: Default `layer="counts"` (legacy) instead of `"raw_counts"`.
- **Phase 5 (`src/coexpression.py`):**
  - `generate_phase5_coexpression_outputs` (`src/coexpression.py:1464-1467`): Reads `gse182434_lbcl_malignant_bcells.h5ad` and `gse130116_rr_ball_bcells.h5ad`.
  - `src/coexpression.py:381`: Falls back to `("raw_counts", "counts")` without calling `validate_data_contract()`.
- **Proposed Change (for Stage 4):** Update `generate_phase4_statistical_outputs` and `generate_phase5_coexpression_outputs` to load `gse32018_mcl_bulk_reconstructed.h5ad`, `gse182434_lbcl_malignant_bcells_reconstructed.h5ad`, and `gse130116_rr_ball_reconstructed.h5ad` (filtered to B-ALL cells with `sorting_fraction`), enforce `validate_data_contract()`, and require `layers["raw_counts"]`.

---

## 5. Approved Stage 1 Decisions & Stage 4 Scope

1. **MIT `LICENSE`:** Added root `LICENSE` (`Copyright (c) 2026 DarkGlass97`) and referenced it in `README.md:132`.
2. **Legacy Provenance JSONs (`7` files):** Approved for `archive/` in Stage 5; when moving them, replace absolute paths and personal user names with relative paths and record the change in the archive manifest.
3. **`HIGH-01` (`limma` label):** Approved renaming to `python_smyth2004_ebayes_unbenchmarked_against_r_limma`; benchmark parity against R `limma` in Stage 4 if R and `limma` can be installed via conda.
4. **Stage 4 Scope Additions:** `CRIT-01` (switch Phases 4 and 5 to reconstructed inputs and call `validate_data_contract()`), `CRIT-02` (legacy Phase 6 path, `src/visualize.py`, and `src/generate_report.py`), `CRIT-03`, `HIGH-02` (donor-level statistics only), and `HIGH-03` through `HIGH-05`. No release claim until each is verified.
