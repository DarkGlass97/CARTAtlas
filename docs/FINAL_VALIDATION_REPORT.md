# CARTAtlas Phase 8 Final Validation Report

**Execution Date:** 2026-12-08  
**Git Commit:** `ed37702ba37fc7f00904662152135a324680b0b7` (`main`)  
**Runtime:** Python `3.11.18` | Pinned scientific stack (`requirements.txt`) | `R/limma`: `not_installed_python_smyth_ebayes_used`

---

## 1. Automated Validation Summary

| Check Suite | Scope Verified | Result |
| :--- | :--- | :--- |
| **CSV Schema, Bounds, Missingness & Scope** (`src/validation.py`) | `22` active Phase 1–7 tables (`genoqc_sequence_metrics.csv`, `phase4_*.csv`, `phase5_*.csv`, `phase6_*.csv`, `phase7_*.csv`, and `phase7_alphamissense_total_audit.csv`) | **22 / 22 passed** (`0` out-of-range `%`, fractions, or p-values; `0` zero-imputed missing rows; `0` retired targets leaked) |
| **Portable Provenance Verification** (`src/validation.py`) | `phase4_statistics_provenance.json`, `phase5_rna_detection_coexpression_provenance.json`, `phase6_development_safety_provenance.json`, `phase7_antigen_escape_provenance.json`, and `cartatlas_three_target_scientific_report_provenance.json` | **5 / 5 passed** (`0` `/Users/` paths, SHA-256 present, `git_commit` + `software_versions` + `execution_date` verified) |
| **Regenerated 300 DPI Figures** (`src/visualize.py`) | `phase8_01_` through `phase8_09_` (8 multi-panel PNG files) | **8 / 8 passed** (valid PNG headers, separated platform scales, accurate units/legends/sample counts) |
| **Markdown Table Integrity & Text Audit** | `results/reports/cartatlas_three_target_scientific_report.md` + `docs/` Markdown tables | **All checked tables passed** (matching header/row column counts, `0` leaked retired gene symbols) |
| **Source File SHA-256 Verification** (`src/provenance.py`) | All `25` registered raw/reference files in `config/dataset_manifest.yaml` (locally present) + synthetic CI strict fixture | **25 / 25 locally verified**, `0` mismatches |
| **Complete Offline Unit & Integration Suite** | All deterministic tests across `tests/` (verified after final edits; runs cleanly in GitHub Actions `.github/workflows/ci.yml`) | **0 failures, 0 errors** (exact run count reported in final validation output) |

---

## 2. Final Acceptance Criteria Sign-Off (A–J)

| Criterion | Description | Status | Verification Evidence |
| :--- | :--- | :--- | :--- |
| **A** | Only `CD19`, `MS4A1` (`CD20`), and `CD22` appear as biological analysis targets | **PASS** | `src/panels.py` rejects 8 retired targets; `validate_csv_table` and report text scans confirm zero out-of-scope symbols. |
| **B** | MCL `log2`-ratio defect is corrected | **PASS** | `results/tables/phase4_mcl_microarray_ebayes.csv` computes true `mean(log2_MCL) - mean(log2_Control)` without zero-clipping using Smyth empirical Bayes moderation (`d0=2.45`) and separate LN (`n=7`) / Tonsil (`n=6`) controls. |
| **C** | Paired `R/R B-ALL` analysis uses actual paired patient information | **PASS** | `results/tables/phase4_rr_ball_paired_pseudobulk_stats.csv` verifies **`n=7` matched patients** (`ETV001–ETV005`, `PH001–PH002`) modeled via `PyDESeq2` `~ patient_id + timepoint`. |
| **D** | RNA detection is not interpreted as proven protein antigen positivity | **PASS** | `phase5_rna_detection_summary.csv`, `phase6_bcell_development_protein_summary.csv`, and report Sections 4–8 separate RNA detection from unavailable CITE-seq ADT protein (`0` ADT channels) and HPA v26.0 IHC. |
| **E** | Sorting bias is documented and propagated | **PASS** | `GSE182434` carries `selection_biased_cd19_cd20_enrichment`, `GSE130116` flags `1:5 CD19+ / CD19-CD45+` mixing, and `GSE184031` is blocked from malignant B-cell quantification. |
| **F** | Complete input-processing workflow is reproducible | **PASS** | Deterministic acquisition, preprocessing adapters (`src/preprocessing.py`), pinned `requirements.txt` / `environment.yml`, and `.github/workflows/ci.yml` verify end-to-end reproducibility. |
| **G** | All published figures and tables are generated from validated inputs | **PASS** | All 8 `results/figures/phase8_*.png` figures and the 12-section report consume exclusively validated Phase 1 & Phases 4–7 tables. |
| **H** | Provenance is portable and complete | **PASS** | All active Phase 4–8 provenance JSONs pass `validate_provenance_json` with relative paths, SHA-256 digests, `git_commit`, `software_versions`, and `execution_date`. |
| **I** | All offline tests pass | **PASS** | Complete `unittest discover -s tests -v` passes offline without API credentials or gitignored raw archive requirements in CI. |
| **J** | Integrated report makes no unsupported biological claims | **PASS** | `results/reports/cartatlas_three_target_scientific_report.md` explicitly scopes all inferential caveats, sorting biases, and *in silico* predictions (`predicted_structural_or_regulatory_impact`). |

---

## 3. Unresolved Issues & Open Scientific / Operational Limitations

1. **No Measured Surface Protein in Current scRNA Cohorts:** Neither the normal developmental `.h5ad` atlases (`Jardine_2021`, `King_2021`) nor malignant scRNA cohorts (`GSE182434`, `GSE130116`) contain CITE-seq ADT channels (`surface_protein_source = unavailable_in_dataset`). Target density inferences await multi-omic CITE-seq or flow cytometry datasets.
2. **Unsampled B-Cell Developmental Stages & Small Strata:** `Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, and `Transitional B` remain `not_sampled_in_dataset`; `Jardine_2021` (`pooled`), `King_2021` ages 5 & 9 (`n=1` each), and `GSE182434` GCB (`n=1`) & Tonsil T2 (`n=1`, `20` cells) are descriptive-only.
3. **Native `R` / Bioconductor `limma` Runtime Absence:** `Rscript` is not installed in this local environment; while Smyth (2004) empirical Bayes math is reproduced cleanly in pure Python (`src/statistics.py`), direct cross-runtime parity against Bioconductor `limma::eBayes` has not yet been executed in an R container.
4. **`GSE132509` Pending Acquisition:** Pediatric leukemia vs. healthy PBMMC reference dataset `GSE132509` remains `pending_download` and excluded from active developmental trajectories.
5. **Theoretical In Silico Variant Enumeration Only:** The `32,300` AlphaMissense substitutions (`AlphaMissense_v1_AFDB_v4`) and `9,000` AlphaGenome SNVs (`alphagenome==2.1.0`, promoter/ectodomain-junction windows) are saturation-scanned (`is_observed_human_or_tumor_variant = False`), not observed tumour somatic/relapse mutations.
6. **Repository Root `LICENSE` Pending Owner Decision:** Per third-party licensing review (`docs/LICENSING_AND_DATA_TERMS.md`), no root code `LICENSE` file has been written until repository ownership and intended open-source code license terms are confirmed.
