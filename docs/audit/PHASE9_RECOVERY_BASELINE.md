# CARTAtlas — Phase 9A Repository Recovery and Baseline Freeze

**Baseline Freeze Date:** 2026-12-09  
**Repository Path:** `/Users/kayfur9705/bioinfo/projects/CARTAtlas`  
**Strict Biological Scope:** `CD19`, `MS4A1` (`CD20`), and `CD22` **ONLY**  
**Baseline Verdict From Phase 9 Audit:** `NOT_READY_FOR_RELEASE` (`docs/audit/PHASE9_RELEASE_READINESS_AUDIT.md`)

---

## 1. Current Git Revision, Branch, Remotes & Dirty State

- **HEAD Commit:** `ed37702ba37fc7f00904662152135a324680b0b7` (`chore(rebrand): rename project references and Git remote from GenoQC to CARTAtlas`)
- **Active Branch:** `phase9-release-remediation` (created cleanly in Phase 9A from `main` at `ed37702ba37fc7f00904662152135a324680b0b7` via `git checkout -b phase9-release-remediation`, preserving the entire working tree without modifying, staging, stashing, resetting, or deleting any file)
- **Previous Branch State:** `main` -> `ed37702` (`[origin/main]`)
- **Remotes (`git remote -v`):**
  - `origin`: `https://github.com/DarkGlass97/CARTAtlas.git` (`fetch` and `push`)
- **Git Working Tree Dirty State (`git status --porcelain=v1 -uall` prior to writing this baseline file):**
  - **Dirty:** `True` (`HEAD` reflects pre-Phase-1 commit `ed37702`; all Phases 1–8 work exists in the local working tree)
  - **Staged changes:** `0`
  - **Modified tracked files (` M`):** `27`
  - **Untracked files (`??`, `-uall`):** `65` (spanning `52` directory-collapsed entries in default `git status --short`; `66` once `docs/audit/PHASE9_RECOVERY_BASELINE.md` is added)
  - **Stashes (`git stash list`):** `0`
  - **Git-ignored entries (`git status --ignored --short -uall`):** `84` (`.DS_Store`, `.env`, `.vscode/settings.json`, `.h5ad` files, raw GEO archives, `.csv.gz` variant files, Python `__pycache__/*.pyc`)

---

## 2. Modified Tracked Files (27 Total)

All `27` modified tracked files were preserved intact on branch `phase9-release-remediation`:

1. `README.md`
2. `config/dataset_manifest.yaml`
3. `config/disease_panels.yaml`
4. `config/target_panels.yaml`
5. `environment.yml`
6. `requirements.txt`
7. `src/antigen_escape.py`
8. `src/coexpression.py`
9. `src/development_atlas.py`
10. `src/disease_analysis.py`
11. `src/fetch_ncbi_data.py`
12. `src/generate_report.py`
13. `src/genoqc.py`
14. `src/panels.py`
15. `src/provenance.py`
16. `src/safety_immunology.py`
17. `src/target_discovery.py`
18. `src/visualize.py`
19. `tests/unit/test_antigen_escape.py`
20. `tests/unit/test_coexpression.py`
21. `tests/unit/test_development_atlas.py`
22. `tests/unit/test_disease_analysis.py`
23. `tests/unit/test_integrated_report.py`
24. `tests/unit/test_panels.py`
25. `tests/unit/test_provenance.py`
26. `tests/unit/test_safety_immunology.py`
27. `tests/unit/test_target_discovery.py`

---

## 3. Untracked Files and Directories (65 Pre-Phase-9A Files; 52 Collapsed Entries)

### 3.1 Untracked Top-Level & Subdirectory Roots

- `.github/` (`workflows/ci.yml`)
- `docs/` (`FINAL_VALIDATION_REPORT.md`, `LICENSING_AND_DATA_TERMS.md`, `REVISION_SUMMARY.md`, `audit/PHASE9_RELEASE_READINESS_AUDIT.md`, `audit/PHASE9_RECOVERY_BASELINE.md` [added in Phase 9A], `data/DATA_PROVENANCE.md`, `data/PROCESSING_WORKFLOW.md`, `data/QC_REPORTING.md`)
- `src/data_acquisition/` (`__init__.py`, `geo_downloader.py`, `hpa_fetcher.py`, `variant_fetcher.py`)
- `src/preprocessing/` (`__init__.py`, `microarray_adapter.py`, `scrna_adapters.py`)
- `src/qc/` (`__init__.py`, `data_contract.py`, `scrna_qc.py`)

### 3.2 Complete Inventory of Pre-Phase-9A Untracked Files (65)

| Category | Count | Exact Untracked File Paths |
| :--- | :---: | :--- |
| **CI & Docs** | 8 | `.github/workflows/ci.yml`, `docs/FINAL_VALIDATION_REPORT.md`, `docs/LICENSING_AND_DATA_TERMS.md`, `docs/REVISION_SUMMARY.md`, `docs/audit/PHASE9_RELEASE_READINESS_AUDIT.md`, `docs/data/DATA_PROVENANCE.md`, `docs/data/PROCESSING_WORKFLOW.md`, `docs/data/QC_REPORTING.md` |
| **Reference Data** | 1 | `data/raw/reference/hpa_v26_three_targets_protein.csv` |
| **Source Modules** | 12 | `src/data_acquisition/__init__.py`, `src/data_acquisition/geo_downloader.py`, `src/data_acquisition/hpa_fetcher.py`, `src/data_acquisition/variant_fetcher.py`, `src/preprocessing/__init__.py`, `src/preprocessing/microarray_adapter.py`, `src/preprocessing/scrna_adapters.py`, `src/qc/__init__.py`, `src/qc/data_contract.py`, `src/qc/scrna_qc.py`, `src/statistics.py`, `src/validation.py` |
| **Unit Tests** | 6 | `tests/unit/test_phase3_preprocessing.py`, `tests/unit/test_phase4_statistics.py`, `tests/unit/test_phase5_rna_detection.py`, `tests/unit/test_phase6_development_safety.py`, `tests/unit/test_phase7_transcript_variants.py`, `tests/unit/test_phase8_integration_validation.py` |
| **Phase 4–7 Tables & Provenance** | 25 | `results/tables/phase4_antigen_escape_treatment_shifts.csv`, `phase4_disease_differential_stats.csv`, `phase4_lbcl_descriptive_summary.csv`, `phase4_mcl_microarray_ebayes.csv`, `phase4_rr_ball_paired_pseudobulk_stats.csv`, `phase4_rr_ball_pseudobulk_counts.csv`, `phase4_statistics_provenance.json`, `phase5_coexpression_donor_metrics.csv`, `phase5_coexpression_summary.csv`, `phase5_depth_and_threshold_sensitivity.csv`, `phase5_rna_detection_coexpression_provenance.json`, `phase5_rna_detection_donor_metrics.csv`, `phase5_rna_detection_summary.csv`, `phase6_bcell_development_protein_summary.csv`, `phase6_bcell_development_rna_donor_metrics.csv`, `phase6_bcell_development_rna_summary.csv`, `phase6_development_safety_provenance.json`, `phase6_gse132509_pediatric_evaluation.csv`, `phase6_safety_normal_tissue_profile.csv`, `phase6_safety_normal_tissue_protein_hpa_v26.csv`, `phase6_safety_normal_tissue_rna.csv`, `phase7_alphamissense_total_audit.csv`, `phase7_antigen_escape_provenance.json`, `phase7_transcript_integrity_qc.csv`, `phase7_variant_impact_summary.csv` |
| **Reports & Figures** | 13 | `results/reports/cartatlas_three_target_scientific_report.md`, `results/reports/cartatlas_three_target_scientific_report_provenance.json`, `results/figures/phase6_04_bcell_development_atlas.png`, `phase6_09_normal_tissue_safety.png`, `phase7_08_antigen_escape_analysis.png`, `phase8_01_sequence_length_comparison.png`, `phase8_02_gc_percentage_comparison.png`, `phase8_03_nucleotide_composition_qc.png`, `phase8_04_bcell_development_atlas.png`, `phase8_05_disease_target_profiles.png`, `phase8_07_target_coexpression_combinations.png`, `phase8_08_antigen_escape_analysis.png`, `phase8_09_normal_tissue_safety.png` |

---

## 4. Tracked Local Absolute Paths (`git grep -n "/Users/"`)

Scan of Git-tracked files identified **50 real workstation path occurrences** (`/Users/kayfur9705/bioinfo/projects/GenoQC/...`) across **7 Git-tracked legacy provenance JSON files**, plus 1 intentional negative-test fixture string:

| File (Git-Tracked) | Match Count | Path Pattern Observed | Remediation Context |
| :--- | :---: | :--- | :--- |
| `results/reports/genoqc_cart_research_report_provenance.json` | 4 | `/Users/kayfur9705/bioinfo/projects/GenoQC/config/*.yaml` | Legacy pre-rebrand provenance (`CRIT-04`) |
| `results/tables/antigen_escape_provenance.json` | 5 | `/Users/kayfur9705/bioinfo/projects/GenoQC/...` | Legacy provenance (`CRIT-04`) |
| `results/tables/bcell_development_atlas_provenance.json` | 5 | `/Users/kayfur9705/bioinfo/projects/GenoQC/...` | Legacy provenance (`CRIT-04`) |
| `results/tables/coexpression_provenance.json` | 7 | `/Users/kayfur9705/bioinfo/projects/GenoQC/...` | Legacy provenance (`CRIT-04`) |
| `results/tables/disease_analysis_provenance.json` | 9 | `/Users/kayfur9705/bioinfo/projects/GenoQC/...` | Legacy provenance (`CRIT-04`) |
| `results/tables/safety_immunology_provenance.json` | 10 | `/Users/kayfur9705/bioinfo/projects/GenoQC/...` | Legacy provenance (`CRIT-04`) |
| `results/tables/target_discovery_provenance.json` | 10 | `/Users/kayfur9705/bioinfo/projects/GenoQC/...` | Legacy 11-target provenance (`CRIT-04`) |
| `tests/unit/test_provenance.py` (`line 175`) | 1 | `"/Users/someone/data/file.gz"` | Intentional negative test fixture (keep) |

*(Note: Untracked files also contain two intentional portable-path guard/test regex literals at `src/validation.py:21` and `tests/unit/test_phase8_integration_validation.py:124`. Active Phase 4–8 provenance JSONs have 0 local `/Users/` paths.)*

---

## 5. Summary of Phase 9 Audit Findings (`docs/audit/PHASE9_RELEASE_READINESS_AUDIT.md`)

`docs/audit/PHASE9_RELEASE_READINESS_AUDIT.md` (`238` lines, complete with all 9 sections and final Section 9 verdict) was verified intact. Its release verdict is **`NOT_READY_FOR_RELEASE`** based on:

- **CRITICAL (4 — Release-Blocking):**
  - `CRIT-01`: Active `data/processed/*.h5ad` objects were produced by legacy pre-Phase-3 scripts (`layers["counts"]`, no `layers["raw_counts"]`, no `uns["data_contract"]`, no `uns["probe_mapping_audit"]`, no `obs["sorting_fraction"]`); Phase 3 adapters (`src/preprocessing/`) were tested only on synthetic fixtures and never executed on real data.
  - `CRIT-02`: `src/development_atlas.py::_extract_embedded_adt()` missed 198 measured CITE-seq ADT protein channels inside `jardine2021_fetal_bm_citeseq.h5ad` (`uns["antibody.X"]`, `uns["antibody_raw.X"]`, `uns["antibody_features"]`), including `CD19`, `CD20`, and `CD22`, leading to false `"0 CITE-seq ADT protein channels"` claims.
  - `CRIT-03`: Direct numerical contradiction in Report Section 6 (`src/generate_report.py:1414`) between prose (`CD19` vs tonsil `-1.07, FDR=0.044`, `MS4A1`/`CD22` `FDR=0.258`) and its embedded `phase4_mcl_microarray_ebayes.csv` table (`-1.463, FDR=0.01076`, `CD22` vs LN `FDR=0.02146`, etc.).
  - `CRIT-04`: Unclean Git working tree (`dirty=True` in active provenance JSONs) plus `7` Git-tracked legacy provenance JSONs containing hardcoded `/Users/kayfur9705/bioinfo/projects/GenoQC/...` paths.
- **HIGH (6 — Release-Blocking):**
  - `HIGH-01`: Unbenchmarked `limma` equivalence claim (`src/statistics.py:496`, `README.md:35`) with `Rscript` absent and zero parity tests against Bioconductor `limma::eBayes`.
  - `HIGH-02`: Cell-level pseudoreplication in `src/coexpression.py:928-935` (`analyze_sequencing_depth_sensitivity`), reporting pooled-cell Spearman p-values across `1–5` donors (`p = 1.28e-51`, `2.06e-25`).
  - `HIGH-03`: Duplicated rows in Report Sections 5 (`12` rows duplicated) and 7 (`21` rows duplicated) due to omitting `detection_basis == "raw_counts"` filter in `src/generate_report.py:1180-1242`.
  - `HIGH-04`: `phase8_05_disease_target_profiles.png` Panel B queries non-existent `testing_family` names (`mcl_vs_lymph_node_controls` / `mcl_vs_tonsil_controls` vs `mcl_vs_normal_lymph_node` / `mcl_vs_reactive_tonsil`), dropping both sensitivity series; Panel A legend overlaps bars.
  - `HIGH-05`: `phase8_04_bcell_development_atlas.png` has caption/x-tick collision, `GSE182434_Tonsil_T2` `Plasma Cell` sorted left of `Pro-B`, false `No ADT` for Jardine, and `"Phase 8:"` title prefix.
  - `HIGH-06`: Missing root `LICENSE` file (`docs/LICENSING_AND_DATA_TERMS.md:9`) and unobserved remote GitHub Actions CI run (`.github/workflows/ci.yml` untracked; `origin/main` is at `ed37702`).
- **MODERATE (7 — Strongly Recommended Before Release):**
  - `MOD-01` (non-existent `src/preprocessing.py` cited), `MOD-02` (AlphaGenome partial window coverage `1,000 bp`/gene not quantified in report/README), `MOD-03` (sparse 9-tissue GTEx & omitted HPA `skin_1`/`rectum` in Section 10 prose + `non_bcell_liability_flag=False`), `MOD-04` (residual `TME_SIGNATURE_GENES` 24 non-target genes + tracked legacy 11-target files including `1.16 MB` `05_disease_target_profiles.png`), `MOD-05` (`2,241` excluded Jardine `pre B progenitor` cells & unstratified King `*_Total`/`*_MBC` samples), `MOD-06` (`phase8_08` missing CI/units/variants & `phase8_09` overflowing spleen labels), `MOD-07` (`python src/coexpression.py` CLI fails without `--run-phase5-validation` and `README.md:60` states `>0, >1, >2` vs `0.0, 1.0, 4.0`).
- **LOW (2):** `LOW-01` (uniform `obs["tissue_char"]` string in `gse32018_mcl_bulk.h5ad`), `LOW-02` (conditional `skipTest`/degradation in Phase 7/8 tests on clean checkout).

---

## 6. Raw and Processed Data Locations

All large omics matrices and archives live locally under gitignored paths and remain untouched on disk:

### 6.1 Processed Data (`data/processed/`, 12 `.h5ad` + 2 CSV files)

| Path | Size | Format / Role | Notes |
| :--- | :---: | :--- | :--- |
| `data/processed/gse182434_lbcl.h5ad` | `357M` | Full LBCL + tonsil scRNA-seq AnnData | Gitignored pre-Phase-3 file |
| `data/processed/gse182434_lbcl_malignant_bcells.h5ad` | `81M` | Active LBCL malignant B cells (`3,353 × 49,632`) | Legacy `layers["counts"]`; no `data_contract` |
| `data/processed/gse182434_lbcl_tme_tcells.h5ad` | `117M` | LBCL TME T cells | Gitignored legacy file |
| `data/processed/gse182434_normal_bcell_atlas.h5ad` | `24M` | GSE182434 normal B/tonsil subset (`1,766 × 49,632`) | Used for `Tonsil_T2` Plasma Cell (`n=20`) |
| `data/processed/gse32018_mcl_bulk.h5ad` | `3.6M` | Active MCL bulk microarray (`37 × 19,528`) | Legacy `float32` `log2` ratios; no `data_contract` |
| `data/processed/gse130116_rr_ball.h5ad` | `1.3G` | Full GSE130116 scRNA-seq AnnData | Gitignored pre-Phase-3 file |
| `data/processed/gse130116_rr_ball_bcells.h5ad` | `319M` | Active R/R B-ALL B cells (`28,073 × 33,538`) | Legacy sparse `layers["counts"]`; no `data_contract` |
| `data/processed/gse130116_rr_ball_tme_tcells.h5ad` | `362M` | R/R B-ALL TME T cells | Gitignored legacy file |
| `data/processed/gse130116_healthy_bm_bcells.h5ad` | `27M` | GSE130116 healthy BM B-cell subset | Gitignored legacy file |
| `data/processed/gse184031_mcl_tme.h5ad` | `113M` | Full MCL CD19-depleted TME cohort | Excluded (`tme_only_mode`) |
| `data/processed/gse184031_mcl_tme_tcells.h5ad` | `26M` | MCL TME T cells (`1,496 × 33,538`) | Excluded (`tme_only_mode`) |
| `data/processed/bcell_development_reference_combined.h5ad` | `4.3M` | Legacy combined developmental atlas | Superseded by Phase 6 stratified runner |
| `data/processed/genoqc_sequence_metrics.csv` | `1.7K` | Approved 3-target sequence QC metrics (Git-tracked) | Active Phase 1 / Phase 8 input |
| `data/processed/genoqc_all_surface_sequence_metrics.csv` | `4.7K` | Legacy 11-target sequence metrics (Git-tracked) | Historical legacy artifact only |

### 6.2 Raw Sources & Reference Data (`data/raw/`)

- **Approved Target & Legacy RefSeq FASTAs + Metadata (`data/raw/`):** `CD19_{cds,mrna}_raw.fasta`, `MS4A1_{cds,mrna}_raw.fasta`, `CD22_{cds,mrna}_raw.fasta`, `ncbi_metadata.csv` (`1.5K`), plus legacy retired-target FASTAs (`CD24`, `CD37`, `CD38`, `CD40`, `CD72`, `CD79B`, `ROR1`, `TNFRSF13C`, `all_surface_targets_*.fasta`, `all_targets_*.fasta`, `ncbi_metadata_all_surface.csv`).
- **GEO Cohorts (`data/raw/GSE*/`, all gitignored):**
  - `data/raw/GSE182434/`: `GSE182434_raw_count_matrix.txt.gz` (`56M`), `GSE182434_cell_annotation.txt.gz` (`174K`), `GSE182434-GPL20301_series_matrix.txt.gz` (`3.2K`), `GSE182434-GPL24676_series_matrix.txt.gz` (`2.9K`).
  - `data/raw/GSE32018/`: `GSE32018_series_matrix.txt.gz` (`27M`), `GPL6480.annot.gz` (`7.0M`).
  - `data/raw/GSE130116/`: `GSE130116_barcodes.tsv.gz` (`2.4M`), `GSE130116_features.tsv.gz` (`298K`), `GSE130116_series_matrix.txt.gz` (`4.2K`) *(note: full raw count matrix `.mtx.gz` absent locally; current B-ALL `.h5ad` was built earlier and sits in `data/processed/gse130116_rr_ball*.h5ad`)*.
  - `data/raw/GSE184031/`: `GSE184031_RAW.tar` (`63M`), `GSE184031_series_matrix.txt.gz` (`2.8K`).
  - *(Note: `GSE132509` remains `pending_download` and is not on disk.)*
- **Normal B-Cell Reference Atlases (`data/raw/bcell_reference/`, gitignored):**
  - `jardine2021_fetal_bm_citeseq.h5ad` (`162M`, `8,978 × 35,469` + `198` ADT features in `uns`)
  - `king2021_tonsil_bcells.h5ad` (`204M`, `25,728 × 19,517`)
- **Safety & Variant Reference Tables (`data/raw/reference/`):**
  - **Git-tracked CSVs:** `gtex_normal_tissue_tpm.csv` (`6.3K`, 9 tissues), `hpa_normal_tissue_protein.csv` (`7.7K`, legacy HPA v24), `hpa_v26_three_targets_protein.csv` (`41K`, untracked live HPA v26.0, pending tracking), `normal_tissue_rna_gtex_hpa.csv` (`8.4K`), `alphamissense_surface_targets.csv` (`4.1K`, legacy 11-target audit source), `alphagenome_avi_surface_targets.csv` (`7.3K`, legacy summary).
  - **Gitignored `.csv.gz` & Raw EBI Downloads:** `alphamissense_three_targets/AF-{P15391,P11836,P20273}-F1-aa-substitutions.csv`, `phase7_alphamissense_three_targets_variants.csv.gz` (`347K`, `32,300` rows), `phase7_alphagenome_input_variants.csv.gz` (`59K`, `9,000` rows), `phase7_alphagenome_avi_variant_scores.csv.gz` (`577K`, `9,000` rows).

---

## 7. Current Offline Test Status (Audit Baseline)

- **Reported Audit Suite Result (no code changes since):** `MPLCONFIGDIR=/tmp/mpl /opt/homebrew/Caskroom/miniforge/base/envs/bioinfo/bin/python -m unittest discover -s tests -v` -> **`Ran 98 tests in 13.006s — OK`**.
- **Remote GitHub Actions Status:** `.github/workflows/ci.yml` is currently untracked locally and has **not** run remotely on GitHub Actions.

---

## 8. Unresolved or Inconsistent Audit Statements Identified in Phase 9A

Inspection of `docs/audit/PHASE9_RELEASE_READINESS_AUDIT.md` and direct workspace metadata revealed the following minor inconsistencies in the audit document (preserved untouched per Phase 9A read-only rules and slated for remediation in Phase 9B):

1. **Markdown Table Parser Failure at `PHASE9_RELEASE_READINESS_AUDIT.md:178`:** Row 2 of Section 6.2 contains `GSE182434_Tonsil_T2 \| Plasma Cell`, where `src/validation.py::validate_markdown_tables()` splits naively on `|` and raises `ValueError: Markdown table row at line 178 has 4 columns, expected 3`.
2. **GTEx Unsampled Tissue Count Discrepancy (`38/47` vs `39/47` vs Actual `44/53`):** `PHASE9_RELEASE_READINESS_AUDIT.md` states `38/47` unsampled tissues in Section 4.2/`MOD-03` (`lines 142, 218`) and `39/47` in Section 6.2/`MOD-06` (`lines 182, 221`). Direct inspection of `results/tables/phase6_safety_normal_tissue_profile.csv` shows **`53` unique tissues per target**, of which **`9` are `measured`** and **`44` (`44/53 = 83.0%`) are `tissue_not_sampled`** (`N/S` in `phase8_09_normal_tissue_safety.png`).
3. **Imprecise Untracked Count (`40+` vs Exact `65` / `52`):** `PHASE9_RELEASE_READINESS_AUDIT.md` (`lines 21, 193, 209`) states `"40+ untracked files/directories"`. Exact `git status --porcelain=v1 -uall` before Phase 9A shows **`65` untracked files** (`52` directory-collapsed entries).
4. **Partial `.h5ad` Inventory Coverage:** Section 1.3 audits the `7` primary `.h5ad` files consumed directly by Phases 4–6 pipelines, whereas `14` total `.h5ad` files exist across `data/processed/` (`12`) and `data/raw/bcell_reference/` (`2`); all `7` additional `.h5ad` files under `data/processed/` are likewise pre-Phase-3 legacy or combined objects lacking `uns["data_contract"]`.
5. **Missing Raw 10x `.mtx.gz` Archive Check for `GSE130116`:** `data/raw/GSE130116/` locally contains `GSE130116_barcodes.tsv.gz`, `GSE130116_features.tsv.gz`, and `GSE130116_series_matrix.txt.gz`, without a standalone per-sample `matrix.mtx.gz` tarball (the intact raw sparse integer UMI layer currently resides in `data/processed/gse130116_rr_ball*.h5ad::layers["counts"]`). Phase 9B must verify `GSE130116` raw archive retrieval or explicitly pass the verified `layers["counts"]` sparse integer matrix through `preprocess_gse130116()` without losing raw counts.

---

**Phase 9A Readiness Conclusion:** Branch `phase9-release-remediation` is cleanly established on commit `ed37702ba37fc7f00904662152135a324680b0b7`, all `27` modified files, `65` prior untracked files, and `84` ignored raw/processed files are preserved untouched, and **Phase 9B remediation can safely begin upon user approval.**
