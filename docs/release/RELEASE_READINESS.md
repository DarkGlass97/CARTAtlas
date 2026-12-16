# CARTAtlas — Stage 6 Release Readiness Assessment

**Branch:** `release/stage6`  
**Assessment Date:** `2026-12-16`  
**Baseline Audit:** [`docs/audit/PHASE9_RELEASE_READINESS_AUDIT.md`](../audit/PHASE9_RELEASE_READINESS_AUDIT.md)

---

## 1. Open-Findings Status (All 19 Phase 9 Audit Findings)

| Finding | Severity | Status | File & Line Evidence | Notes |
| :--- | :--- | :--- | :--- | :--- |
| `CRIT-01` | CRITICAL | `FIXED` | `src/statistics.py:1234,1242,1255`, `src/coexpression.py:1474-1475` | Both Phases 4 & 5 read strictly `*_reconstructed.h5ad` files and call `validate_data_contract()`. |
| `CRIT-02` | CRITICAL | `FIXED` | `src/development_atlas.py:999-1003`, `src/visualize.py:596-658` | `Jardine 2021` CITE-seq ADT (`CD19`, `CD20`, `CD22`) extracted from `obsm['adt']` and plotted in `phase8_04` Panel B (`background_normalized_adt`). |
| `CRIT-03` | CRITICAL | `FIXED` | `src/generate_report.py:1351-1384,1464`, `tests/unit/test_report_table_consistency.py` | MCL prose is dynamically generated from `phase4_mcl_microarray_ebayes.csv` and programmatically verified by `test_report_table_consistency.py`. |
| `CRIT-04` | CRITICAL | `FIXED` | `docs/audit/*`, `results/reports/cartatlas_three_target_scientific_report_provenance.json` | Legacy `/Users/` provenance JSONs removed in Stage 5B (SHA-256s in `archive/archive_manifest.csv`); personal workstation paths and local username sanitized (personal-username grep returns `0` matches). |
| `HIGH-01` | HIGH | `MITIGATED_BY_DISCLOSURE` | `src/statistics.py:496`, `README.md:147-151`, `cartatlas_three_target_scientific_report.md` | Method honestly labeled `python_smyth2004_ebayes_unbenchmarked_against_r_limma`; `Rscript`/`limma` absent locally and no R `limma` parity benchmark exists. |
| `HIGH-02` | HIGH | `FIXED` | `src/coexpression.py:833-999` | Pooled-cell pseudoreplicated p-values removed (`biological_unit_of_observation = donor`). |
| `HIGH-03` | HIGH | `FIXED` | `src/generate_report.py:1180-1245` | Filters strictly to `detection_basis == "raw_counts"` so duplicated basis rows are never printed. |
| `HIGH-04` | HIGH | `FIXED` | `src/visualize.py:1940-1974` | Queries exact `mcl_vs_normal_lymph_node` and `mcl_vs_reactive_tonsil` keys; Panel A legend repositioned cleanly. |
| `HIGH-05` | HIGH | `FIXED` | `src/visualize.py:462-675` | `phase8_04` sorted by `stage_order`, compact Panel A labels, dot-size & colour legends, Jardine ADT plotted with `background_normalized_adt` scale, `2,489`/`788` drop note added. |
| `HIGH-06` | HIGH | `STILL_OPEN` | `LICENSE`, `README.md`, `.github/workflows/ci.yml` | Root MIT `LICENSE` is present and referenced, and local offline tests pass; however `gh` CLI is absent locally so remote GitHub Actions CI run status on `main`/PR is `UNVERIFIED` locally (owner must verify green CI on GitHub PR). |
| `MOD-01` | MODERATE | `FIXED` | `README.md:187`, `src/generate_report.py` Sec. 3 | All `src/preprocessing.py` references updated to `src/preprocessing/`. |
| `MOD-02` | MODERATE | `FIXED` | `src/generate_report.py` Sec. 9.3, `cartatlas_three_target_scientific_report.md` | Exact `1,000 bp`/gene `GRCh38` window coordinates and coverage explicitly disclosed in Section 9.3. |
| `MOD-03` | MODERATE | `STILL_OPEN` | `data/raw/reference/gtex_normal_tissue_tpm.csv`, `src/generate_report.py` Sec. 10 | Local GTEx v10 CSV retains `9` measured tissues (remaining tissues marked `tissue_not_sampled`); HPA v26.0 `MS4A1` `skin 1` and `rectum` staining is now explicitly noted in Report Section 10. |
| `MOD-04` | MODERATE | `FIXED` | `archive/ARCHIVE_MANIFEST.md`, `src/safety_immunology.py` | Legacy 11-target figures/tables archived and removed in Stage 5B; `target_discovery.py` restricted to 3 primary targets. |
| `MOD-05` | MODERATE | `FIXED` | `results/phase9c_normal_bcell_atlas/`, `src/development_atlas.py`, `src/visualize.py` | `King 2021` `Total` vs `MBC_enriched` stratified; `2,489` Jardine and `788` King Phase 6 exclusions explicitly disclosed (`results/phase9c_normal_bcell_atlas/` is zero-loss). |
| `MOD-06` | MODERATE | `FIXED` | `src/visualize.py`, `results/figures/phase8_08_transcript_integrity_and_relapse_shifts.png`, `phase8_09_normal_tissue_safety.png` | `phase8_08` renamed & annotated with `Δ/p/FDR` and `exploratory_paired_t_log_expr` label; `phase8_09` omits `N/S` placeholders. |
| `MOD-07` | MODERATE | `FIXED` | `README.md`, `src/coexpression.py` | `README.md` Section 6 & 5.2 updated to `python src/coexpression.py --run-phase5-validation` and raw thresholds `0, 1, 4`. |
| `LOW-01` | LOW | `FIXED` | `src/preprocessing/microarray_adapter.py`, `docs/data/QC_REPORTING.md` | `GSE32018` `sample_title`-derived `tissue_origin` (`lymph_node` `n=7` vs `tonsil` `n=6`) preserved and documented. |
| `LOW-02` | LOW | `STILL_OPEN` | `tests/unit/test_phase7_transcript_variants.py`, `tests/unit/test_phase8_integration_validation.py` | Optional `.csv.gz` variant tests use `skipTest` when gitignored `.csv.gz` files are absent in CI; core offline suite runs deterministically. |

---

## 2. Final Release Verdict

**Verdict:** **`READY_WITH_LISTED_LIMITATIONS`**

1. **Remote CI Verification (`HIGH-06`):** `gh` CLI is not installed locally; owner must confirm GitHub Actions `.github/workflows/ci.yml` passes green on the PR targeting `main`.
2. **R / `limma` Parity (`HIGH-01`):** `Rscript` / Bioconductor `limma` is absent in the local environment; `GSE32018` uses `python_smyth2004_ebayes_unbenchmarked_against_r_limma`.
3. **GTEx Scope (`MOD-03`):** Local GTEx v10 RNA covers `9` measured tissues (`49` tissues in HPA v26.0 IHC).
4. **Cohort Annotation & Power Limits:** `GSE130116` (`28,073` B-lineage cells, `1:5` sort) and `GSE303064` (`125,203` cells) lack author cell-type labels; `GSE153697` is `n=1`; `Jardine 2021` is `donor_id='pooled'`; `AlphaMissense` (`32,300`) and `AlphaGenome` (`9,000`) are theoretically enumerated models.
