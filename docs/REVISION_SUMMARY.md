# CARTAtlas Comprehensive Revision Summary (Phases 1–8)

**Repository:** `DarkGlass97/CARTAtlas`  
**Base Git Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`  
**Revision Date:** 2026-12-08  
**Governance Scope:** Strictly *Homo sapiens* (`tax_id: 9606`, `GRCh38`), three CAR-T targets (`CD19`, `MS4A1` [CD20], `CD22`), and three B-cell malignancies (`LBCL`, `MCL`, `R/R B-ALL`).

---

## 1. Phase-by-Phase Technical & Scientific Revisions

| Phase | Domain | Key Defects Fixed & Architectural Upgrades | Primary Validated Artifacts |
| :--- | :--- | :--- | :--- |
| **Phase 1** | Strict 3-Target Scope Enforcement | Removed 8 retired alternative targets (`CD79B`, `CD37`, `TNFRSF13C`, `CD72`, `ROR1`, `CD40`, `CD38`, `CD24`) and intracellular marker panels from active target validation and discovery modules; preserved legacy 11-target files separately on disk. | `config/target_panels.yaml`, `src/panels.py` |
| **Phase 2** | Dataset Provenance & Source Validation | Verified GEO accessions, PMIDs, DOIs, sample/donor/timepoint/sorting metadata, and SHA-256 digests (`25` verified files locally); replaced hardcoded paths with portable relative paths; blocked `GSE184031` (`CD19`-depleted) and isolated `GSE132509` (`pending_download`). | `config/dataset_manifest.yaml`, `src/provenance.py`, `docs/data/DATA_PROVENANCE.md` |
| **Phase 3** | Reproducible Input Data Processing | Implemented accession-specific `scRNA-seq` and `Agilent` microarray adapters separating unmodified raw count layers from normalized expression while retaining original annotations and QC metrics. | `src/preprocessing.py`, `docs/data/PROCESSING_WORKFLOW.md`, `docs/data/QC_REPORTING.md` |
| **Phase 4** | Statistical Engine Correction | Fixed `GSE32018` (`MCL`) invalid log-fold-change clipping by computing true Agilent `log2` ratio differences with Smyth (2004) empirical Bayes moderation (`d0=2.45`) + separate LN (`n=7`) / Tonsil (`n=6`) contrasts; recovered true **`n=7` paired `R/R B-ALL` patients** (`GSE130116`) analyzed with `pydeseq2` (`~ patient_id + timepoint`); withheld inferential testing for `GSE182434` (`GCB n=1` vs. `ABC n=3`). | `src/statistics.py`, `results/tables/phase4_*.csv`, `results/tables/phase4_statistics_provenance.json` |
| **Phase 5** | RNA Detection, Co-Detection & Sorting Bias | Replaced "antigen positivity / coverage / reservoir" overclaims with exact RNA detection metrics (`detected_cells`, `total_cells`, `donor_level_detection_fraction_mean`) across thresholds (`0.0`, `1.0`, `2.0`) and UMI depth bins; propagated `selection_biased_cd19_cd20_enrichment` on `GSE182434` and `1:5` sorting mix on `GSE130116`. | `src/coexpression.py`, `results/tables/phase5_*.csv` |
| **Phase 6** | B-Cell Development & Normal-Tissue Safety | Stratified development by `(source_dataset, tissue_origin, age_group, stage, donor_id)` without pooling fetal BM with pediatric tonsil; added single/pooled donor guards; kept RNA strictly separate from missing CITE-seq ADT (`unavailable_in_dataset`); fetched live **HPA v26.0** cell-type IHC (`293` records) separated from GTEx v10 RNA; evaluated `GSE132509` healthy PBMMC vs. leukemia separation. | `src/development_atlas.py`, `src/safety_immunology.py`, `src/data_acquisition/hpa_fetcher.py`, `results/tables/phase6_*.csv` |
| **Phase 7** | Target Transcript Integrity & Variant Evidence | Validated RefSeq MANE Select `mRNA`/`CDS`/UTR boundaries (`CD19`, `MS4A1`, `CD22`); audited legacy `82,593` total vs. stale `77,593` README value (`+5,000`) and acquired authentic per-variant EBI AlphaMissense tables (`32,300` rows) plus pinned `alphagenome==2.1.0` live AVI inputs & scores (`9,000` SNVs); separated observed, predicted, and cited-experimental evidence tiers. | `src/antigen_escape.py`, `src/data_acquisition/variant_fetcher.py`, `results/tables/phase7_*.csv` |
| **Phase 8** | Integration, Figures, Validation & CI | Upgraded `src/provenance.py` (`git_commit`, `software_versions`, `execution_date`, portable paths), built `src/validation.py`, regenerated all 8 `phase8_*.png` figures, generated the 12-section report (`results/reports/cartatlas_three_target_scientific_report.md`), configured GitHub Actions CI, pinned deps, documented third-party licenses, and rewrote `README.md`. | `src/validation.py`, `src/generate_report.py`, `src/visualize.py`, `.github/workflows/ci.yml`, `results/reports/cartatlas_three_target_scientific_report.md` |

---

## 2. Historical / Legacy Artifacts Preserved (Never Deleted, Strictly Excluded from Active Synthesis)

Pre-revision 11-target and pre-Phase 4 legacy files remain on disk in `data/processed/genoqc_all_surface_sequence_metrics.csv`, `results/tables/` (`target_discovery_evidence_matrix.*`, original `bcell_development_*`, `disease_*`, `coexpression_*`, `antigen_escape_*`, `safety_*`, `genoqc_all_surface_summary_statistics.csv`), `results/figures/04_*`–`09_*`, and `results/reports/genoqc_cart_research_report.md`. Automated Phase 8 reporting and validation scripts strictly consume validated 3-target tables (`phase4_`–`phase7_` and `genoqc_sequence_metrics.csv`) and `phase8_*.png` figures.
