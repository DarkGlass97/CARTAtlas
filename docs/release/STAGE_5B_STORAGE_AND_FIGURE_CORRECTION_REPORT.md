# CARTAtlas — Stage 5B Storage Minimization & Measurement-Aware Figure Correction Report

**Branch:** `release/r1` (HEAD `82570d74d690c8f9baf6c605184b6f29c0eaa3d7`, uncommitted) | **Date:** `2026-12-10`  
**Verdict:** **`STAGE_5B_READY_FOR_ACCEPTANCE`** (awaiting user review before Stage 6)

---

## 1. Before & After Storage Usage

| Metric | Value | Notes |
|---|---:|---|
| **Total project size before Stage 5B (`du -sk .`)** | `17,586,932 KB` (`17G`) | Measured on branch `release/r1` prior to Stage 5B deletions |
| **Total project size after Stage 5B (`du -sk .`)** | `5,156,612 KB` (`4.9G`) | Measured directly after deleting `56` files + `55` `__pycache__` files |
| **Net local disk space recovered** | **`12,430,320 KB` (`11.85 GiB` / `12.73 GB`)** | **`70.7%` reduction** while retaining `48/48` verified `data/raw/` inputs & all `6` active core reconstructed H5ADs |
| **Exact deleted file payload (`stage5b_deleted_files_log.csv` + caches)** | `12,722,491,908 B` (`11.849 GiB`) | `56` logged files (`12,720,930,340 B`) + `55` `__pycache__` bytecode files (`1,561,568 B`) |

---

## 2. Deleted Files & Categories

Every deleted path, byte size, and justification is logged in [`docs/release/stage5b_deleted_files_log.csv`](stage5b_deleted_files_log.csv):

| Deletion Category | Files Deleted | Total Size | Rationale |
|---|---:|---:|---|
| `obsolete_legacy_h5ad` | `12` | `2,877,687,972 B` (`2.88 GB`) | Superseded legacy pre-remediation H5ADs (`gse130116_rr_ball.h5ad`, `gse182434_lbcl.h5ad`, `gse184031_*`, `bcell_development_reference_combined.h5ad`, `gse32018_mcl_bulk.h5ad`, etc.) with `0` active code dependencies. |
| `redundant_regenerable_h5ad` | `8` | `9,841,828,973 B` (`9.84 GB`) | Intermediate reconstructed H5ADs (`gse303064_mcl_scrna_reconstructed.h5ad`, `gse130116_rr_ball_reconstructed.h5ad`, `gse153358_ball_citeseq_reconstructed.h5ad`, `gse132509_*`, `roider2020_*`, `jardine2021_fetal_bm_citeseq_reconstructed.h5ad`, `gse153697_*`); final CSVs/PNGs are already finalized and each H5AD is 100% regenerable from retained `data/raw/` archives. |
| `out_of_scope_fasta_or_meta` | `11` | `67,497 B` (`67.5 KB`) | Strictly retired alternative marker FASTAs (`CD24`, `CD38`, `CD40`, `CD72`), obsolete 11-target `all_surface_targets_{cds,mrna}_raw.fasta`, and `ncbi_metadata_all_surface.csv` (`0` code/test references). |
| `archived_legacy_payload` | `25` | `1,345,898 B` (`1.35 MB`) | Superseded pre-Phase-4 outputs previously moved to `archive/legacy_pre_phase4/`; deleted with pre/post SHA-256 checksums preserved (`DELETED_STAGE_5B`) in [`archive/archive_manifest.csv`](../../archive/archive_manifest.csv) & [`archive/ARCHIVE_MANIFEST.md`](../../archive/ARCHIVE_MANIFEST.md). |
| `python_pycache` | `55` | `1,561,568 B` (`1.56 MB`) | Regenerable `**/__pycache__` bytecode files. |

---

## 3. Retained Large Files & Reproducibility Justification

| Retained Large File / Group | Size on Disk | Why Retained |
|---|---:|---|
| **`data/processed/gse182434_lbcl_reconstructed.h5ad`** | `837.91 MB` | Direct input for Phase 6 Tonsil `T2` normal control extraction (`src/development_atlas.py`). |
| **`data/processed/gse130116_rr_ball_bcells_reconstructed.h5ad`** | `745.95 MB` | Active B-lineage input for Phases 4 & 5 (`src/statistics.py`, `src/coexpression.py`, `PyDESeq2`). |
| **`data/processed/king2021_tonsil_bcells_reconstructed.h5ad`** | `686.95 MB` | Active stratified normal tonsil input for Phase 6 & Phase 9C (`src/development_atlas.py`). |
| **`data/processed/gse182434_lbcl_malignant_bcells_reconstructed.h5ad`** | `184.94 MB` | Active DLBCL input for Phases 4 & 5 (`src/statistics.py`, `src/coexpression.py`). |
| **`data/processed/jardine2021_fetal_bm_blineage_reconstructed.h5ad`** | `127.14 MB` | Active normal fetal BM RNA + `CD19`/`CD20`/`CD22` CITE-seq ADT input (`src/development_atlas.py`). |
| **`data/processed/gse32018_mcl_bulk_reconstructed.h5ad`** | `7.92 MB` | Active MCL bulk microarray input for Phase 4 empirical Bayes (`src/statistics.py`). |
| **Verified `48/48` `data/raw/` Source Archives & References** | `~2.5 GB` | Upstream GEO/CELLxGENE/heiDATA/RefSeq/HPA/AlphaMissense/AlphaGenome source bundles verified by SHA-256 (`verify_source_file_checksums(strict=True)`); enable complete offline regeneration of any pruned H5AD. |
| **Validated Final PNGs (`phase8_04`, `phase8_07`, `phase8_09`, etc.)** | `1.56 MB`, `1.20 MB`, `0.71 MB` | Publication figures tracked for Stage 6 / public release. |

---

## 4. H5AD & FASTA Retention Decisions

- **H5AD Strategy:** Of `28` H5ADs originally on disk, `20` obsolete/redundant/regenerable `.h5ad` files under `data/processed/` (`12.72 GB`) were deleted. The **`6` core active reconstructed `.h5ad` files (`2.59 GB`)** plus the **`2` source reference `.h5ad` files (`384.57 MB`)** under `data/raw/bcell_reference/` remain intact locally (and gitignored; `0` H5ADs tracked by Git).
- **FASTA Strategy:** Retained `CD19`, `MS4A1`, `CD22` (primary), `TNFRSF13C`, `CD79B`, `ROR1`, `CD37` (conditional secondary), `all_targets_{cds,mrna}_raw.fasta` (referenced by `src/genoqc.py:251-252`), and `ncbi_metadata.csv` (`17` files totaling `44,987 B`). Deleted `11` retired out-of-scope / legacy surface FASTA & metadata files (`CD24`, `CD38`, `CD40`, `CD72`, `all_surface_targets_*`, `ncbi_metadata_all_surface.csv`).

---

## 5. Corrected Figures (`phase8_04` & `phase8_09`)

Audit of all `10` retained PNGs and their underlying CSVs established that **8** figures (`phase8_01`, `02`, `03`, `05`, `07`, `08`, `stage4_01`, `stage4_02`) plot 100% measured values (`0` unmeasured placeholders; `GSE182434` `GCB CD19-CD20-` in `phase8_07` reflects `0.0` across `total_cells = 2` measured cells). **Two** figures plotted unmeasured placeholders (`"N/S"`, `"Not meas."`, `"Miss"`) and were corrected at the data-filtering & plotting stage inside [`src/visualize.py`](../../src/visualize.py):

1. **`results/figures/phase8_04_bcell_development_atlas.png` (`7261x2914`, `1,557,917 B`)**
   - **Root Problem:** Shared x-axis plotted `4` unsampled canonical stages (`Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, `Transitional B`) as `"N/S"` columns across both panels, and rendered `"Not meas."` placeholder tiles across `41` `King_2021_Tonsil` and `GSE182434_Tonsil_T2` columns in Panel B despite zero CITE-seq ADT data in those cohorts.
   - **Source Fix (`prepare_measured_bcell_development_panels()` + `plot_bcell_development_atlas()`):** Filtered Panel A strictly to `sampling_status == "sampled"` rows with finite `rna_mean_expression` and `rna_pct_expressing` (**`44` measured strata**); filtered Panel B strictly to `sampling_status == "sampled"`, `surface_protein_source == "cite_seq_adt"`, and finite `surface_protein_abundance` (**`3` measured `Jardine_2021_Fetal_BM` stages ONLY**: `Pro-B`, `Immature B`, `Mature Naive B`). Decoupled Panel A and Panel B onto independent axes and omitted `"N/S"` and `"Not meas."` drawing completely (also omits Panel B cleanly if RNA-only data are supplied).
2. **`results/figures/phase8_09_normal_tissue_safety.png` (`4220x2751`, `708,918 B`)**
   - **Root Problem:** Forced GTEx v10 RNA and HPA v26.0 IHC onto a shared `53`-tissue x-axis, producing `44` grey `"N/S"` columns in Panel A1 and `4` grey `"Miss"` columns (`activated_t_cells`, `granulocytes_neutrophils`, `vascular_endothelium`, `whole_blood`) in Panel A2.
   - **Source Fix (`prepare_measured_safety_panels()` + `plot_safety_and_tme_context()`):** Split inputs strictly into measured GTEx RNA rows (`gtex_rna_status == "measured"` -> **`9` measured tissues**) for Panel A1 and measured HPA v26.0 IHC rows (`hpa_protein_status == "measured"` -> **`49` measured tissues**) for Panel A2 on independent axes, omitting unmeasured compartments and removing all `"N/S"` and `"Miss"` placeholders cleanly.

Only these `2` affected PNGs were regenerated; the `8` unaffected PNGs remain byte-identical. Both regenerated PNGs were visually inspected via `read_file`.

---

## 6. Measurement Modality & Provenance Mapping Across All 10 Final Figures

| Figure ID & Path | Modalities Shown (Strictly Separated) | Authoritative Source CSV(s) | Generating Code | Zero Unmeasured / Zero-Imputed |
|---|---|---|---|---|
| `phase8_01_sequence_length_comparison.png` | Canonical RefSeq length (bp) | `data/processed/genoqc_sequence_metrics.csv` | `src/visualize.py::plot_length_comparison` | Verified (`0` NaNs) |
| `phase8_02_gc_percentage_comparison.png` | Canonical RefSeq GC% & AT% | `data/processed/genoqc_sequence_metrics.csv` | `src/visualize.py::plot_gc_comparison` | Verified (`0` NaNs) |
| `phase8_03_nucleotide_composition_qc.png` | Canonical RefSeq ACGT composition (%) | `data/processed/genoqc_sequence_metrics.csv` | `src/visualize.py::plot_nucleotide_composition` | Verified (`0` NaNs) |
| **`phase8_04_bcell_development_atlas.png`** *(fixed)* | Panel A: scRNA-seq (`44` strata); Panel B: CITE-seq ADT (`3` Jardine stages) | `results/tables/phase6_bcell_development_rna_summary.csv`, `phase6_bcell_development_protein_summary.csv` | `src/visualize.py::prepare_measured_bcell_development_panels` -> `plot_bcell_development_atlas` | Verified (`0` `"N/S"` / `"Not meas."`) |
| `phase8_05_disease_target_profiles.png` | Panel A: scRNA; Panel B: bulk microarray `log2FC`; Panel C: paired pseudobulk `log2FC` | `phase5_rna_detection_summary.csv`, `phase4_mcl_microarray_ebayes.csv`, `phase4_rr_ball_paired_pseudobulk_stats.csv` | `src/visualize.py::plot_phase8_disease_profiles` | Verified (`0` NaNs) |
| `phase8_07_target_coexpression_combinations.png` | scRNA-seq co-detection (`raw_counts > 0`) | `results/tables/phase5_coexpression_summary.csv` | `src/visualize.py::plot_target_coexpression` | Verified (`0` NaNs) |
| `phase8_08_antigen_escape_analysis.png` | Panel A: RefSeq ORF length; Panel B: scRNA donor mean shift | `phase7_transcript_integrity_qc.csv`, `phase4_antigen_escape_treatment_shifts.csv` | `src/visualize.py::plot_antigen_escape_profiles` | Verified (`0` NaNs) |
| **`phase8_09_normal_tissue_safety.png`** *(fixed)* | Panel A1: GTEx RNA (`9` tissues); Panel A2: HPA IHC (`49` tissues) | `results/tables/phase6_safety_normal_tissue_profile.csv` | `src/visualize.py::prepare_measured_safety_panels` -> `plot_safety_and_tme_context` | Verified (`0` `"N/S"` / `"Miss"`) |
| `stage4_01_complementary_primary_cohorts.png` | Panels A/C/D: scRNA; Panel B: CITE-seq ADT (`GSE153358`) | `stage4_gse153358_ball_rna_adt_summary.csv`, `stage4_gse303064_mcl_primary_targets_summary.csv`, `stage4_roider2020_dlbcl_rln_summary.csv` *(footnote-only note from `stage4_gse153697_post_cart_case_summary.csv`)* | `src/visualize.py::generate_stage4_complementary_figures` | Verified (`0` NaNs) |
| `stage4_02_secondary_targets_eligible_layer.png` | Gated secondary scRNA & `GSE32018` microarray `log2FC` | `results/tables/stage4_secondary_targets_eligible_summary.csv` | `src/visualize.py::generate_stage4_complementary_figures` | Verified (eligible strata only) |

---

## 7. Synchronization of Inventories & Documentation

Updated [`docs/release/figure_inventory.csv`](figure_inventory.csv), [`docs/release/final_retained_figures.csv`](final_retained_figures.csv), [`docs/release/stage4_figure_traceability_manifest.csv`](stage4_figure_traceability_manifest.csv), [`docs/release/figure_to_data_traceability.csv`](figure_to_data_traceability.csv), [`docs/release/final_output_inventory.csv`](final_output_inventory.csv) (`61` items), [`archive/ARCHIVE_MANIFEST.md`](../../archive/ARCHIVE_MANIFEST.md), [`archive/archive_manifest.csv`](../../archive/archive_manifest.csv), and [`README.md`](../../README.md).

---

## 8. Offline Tests & Deterministic Validation Results

- **Full Offline Unit Test Suite (`MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v`):**
  - Result: **`Ran 130 tests in 19.908s` — `OK`** (`0` failures, `0` errors, `0` skipped; includes `4` new measurement-aware tests in `tests/unit/test_stage5b_measurement_aware_figures.py` and re-verified after final edits below).
  - Note: Unit tests validate code/figure/contract behavior on deterministic fixtures and table consistency; they do not represent a rerun of heavy upstream H5AD ingestion.
- **Deterministic Validation & Checksums:** `run_phase8_full_validation()` (`status: passed`, `22` CSVs, `5` provenance JSONs, `8` Phase 8 PNGs, `14` report tables, `0` leaked alternative symbols), `validate_provenance_json("results/tables/stage4_complementary_provenance.json")` (`passed`), `verify_source_file_checksums(strict=True)` (`48/48` verified, `0` mismatches, `0` missing files), `validate_markdown_tables()` (`passed` on updated docs), `0` PDFs, `0` tracked H5ADs, `0` active `CELLXGENE_BONEMARROWMAP` references.

---

## 9. Remaining Limitations

1. **Modalities & Unsampled Stages Omitted from Visuals:** Unsampled developmental stages (`Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, `Transitional B`), non-ADT cohorts (`King 2021`, `GSE182434` T2 in ADT panel), and unmeasured GTEx (`44`) / HPA (`4`) tissue compartments are omitted from figures and retained strictly in the source CSVs (`not_sampled_in_dataset`, `unavailable_in_dataset`, `missing_protein_evidence`).
2. **`R`/`limma` & Cohort Constraints:** Same preserved constraints (`python_smyth2004_ebayes_unbenchmarked_against_r_limma`; `GSE303064` without author cell-type annotations & SND controlled FASTQs; `GSE182434` `CD19+CD20+` FACS selection; `GSE153358` overlapping `GSE130116`; `GSE153697` `n=1` case study; theoretical in silico variant scope).
3. **Stage 6 Gate:** Final scientific report narrative integration (`cartatlas_three_target_scientific_report.md` including `stage4_*` complementary cohorts & Stage 5B measurement-aware figure updates), optional Git commit/push on `release/r1`, and remote CI check remain for Stage 6.
