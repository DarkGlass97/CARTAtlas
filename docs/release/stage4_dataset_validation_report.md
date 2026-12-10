# CARTAtlas — Stage 4 Dataset Validation & Intake Report

**Branch:** `release/r1` | **Scope:** `CD19`, `MS4A1` (`CD20`), `CD22` (+ separate conditional secondary layer)

## Summary

- **Validated / Validated-with-Limitations Processed H5ADs:** 14 objects (all passing strict 10-field `validate_data_contract()`).
- **Rejected with Explicit Reason:** `GSE184031` (CD19-depleted PBMC; malignant B cells absent by design), `GSE132509` `PRE-T.1`/`PRE-T.2` (`5,686` Pre-T ALL cells excluded from B-ALL), `ROIDER_2020_HEIDATA` FL/tFL (`FL1-4`, `tFL1-2` excluded).
- **SHA-256 Raw Source Verification:** `48/48` source files verified via `verify_source_file_checksums(strict=True)` with `0` mismatches.
- **Manifest Corrections Applied:** Updated `GSE132509` PMID from stale `32404982` to verified `32415257` (Caron et al., *Sci Rep* 2020) and `PBMMC` tissue annotation to `bone_marrow_mononuclear_cells` (`!Series_overall_design`).

## Dataset Validation Inventory

| Dataset ID | Accession | Disease / Context | Shape (cells x features) | Assay & Scale | Raw Counts | ADT | Status | Notes |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `GSE182434_FULL` | `GSE182434` | LBCL | 28416 x 49632 | `scrna_seq` / `log1p_cpm_normalized` | True | False | **VALIDATED_WITH_LIMITATIONS** | CD19/CD20 FACS-sorted; includes 4 DLBCL + 3 FL (excluded) + 1 Tonsil T2 |
| `GSE182434_MALIGNANT_B` | `GSE182434` | LBCL | 3353 x 49632 | `scrna_seq` / `log1p_cpm_normalized` | True | False | **VALIDATED_WITH_LIMITATIONS** | Derived exact subset (3353 malignant DLBCL B cells); CD19+/CD20+ FACS sorting bias; GCB n=1 |
| `GSE32018_MCL_BULK` | `GSE32018` | MCL | 37 x 19528 | `bulk_microarray` / `log2_ratio_normalized` | False | False | **VALIDATED_WITH_LIMITATIONS** | Unsorted bulk Agilent log2 ratios; 24 MCL vs 13 controls (7 LN, 6 tonsil); Python Smyth eBayes unbenchmarked against R limma |
| `GSE130116_FULL` | `GSE130116` | R/R B-ALL | 159703 x 33538 | `scrna_seq` / `log1p_cpm_normalized` | True | False | **VALIDATED_WITH_LIMITATIONS** | 1:5 CD19+/CD19-CD45+ sorted BM; 7 B-ALL + 4 healthy BM; cell selection inherited from legacy manifest |
| `GSE130116_BCELLS` | `GSE130116` | R/R B-ALL | 28073 x 33538 | `scrna_seq` / `log1p_normalized` | True | False | **VALIDATED_WITH_LIMITATIONS** | Derived exact B-lineage subset (28073 cells, 7 paired dx/rel patients); 1:5 CD19+/CD19-CD45+ sorting |
| `JARDINE_2021_FULL` | `Jardine_2021` | Normal Reference | 8978 x 35469 | `scrna_seq` / `log1p_normalized` | True | True | **VALIDATED_WITH_LIMITATIONS** | Fetal BM (5th LMP mo); donor_id='pooled' descriptive only; RNA + CD19/CD20/CD22 ADT preserved |
| `JARDINE_2021_BLINEAGE` | `Jardine_2021` | Normal Reference | 3507 x 35469 | `scrna_seq` / `log1p_normalized` | True | True | **VALIDATED_WITH_LIMITATIONS** | 3507 B-lineage fetal BM cells; donor_id='pooled'; CD19/CD20/CD22 ADT in obsm['adt'] |
| `KING_2021_TONSIL` | `King_2021` | Normal Reference | 25728 x 19517 | `scrna_seq` / `log1p_normalized` | True | False | **VALIDATED_WITH_LIMITATIONS** | 25728 tonsil B cells across 7 donors; Total vs MBC_enriched stratified; RNA only (no ADT) |
| `GSE153358_BALL_CITESEQ` | `GSE153358` | R/R B-ALL | 42621 x 21215 | `cite_seq` / `log1p_normalized` | True | True | **VALIDATED_WITH_LIMITATIONS** | 4 patients (ETV003, PH002 overlap GSE130116) x 3 timepoints; RNA + CD19/CD20/CD22 ADT; 1:5 CD19+/CD19-CD45+ sort; non-independent |
| `GSE303064_MCL_SCRNA` | `GSE303064` | MCL | 125203 x 36601 | `scrna_seq` / `log1p_normalized` | True | False | **VALIDATED_WITH_LIMITATIONS** | 20 samples / 11 patients (4 paired P/R); GEO processed 10x HDF5 matrices (FASTQ restricted at SND); no author cell-type labels |
| `GSE153697_POST_CART` | `GSE153697` | R/R B-ALL | 2919 x 33538 | `scrna_seq` / `log1p_normalized` | True | False | **VALIDATED_WITH_LIMITATIONS** | Single patient (n=1) pre/post-CD19 CAR-T x CD19+/CD19- case study; no population-level inference |
| `GSE132509_BALL_DIAG` | `GSE132509` | R/R B-ALL | 26339 x 33694 | `scrna_seq` / `log1p_normalized` | True | False | **VALIDATED_WITH_LIMITATIONS** | Diagnosis-only pediatric B-ALL (4 ETV6-RUNX1, 2 HHD); Pre-T ALL (n=5686) excluded; PMID 32415257 |
| `GSE132509_HEALTHY_PBMMC` | `GSE132509` | Normal Reference | 6897 x 33694 | `scrna_seq` / `log1p_normalized` | True | False | **VALIDATED_WITH_LIMITATIONS** | 3 healthy pediatric BM PBMMC controls separated from leukemia; B cells grouped with Monocytes ('B cells + Mono') |
| `ROIDER_2020_DLBCL_RLN` | `ROIDER_2020_HEIDATA` | LBCL | 16214 x 32991 | `scrna_seq` / `log1p_normalized` | True | False | **VALIDATED** | Unsorted DLBCL1-3 + reactive LN rLN1-3 (16214 cells aligned across 32991 common Ensembl IDs; FL/tFL excluded) |
| `GSE184031_MCL_CD19DEP` | `GSE184031` | MCL | 5849 x 0 | `scrna_seq` / `excluded` | False | False | **REJECTED_WITH_REASON** | CD19-depleted PBMCs; malignant B cells absent by experimental design (TME-only mode allowed). |
