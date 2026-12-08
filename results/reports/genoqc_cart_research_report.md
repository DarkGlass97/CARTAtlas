# CARTAtlas — Integrated Multi-Phase CAR-T Target Research Report

**Project:** CARTAtlas  
**Repository:** https://github.com/DarkGlass97/CARTAtlas  
**Organism:** *Homo sapiens* (NCBI Taxonomy ID: `9606`)  
**Approved Disease Scope:** `LBCL`, `MCL`, `R/R B-ALL`  
**Research Mode:** 100% Dry-Lab Computational Research  
**Report Generated:** 2026-12-08  

> **Mandatory Scientific & Governance Disclaimers:**
> 1. RNA expression does not prove surface protein density or CAR recognition.
> 2. CARTAtlas is strictly for dry-lab research and educational use only and is not a clinical decision-support system.

---

## 1. Scope, Governance & Provenance
* **Config Schema Versions:** `target_panels.yaml` (`1.0`), `bcell_atlas_markers.yaml` (`1.0`), `disease_panels.yaml` (`1.0`), `dataset_manifest.yaml` (`1.0`).
* **Approved Disease Entities:** LBCL, MCL, R/R B-ALL (`R/R B-ALL` is strictly classified as B-cell precursor acute lymphoblastic leukemia, never a lymphoma).

### 1.1 Dataset Manifest Inclusion & Exclusion Audit
| accession_id | disease | processing_method | inclusion_status | rationale |
| --- | --- | --- | --- | --- |
| GSE182434 | LBCL | scRNA-seq (10x Genomics; FACS-sorted CD19+/CD20+ B-cell and CD19-/CD20- non-B-cell paired fractions across 8 donors) | included | Primary scRNA-seq reference cohort containing 4 DLBCL patients (3 ABC: DLBCL002, DLBCL008, DLBCL111; 1 GCB: DLBCL007; 3,353 malignant B cells and 10,004 TME T cells), 3 FL patients (excluded from LBCL analyses), and 1 Tonsil control (T2; 20 normal Plasma cells and 1,663 coarse normal B cells). Treatment status is not specified in GEO metadata, and B-cell fractions were sorted on CD19+/CD20+. |
| GSE32018 | MCL | bulk_microarray_gene_expression (GPL6480 Agilent 4x44K normalized log-ratios) | included_bulk_reference | Multi-subtype B-NHL bulk microarray cohort (127 GEO samples total: 114 B-NHL patients + 13 normal controls). Filtered strictly to 24 MCL tumors vs. 13 normal controls (7 lymph node + 6 reactive tonsil; 37 samples analyzed across 19,528 unambiguously mapped HGNC genes); tested with Welch t-test + BH FDR, never DESeq2. |
| GSE184031 | MCL | scRNA-seq (10x Genomics; CD19+ depleted methanol-fixed PBMCs; 1,496 QC-passed TME T cells) | excluded_from_malignant_bcell_quantification | Explicitly excluded from malignant B-cell target quantification because CD19+ depletion removes canonical B-cell populations and introduces severe selection bias for B-cell surface target expression; used exclusively in tme_only_mode for MCL TME T-cell immune profiling (4 Stage IV MCL patients). |
| GSE130116 | R/R B-ALL | scRNA-seq (10x Genomics; sorted CD19+ and CD19-CD45+ B-ALL fractions plus healthy CD45+ BM) | included | Paired diagnosis, remission, and relapse human B-ALL bone marrow scRNA-seq cohort (7 B-ALL patients: 5 ETV6-RUNX1, 2 Ph+; plus 4 healthy BM donors; 159,703 QC cells yielding 28,073 B-lineage and 53,697 TME T cells) enabling comparison of pre-treatment vs. relapse target expression and developmental shifts. |
| GSE132509 | R/R B-ALL | scRNA-seq (10x Genomics 3') | included | Pediatric Pre-B ALL and healthy pediatric bone marrow scRNA-seq cohort providing single-cell developmental trajectory context for early B-cell precursor states. |

### 1.2 Module Provenance Logs
| provenance_file | analysis_name | timestamp_utc | datasets |
| --- | --- | --- | --- |
| antigen_escape_provenance.json | antigen_escape_and_transcript_integrity | 2026-12-08T12:40:40.464727+00:00 | GSE130116 |
| bcell_development_atlas_provenance.json | bcell_development_reference_atlas | 2026-12-08T12:04:18.245646+00:00 | Jardine_2021_CELLxGENE, King_2021_CELLxGENE, GSE182434 |
| coexpression_provenance.json | single_cell_target_coexpression_analysis | 2026-12-08T11:18:04.116398+00:00 | GSE182434, GSE130116 |
| disease_analysis_provenance.json | disease_biology_target_analysis | 2026-12-08T12:04:32.990114+00:00 | GSE182434, GSE32018, GSE130116 |
| safety_immunology_provenance.json | normal_tissue_safety_and_tme_context | 2026-12-08T12:04:26.177918+00:00 | GSE182434, GSE184031, GSE130116 |
| target_discovery_provenance.json | target_discovery_evidence_matrix | 2026-12-08T12:04:44.593608+00:00 | — |

---

## 2. Normal Human B-Cell Development Atlas
- **Sampled Stages:** 8 of 12 canonical stages; **Compartments:** bone_marrow, secondary_lymphoid.
- **Unsampled Stages (`not_sampled_in_dataset`):** Large Pre-BII, Pre-BI, Small Pre-BII, Transitional B.
- **Surface Protein Rows Marked `unavailable_in_dataset`:** 324.

| anatomical_compartment | tissue_origin | stage | gene_symbol | donor_count | cell_count | rna_mean_expression | rna_pct_expressing | surface_protein_abundance | surface_protein_source |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| bone_marrow | bone_marrow | Pro-B | CD19 | 1 | 366 | 0.213 | 17.2 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Pro-B | CD22 | 1 | 366 | 0.269 | 20.8 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Pro-B | CD24 | 1 | 366 | 1.58 | 76.5 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Pro-B | CD37 | 1 | 366 | 2.05 | 91.5 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Pro-B | CD38 | 1 | 366 | 1.09 | 63.1 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Pro-B | CD40 | 1 | 366 | 0.0554 | 4.64 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Pro-B | CD72 | 1 | 366 | 0.241 | 19.7 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Pro-B | CD79B | 1 | 366 | 2.67 | 94.8 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Pro-B | MS4A1 | 1 | 366 | 0.0594 | 5.46 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Pro-B | ROR1 | 1 | 366 | 0.018 | 1.64 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Pro-B | TNFRSF13C | 1 | 366 | 0.141 | 12 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Immature B | CD19 | 1 | 403 | 0.532 | 36.7 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Immature B | CD22 | 1 | 403 | 0.637 | 42.2 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Immature B | CD24 | 1 | 403 | 2 | 86.4 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Immature B | CD37 | 1 | 403 | 2.9 | 96.8 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Immature B | CD38 | 1 | 403 | 1.08 | 62 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Immature B | CD40 | 1 | 403 | 0.274 | 19.4 | unavailable_in_dataset | unavailable_in_dataset |
| bone_marrow | bone_marrow | Immature B | CD72 | 1 | 403 | 1 | 59.3 | unavailable_in_dataset | unavailable_in_dataset |

_Showing 18 of 99 total rows; see full CSV table for complete records._

**Figure 4:** `results/figures/04_bcell_development_atlas.png`

---

## 3. Disease-Specific Molecular Profiles (LBCL, MCL, R/R B-ALL)
Each cohort is evaluated independently without cross-cohort pooling. `R/R B-ALL` is explicitly classified as `B-cell precursor acute lymphoblastic leukemia` (never a lymphoma), and intracellular/diagnostic markers (`CCND1`, `SOX11`, `CD5`, `BCL6`, `PAX5`) are flagged `is_cart_surface_target=False`.

**Cohorts Summarized:**
| disease | disease_category | dataset_accession | platform_type |
| --- | --- | --- | --- |
| LBCL | B-cell lymphoma | GSE182434 | scrna_seq |
| MCL | B-cell lymphoma | GSE32018 | bulk |
| R/R B-ALL | B-cell precursor acute lymphoblastic leukemia | GSE130116 | scrna_seq |

**Stratified Target & Biology Summary:**
| disease | disease_category | dataset_accession | stratum_label | gene_symbol | is_cart_surface_target | donor_count | rna_mean_expression | rna_pct_expressing |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | CD37 | True | 3 | 3.18 | 97.2 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | CD38 | True | 3 | 0.114 | 16.3 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | CD40 | True | 3 | 1.02 | 80.7 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | CD72 | True | 3 | 0.908 | 70.9 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | CD79B | True | 3 | 1.87 | 92.4 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | ROR1 | True | 3 | 0.00333 | 0.429 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | TNFRSF13C | True | 3 | 0.2 | 26.9 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | BCL2 | False | 3 | 0.434 | 51.1 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | BCL6 | False | 3 | 0.104 | 15.4 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | BLNK | False | 3 | 1.17 | 87.9 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | BTK | False | 3 | 0.631 | 69.9 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | CARD11 | False | 3 | 0.32 | 46.2 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | CD79A | False | 3 | 2.62 | 97.2 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | IRF4 | False | 3 | 0.356 | 41.7 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | MME | False | 3 | 0.0263 | 4.62 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | MYC | False | 3 | 0.379 | 36.7 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | PAX5 | False | 3 | 0.562 | 62 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | PRDM1 | False | 3 | 0.0934 | 11.3 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | SYK | False | 3 | 1.04 | 81.6 |
| LBCL | B-cell lymphoma | GSE182434 | ABC | not_specified_in_geo_metadata | malignant | CD19 | True | 3 | 0.971 | 81.8 |

_Showing 20 of 246 total rows; see full CSV table for complete records._

**Figure 5:** `results/figures/05_disease_target_profiles.png`

---

## 4. Alternative CAR-T Target Evidence Profiles
- **Composite Scoring Disabled:** `True` | **RNA Proves Surface Density:** `False` | **Clinical Recommendation:** `False`.
- **Entries with `missing_protein_evidence`:** 3 of 31 target-disease pairs.
- **Disease Restriction Enforced:** `CD24` is evaluated exclusively in `R/R B-ALL` and excluded from `LBCL` and `MCL`.

| disease | target_symbol | target_role | dim01_mean_expression | dim01_pct_expressing | dim04_inter_donor_cv | dim05_protein_status | dim06_tissue_audit_status | dim08_evidence_tier |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LBCL | CD19 | surface_reference | 0.988 | 81.1 | 0.247 | available | loaded | clinically_approved_reference |
| LBCL | MS4A1 | surface_reference | 2.41 | 96.1 | 0.127 | available | loaded | clinical_trial_evidence |
| LBCL | CD22 | surface_reference | 0.583 | 56.1 | 0.504 | available | loaded | clinical_trial_evidence |
| LBCL | CD79B | surface_candidate | 2.24 | 94.9 | 0.287 | available | loaded | clinical_trial_evidence |
| LBCL | CD37 | surface_candidate | 2.57 | 95.9 | 0.346 | available | loaded | clinical_trial_evidence |
| LBCL | TNFRSF13C | surface_candidate | 0.283 | 34.5 | 0.581 | available | loaded | clinical_trial_evidence |
| LBCL | CD72 | surface_candidate | 0.715 | 59.3 | 0.576 | available | loaded | preclinical_evidence |
| LBCL | ROR1 | surface_candidate | 0.00222 | 0.275 | 1.3 | missing_protein_evidence | loaded | clinical_trial_evidence |
| LBCL | CD40 | surface_candidate | 1.09 | 82.2 | 0.257 | available | loaded | preclinical_evidence |
| LBCL | CD38 | surface_candidate | 0.182 | 24.4 | 0.585 | available | loaded | clinical_trial_evidence |
| MCL | CD19 | surface_reference | 4.07 | — | 0.266 | available | loaded | clinically_approved_reference |
| MCL | MS4A1 | surface_reference | 6.35 | — | 0.173 | available | loaded | clinical_trial_evidence |
| MCL | CD22 | surface_reference | 3.05 | — | 0.16 | available | loaded | clinical_trial_evidence |
| MCL | CD79B | surface_candidate | 4.61 | — | 0.0931 | available | loaded | clinical_trial_evidence |
| MCL | CD37 | surface_candidate | 3.49 | — | 0.097 | available | loaded | clinical_trial_evidence |
| MCL | TNFRSF13C | surface_candidate | 3.19 | — | 0.147 | available | loaded | clinical_trial_evidence |
| MCL | CD72 | surface_candidate | 5.11 | — | 0.132 | available | loaded | preclinical_evidence |
| MCL | ROR1 | surface_candidate | 0.845 | — | 1.53 | missing_protein_evidence | loaded | clinical_trial_evidence |
| MCL | CD40 | surface_candidate | 2.55 | — | 0.135 | available | loaded | preclinical_evidence |
| MCL | CD38 | surface_candidate | 1.95 | — | 0.427 | available | loaded | clinical_trial_evidence |
| R/R B-ALL | CD19 | surface_reference | 0.434 | 31.2 | 0.309 | available | loaded | clinically_approved_reference |
| R/R B-ALL | MS4A1 | surface_reference | 0.56 | 25.6 | 0.51 | available | loaded | clinical_trial_evidence |

_Showing 22 of 31 total rows; see full CSV table for complete records._

**Figure 6:** `results/figures/06_target_discovery_matrix.png`

---

## 5. Single-Cell Co-Expression & Combination Analysis
Single-cell co-expression quantifies donor-level RNA combination fractions (`A+B+`, `A+B-`, `A-B+`, `A-B-`, union coverage, and simulated single-antigen loss). RNA co-expression does not prove surface protein co-expression or dual-target CAR superiority.

| disease | stratum_label | combination_label | expr_threshold | donor_count | all_positive_pct_mean | all_negative_pct_mean | union_coverage_pct_mean | residual_coverage_if_cd19_lost_pct_mean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LBCL | ABC | not_specified_in_geo_metadata | CD19 + CD22 | 0 | 3 | 53.3 | 11.4 | 88.6 | 60.1 |
| LBCL | ABC | not_specified_in_geo_metadata | CD19 + CD37 | 0 | 3 | 80.9 | 1.86 | 98.1 | 97.2 |
| LBCL | ABC | not_specified_in_geo_metadata | CD19 + CD79B | 0 | 3 | 79.3 | 5.12 | 94.9 | 92.4 |
| LBCL | ABC | not_specified_in_geo_metadata | CD37 + CD72 | 0 | 3 | 70.2 | 2.16 | 97.8 | — |
| LBCL | ABC | not_specified_in_geo_metadata | CD79B + TNFRSF13C | 0 | 3 | 25.9 | 6.68 | 93.3 | — |
| LBCL | GCB | not_specified_in_geo_metadata | CD19 + CD22 | 0 | 1 | 46.6 | 13.9 | 86.1 | 52.2 |
| LBCL | GCB | not_specified_in_geo_metadata | CD19 + CD37 | 0 | 1 | 79.7 | 4.59 | 95.4 | 94.7 |
| LBCL | GCB | not_specified_in_geo_metadata | CD19 + CD79B | 0 | 1 | 78.4 | 0.484 | 99.5 | 97.5 |
| LBCL | GCB | not_specified_in_geo_metadata | CD37 + CD72 | 0 | 1 | 47.2 | 4.84 | 95.2 | — |
| LBCL | GCB | not_specified_in_geo_metadata | CD79B + TNFRSF13C | 0 | 1 | 41.1 | 1.57 | 98.4 | — |
| R/R B-ALL | ETV6-RUNX1_B-ALL | diagnosis | CD19 + CD22 | 0 | 5 | 12.8 | 49.8 | 50.2 | 25.8 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | diagnosis | CD19 + CD24 | 0 | 5 | 29.1 | 29.4 | 70.6 | 62.4 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | diagnosis | CD19 + CD37 | 0 | 5 | 24.3 | 26.7 | 73.3 | 60.3 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | diagnosis | CD19 + CD72 | 0 | 5 | 11.6 | 52.9 | 47.1 | 21.3 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | diagnosis | CD19 + CD79B | 0 | 5 | 30.9 | 20.8 | 79.2 | 72.7 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | relapse | CD19 + CD22 | 0 | 5 | 13.5 | 54 | 46 | 28.2 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | relapse | CD19 + CD24 | 0 | 5 | 21.1 | 38.2 | 61.8 | 51.6 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | relapse | CD19 + CD37 | 0 | 5 | 20.1 | 29.4 | 70.6 | 59.3 |

_Showing 18 of 30 total rows; see full CSV table for complete records._

**Figure 7:** `results/figures/07_target_coexpression_combinations.png`

---

## 6. Antigen Escape & Transcript Integrity
**6.1 Transcript & CDS Integrity (Evidentiary Tiers Separated):**
| target_symbol | transcript_id | sequence_length_bp | cds_valid_orf | frameshift_detected | premature_stop_codon_detected | delta_aa | evidence_classification |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | NM_001770.6_CDS | 1671 | True | False | False | 0 | canonical_reference |
| MS4A1 | NM_152866.3_CDS | 894 | True | False | False | 0 | canonical_reference |
| CD22 | NM_001771.4_CDS | 2544 | True | False | False | 0 | canonical_reference |
| CD79B | NM_000626.4_CDS | 690 | True | False | False | 0 | canonical_reference |
| CD37 | NM_001774.3_CDS | 846 | True | False | False | 0 | canonical_reference |
| TNFRSF13C | NM_052945.4_CDS | 555 | True | False | False | 0 | canonical_reference |
| CD72 | NM_001782.3_CDS | 1080 | True | False | False | 0 | canonical_reference |
| ROR1 | NM_005012.4_CDS | 2814 | True | False | False | 0 | canonical_reference |
| CD40 | NM_001250.6_CDS | 834 | True | False | False | 0 | canonical_reference |
| CD38 | NM_001775.4_CDS | 903 | True | False | False | 0 | canonical_reference |
| CD24 | NM_001359084.1_CDS | 243 | True | False | False | 0 | canonical_reference |

**6.2 Pre-Treatment vs. Relapse Shifts & B-Cell Lineage Plasticity:**
| disease | gene_symbol | gene_group | pre_donor_mean | relapse_donor_mean | delta_mean | fdr_bh | shift_direction | lineage_plasticity_flag |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| R/R B-ALL | CD19 | primary_reference | 0.577 | 0.472 | -0.106 | 0.755 | stable_or_minimal_change | not_detected |
| R/R B-ALL | MS4A1 | primary_reference | 0.317 | 0.43 | 0.113 | 0.755 | stable_or_minimal_change | not_detected |
| R/R B-ALL | CD22 | primary_reference | 0.354 | 0.412 | 0.0582 | 0.755 | stable_or_minimal_change | not_detected |
| R/R B-ALL | CD79B | alternative_surface_candidate | 1.52 | 1.35 | -0.169 | 0.787 | stable_or_minimal_change | not_detected |
| R/R B-ALL | CD37 | alternative_surface_candidate | 1.11 | 1.17 | 0.0654 | 0.828 | stable_or_minimal_change | not_detected |
| R/R B-ALL | TNFRSF13C | alternative_surface_candidate | 0.213 | 0.271 | 0.0575 | 0.755 | stable_or_minimal_change | not_detected |
| R/R B-ALL | CD72 | alternative_surface_candidate | 0.297 | 0.247 | -0.0497 | 0.755 | stable_or_minimal_change | not_detected |
| R/R B-ALL | ROR1 | alternative_surface_candidate | 0.00169 | 0.00215 | 0.000461 | 0.828 | stable_or_minimal_change | not_detected |
| R/R B-ALL | CD40 | alternative_surface_candidate | 0.116 | 0.148 | 0.0322 | 0.755 | stable_or_minimal_change | not_detected |
| R/R B-ALL | CD38 | alternative_surface_candidate | 0.256 | 0.27 | 0.0135 | 0.895 | stable_or_minimal_change | not_detected |
| R/R B-ALL | CD24 | alternative_surface_candidate | 1.36 | 1 | -0.359 | 0.755 | stable_or_minimal_change | not_detected |
| R/R B-ALL | PAX5 | bcell_identity_regulator | 0.387 | 0.309 | -0.0781 | 0.755 | stable_or_minimal_change | not_detected |
| R/R B-ALL | EBF1 | bcell_identity_regulator | 0.74 | 0.5 | -0.24 | 0.755 | stable_or_minimal_change | not_detected |
| R/R B-ALL | TCF3 | bcell_identity_regulator | 0.412 | 0.373 | -0.0394 | 0.755 | stable_or_minimal_change | not_detected |
| R/R B-ALL | IKZF1 | bcell_identity_regulator | 0.863 | 0.806 | -0.057 | 0.755 | stable_or_minimal_change | not_detected |

**6.3 Predicted In Silico Variant Impact (AlphaMissense & AlphaGenome AVI):**
All scores below are classified strictly as `predicted_in_silico_variant_impact` (separate from `experimentally_demonstrated_escape`). Mandatory caveat: `in_silico_missense_or_avi_prediction_does_not_prove_car_epitope_loss`.

| target_symbol | uniprot_id | total_scored_variants | frac_likely_pathogenic | median_am_score | p90_am_score | extracellular_frac_likely_pathogenic | genomic_interval_hg38 | avi_status | avi_variants_scored | avi_splice_max_phred | avi_regulatory_max_phred | avi_top_modality | avi_top_variant | evidence_classification |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | P15391 | 10564 | 0.309 | 0.36 | 0.872 | 0.301 | chr16:28931965-28939342 | scored | 3e+03 | 42.5 | 51.9 | PROTEIN_TERMINATION | chr16:28932088:G>T | predicted_in_silico_variant_impact |
| MS4A1 | P11836 | 5643 | 0.262 | 0.276 | 0.835 | 0.126 | chr11:60455752-60470752 | scored | 3e+03 | 44.2 | 51.8 | Splicing | chr11:60455946:G>T | predicted_in_silico_variant_impact |
| CD22 | P20273 | 16093 | 0.272 | 0.274 | 0.884 | 0.298 | chr19:35319261-35347361 | scored | 3e+03 | 33 | 24.6 | Splicing | chr19:35332075:G>T | predicted_in_silico_variant_impact |
| CD79B | P40259 | 4351 | 0.468 | 0.497 | 0.983 | 0.364 | chr17:63928738-63932629 | scored | 3e+03 | 50.1 | 24 | Splicing | chr17:63931335:C>G | predicted_in_silico_variant_impact |
| CD37 | P11049 | 5339 | 0.424 | 0.432 | 0.956 | 0.271 | chr19:49335171-49343335 | scored | 3e+03 | 45.8 | 25 | PROTEIN_TERMINATION | chr19:49335579:C>A | predicted_in_silico_variant_impact |
| TNFRSF13C | Q96RJ3 | 3496 | 0.296 | 0.326 | 0.942 | 0.237 | chr22:41922032-41926806 | scored | 3e+03 | 42.5 | 36.5 | AlphaMissense | chr22:41926223:G>C | predicted_in_silico_variant_impact |
| CD72 | P21854 | 6821 | 0.238 | 0.265 | 0.846 | 0.236 | chr9:35609965-35646810 | scored | 3e+03 | 46.7 | 26.4 | PROTEIN_TERMINATION | chr9:35618086:C>A | predicted_in_silico_variant_impact |
| ROR1 | Q01973 | 17803 | 0.569 | 0.686 | 0.997 | 0.62 | chr1:63773987-64181625 | scored | 3e+03 | 47.6 | 25.1 | PROTEIN_TERMINATION | chr1:64009328:G>T | predicted_in_silico_variant_impact |
| CD40 | P25942 | 5263 | 0.305 | 0.287 | 0.937 | 0.334 | chr20:46118240-46130378 | scored | 3e+03 | 66.2 | 43 | PROTEIN_TERMINATION | chr20:46121898:G>T | predicted_in_silico_variant_impact |
| CD38 | P28907 | 5700 | 0.339 | 0.342 | 0.918 | 0.38 | chr4:15778275-15853232 | scored | 3e+03 | 43.3 | 33.6 | Splicing | chr4:15816640:G>T | predicted_in_silico_variant_impact |
| CD24 | P25063 | 1520 | 0.377 | 0.408 | 0.898 | 0.0431 | chr6:106969831-106975802 | scored | 3e+03 | 36.5 | 21.1 | PROTEIN_TERMINATION | chr6:106971713:G>T | predicted_in_silico_variant_impact |
- **AlphaGenome Atlas Links (Primary Focus):** [CD19 locus (chr16:28931965-28939342)](https://deepmind.google.com/science/alphagenome/atlas?q=chr16:28931965-28939342&m=locus) | [CD19 top AVI (chr16:28932088:G>T)](https://deepmind.google.com/science/alphagenome/atlas?q=chr16:28932088:G>T&m=variant) | [CD22 locus (chr19:35319261-35347361)](https://deepmind.google.com/science/alphagenome/atlas?q=chr19:35319261-35347361&m=locus) | [CD22 top AVI (chr19:35332075:G>T)](https://deepmind.google.com/science/alphagenome/atlas?q=chr19:35332075:G>T&m=variant) | [MS4A1 locus (chr11:60455752-60470752)](https://deepmind.google.com/science/alphagenome/atlas?q=chr11:60455752-60470752&m=locus) | [MS4A1 top AVI (chr11:60455946:G>T)](https://deepmind.google.com/science/alphagenome/atlas?q=chr11:60455946:G>T&m=variant)

**Figure 8:** `results/figures/08_antigen_escape_analysis.png`

---

## 7. Normal Tissue Safety, TME & CAR-T Engineering Context
**7.1 Normal Tissue Safety Profile (`tissue_not_sampled` tissues: 1; `missing_protein_evidence` rows: 54):**
| target_symbol | tissue | gtex_rna_status | gtex_rna_tpm | hpa_protein_status | hpa_protein_level | non_bcell_liability_flag |
| --- | --- | --- | --- | --- | --- | --- |
| CD19 | brain_cortex | measured | 0.112 | measured | not detected | False |
| CD19 | heart_left_ventricle | measured | 0.0366 | measured | not detected | False |
| CD19 | lung | measured | 1.42 | measured | not detected | False |
| CD19 | liver | measured | 0.332 | measured | not detected | False |
| CD19 | kidney_cortex | measured | 0.401 | measured | not detected | False |
| CD19 | pancreas | measured | 0.0408 | measured | not detected | False |
| CD19 | colon_transverse | measured | 1.96 | measured | low | False |
| CD19 | whole_blood | measured | 8.69 | missing_protein_evidence | missing_protein_evidence | False |
| CD19 | bone_marrow | measured | 5.9 | measured | medium | False |
| CD19 | spleen | measured | 183 | measured | high | False |
| CD19 | lymph_node | measured | 67.2 | measured | high | False |
| CD19 | granulocytes_neutrophils | measured | 1.3 | missing_protein_evidence | missing_protein_evidence | False |
| CD19 | activated_t_cells | measured | 0.332 | missing_protein_evidence | missing_protein_evidence | False |
| CD19 | vascular_endothelium | measured | 0.7 | missing_protein_evidence | missing_protein_evidence | False |
| MS4A1 | brain_cortex | measured | 0.0479 | measured | not detected | False |
| MS4A1 | heart_left_ventricle | measured | 0.0511 | measured | not detected | False |
| MS4A1 | lung | measured | 3.65 | measured | not detected | False |
| MS4A1 | liver | measured | 0.632 | measured | not detected | False |

_Showing 18 of 154 total rows; see full CSV table for complete records._

**7.2 Donor-Stratified TME Immune Signatures:**
| disease | dataset_accession | tme_only_mode | stratum_label | signature_name | donor_count | signature_mean | evidence_tier |
| --- | --- | --- | --- | --- | --- | --- | --- |
| LBCL | GSE182434 | False | ABC | not_specified_in_geo_metadata | t_cell_activation_cytotoxicity | 3 | 1.08 | computational_observation |
| LBCL | GSE182434 | False | ABC | not_specified_in_geo_metadata | t_cell_exhaustion_checkpoints | 3 | 0.536 | computational_observation |
| LBCL | GSE182434 | False | ABC | not_specified_in_geo_metadata | t_cell_memory_persistence | 3 | 0.932 | computational_observation |
| LBCL | GSE182434 | False | ABC | not_specified_in_geo_metadata | immunosuppressive_tme | 3 | 0.131 | computational_observation |
| LBCL | GSE182434 | False | GCB | not_specified_in_geo_metadata | t_cell_activation_cytotoxicity | 1 | 1.1 | computational_observation |
| LBCL | GSE182434 | False | GCB | not_specified_in_geo_metadata | t_cell_exhaustion_checkpoints | 1 | 0.688 | computational_observation |
| LBCL | GSE182434 | False | GCB | not_specified_in_geo_metadata | t_cell_memory_persistence | 1 | 0.889 | computational_observation |
| LBCL | GSE182434 | False | GCB | not_specified_in_geo_metadata | immunosuppressive_tme | 1 | 0.153 | computational_observation |
| MCL | GSE184031 | True | Stage_IV_MCL | not_specified_in_geo_metadata | t_cell_activation_cytotoxicity | 4 | 0.766 | computational_observation |
| MCL | GSE184031 | True | Stage_IV_MCL | not_specified_in_geo_metadata | t_cell_exhaustion_checkpoints | 4 | 0.153 | computational_observation |
| MCL | GSE184031 | True | Stage_IV_MCL | not_specified_in_geo_metadata | t_cell_memory_persistence | 4 | 0.582 | computational_observation |
| MCL | GSE184031 | True | Stage_IV_MCL | not_specified_in_geo_metadata | immunosuppressive_tme | 4 | 0.29 | computational_observation |

_Showing 12 of 36 total rows; see full CSV table for complete records._

**7.3 CAR-T Engineering Context (Evidence Tiers Separated):**
| strategy_name | evidence_tier | patient_specific_recommendation | simulates_clinical_efficacy | rationale_summary |
| --- | --- | --- | --- | --- |
| dual_target_tandem_or_bicistronic | clinical_evidence | False | False | CD19+CD22; CD19+MS4A1; CD19+CD79B | Phase 1/2 clinical trials have evaluated CD19/CD22 and CD19/CD20 tandem/bicistronic CAR-Ts in R/R B-ALL and LBCL to mitigate single-antigen loss. |
| multi_target_sequential_or_pooled | computational_observation | False | False | CD19+CD22+CD72; CD19+ROR1+CD79B | Single-cell RNA union-coverage profiling suggests expanded theoretical tumor coverage, though serial vs. tandem vs. pooled CAR kinetics remain unvalidated by RNA alone. |
| logic_gated_and_or_not_car | preclinical_evidence | False | False | CD19 OR CD22; ROR1/CD24 with normal-tissue NOT-gate | Preclinical synNotch / iCAR logic-gating frameworks aim to restrict activation to malignant antigen combinations and spare off-tumor normal tissues (e.g., CD24/ROR1). |
| armored_car_t | mechanistic_hypothesis | False | False | IL-12/IL-18-armored or checkpoint-switch CAR-T | Mechanistic hypothesis that cytokine armoring or PD-1/TGF-beta dominant-negative receptors may counteract TME exhaustion/immunosuppression observed in lymphoma cohorts. |

**Figure 9:** `results/figures/09_safety_and_tme_context.png`

---

## 8. Consolidated Evidence Gaps & Reproducibility Appendix
- **Report Generation Mode:** `strict=True` | **Missing Required Artifacts:** None
- **Atlas Unsampled Stages (`not_sampled_in_dataset`):** ['Large Pre-BII', 'Pre-BI', 'Small Pre-BII', 'Transitional B']
- **Atlas Rows Missing Surface Protein:** 324
- **Target Discovery Rows Missing Protein Evidence:** 3
- **Safety Rows Missing HPA Protein Evidence:** 54 | **Unsampled Normal Tissues:** ['activated_t_cells']
- **Runtime Python:** `3.11.18` | **Tables Directory:** `results/tables` | **Figures Directory:** `results/figures`

### Reproducibility Commands
```bash
# Run deterministic offline test suite across Phases 1-8
conda run -n bioinfo python -m unittest discover -s tests -v

# Phase 1: Reference sequence acquisition (NCBI RefSeq MANE Select: primary=3 or all_surface=11)
conda run -n bioinfo python src/fetch_ncbi_data.py --panel all_surface
conda run -n bioinfo python src/genoqc.py --panel all_surface
conda run -n bioinfo python src/visualize.py --panel all_surface

# Phase 2: Normal human B-cell development reference atlas
conda run -n bioinfo python src/development_atlas.py --h5ad <atlas.h5ad> --generate-figure

# Phase 3: Disease-stratified analyses (LBCL, MCL, R/R B-ALL)
conda run -n bioinfo python src/disease_analysis.py --disease LBCL --h5ad <lbcl.h5ad> --dataset-accession GSE182434 --generate-figure

# Phase 4: 10-dimension non-composite CAR-T target discovery matrix
conda run -n bioinfo python src/target_discovery.py --generate-figure

# Phase 5: Single-cell co-expression & combination profiling
conda run -n bioinfo python src/coexpression.py --disease LBCL --h5ad <lbcl.h5ad> --dataset-accession GSE182434 --generate-figure

# Phase 6: Antigen escape, transcript integrity, AlphaMissense & AlphaGenome AVI, and relapse shifts
conda run -n bioinfo python src/antigen_escape.py --transcript-qc-csv results/tables/antigen_escape_transcript_qc.csv --disease "R/R B-ALL" --h5ad <ball.h5ad> --dataset-accession GSE130116 --alphamissense-csv data/raw/reference/alphamissense_surface_targets.csv --alphagenome-avi-csv data/raw/reference/alphagenome_avi_surface_targets.csv --generate-figure

# Phase 7: Normal tissue safety & TME / CAR-T context
conda run -n bioinfo python src/safety_immunology.py --disease MCL --h5ad <mcl_tme.h5ad> --dataset-accession GSE184031 --tme-only --generate-figure

# Phase 8: Integrated multi-phase scientific report
conda run -n bioinfo python src/generate_report.py --mode integrated
```
