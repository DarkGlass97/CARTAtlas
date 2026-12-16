# CARTAtlas — Validated Three-Target Scientific Report (`CD19`, `MS4A1` [CD20], `CD22`)

**Project:** CARTAtlas  
**Repository:** https://github.com/DarkGlass97/CARTAtlas  
**Report Date:** 2026-12-16  
**Git Commit:** `61128989655893459f7bef10ecd1bd8f6eaee3af` | **Python:** `3.11.18` | **R/limma Environment:** `not_installed_python_smyth_ebayes_used`

> **Mandatory Scientific & Epistemic Disclaimers:**  
> 1. CARTAtlas is strictly for dry-lab research and educational use only and is not a clinical decision-support system.  
> 2. RNA expression does not prove surface protein density or CAR recognition.  
> 3. Single-cell RNA co-detection does **not** prove surface protein co-expression or clinical superiority of dual-target CAR-T constructs.  
> 4. Computational variant predictions (`AlphaMissense`, `AlphaGenome AVI`) reflect theoretically enumerated substitutions/SNVs (`predicted_structural_or_regulatory_impact`), **not** observed patient tumour variants or experimentally demonstrated antigen escape.

---

## Abstract

CARTAtlas is a 100% dry-lab *Homo sapiens* (`tax_id: 9606`, `GRCh38`) computational atlas evaluating the three canonical CAR-T surface targets—`CD19`, `MS4A1` (`CD20`), and `CD22`—across Large B-Cell Lymphoma (`LBCL`), Mantle Cell Lymphoma (`MCL`), and Relapsed/Refractory B-Cell Precursor Acute Lymphoblastic Leukemia (`R/R B-ALL`), alongside normal human B-cell development and off-tumour tissue safety references. Across primary analyses, CARTAtlas integrates **`31,426` independent primary single cells** (`28,073` `GSE130116` B-ALL B-lineage cells + `3,353` `GSE182434` DLBCL malignant B cells) and **`52` independent primary donors/bulk samples** (`4` LBCL, `11` B-ALL/healthy BM, `37` `GSE32018` MCL/control bulk microarrays), complemented by Stage 4 cohorts totaling **`280,874` single cells** across all active tables (including `25,042` overlapping `GSE153358` cells). Normal B-cell references span `3,507` `Jardine 2021` fetal BM B-lineage cells (RNA + CITE-seq ADT) and `25,728` `King 2021` tonsil B cells (RNA only) in `results/phase9c_normal_bcell_atlas/`. All `3` MANE Select mRNA/CDS pairs pass `100%` `EXACT_MATCH` sequence QC, accompanied by `32,300` theoretically enumerated `AlphaMissense` substitutions and `9,000` `AlphaGenome AVI` SNVs.

## Background

CAR-T cell therapy has transformed outcomes in relapsed/refractory B-cell malignancies, yet target antigen heterogeneity, lineage-restricted normal B-cell aplasia, and post-treatment antigen modulation motivate systematic cross-disease comparison (`docs/release/stage2_clinical_evidence_table.csv`):

- **LBCL / DLBCL:** `CD19`-directed CAR-T products (`axi-cel`, `tisa-cel`, `liso-cel`; e.g., Neelapu et al. *NEJM* 2017 `PMID: 29226797`, Abramson et al. *Lancet* 2020 `PMID: 32888407`) are FDA-approved; `MS4A1` (`CD20`, e.g., tandem `CD20-CD19` CAR-T, Tong et al. *Blood* 2020 `PMID: 32556247`, `NCT03097770`) and `CD22` (Frank et al. *Lancet* 2024 `PMID: 38996463`, `NCT06340737`) have clinical trial evidence.
- **MCL:** `CD19`-directed `brexu-cel` (`ZUMA-2`, Wang et al. *NEJM* 2020 `PMID: 32242358`) and `liso-cel` are FDA-approved; `MS4A1` (`CD20`) has tandem `CD19/CD20` B-NHL evidence (`PMID: 32556247`, `NCT03097770`); `CD22` trial activity includes `NCT06340737`.
- **R/R B-ALL:** `CD19`-directed `tisa-cel` (`ELIANA`, Maude et al. *NEJM* 2018 `PMID: 29385370`), `brexu-cel`, and `obe-cel` (`FELIX`, Roddie et al. *NEJM* 2024 `PMID: 39602653`) are FDA-approved; `CD22` CAR-T is clinically active (`Shah et al. J Clin Oncol 2020 PMID: 32286905`, `NCT06559189`); `MS4A1` (`CD20`) is investigational in tandem constructs (`NCT03097770`).

---

## 1. Research scope and governance

- **Strict Organism & Genome Scope:** *Homo sapiens* (`tax_id: 9606`), reference genome build `GRCh38`.
- **Strict Analytical Target Panel:** `CD19` (Gene ID `930`, UniProt `P15391`), `MS4A1` / CD20 (Gene ID `931`, UniProt `P11836`), and `CD22` (Gene ID `933`, UniProt `P20273`) **only**. All former alternative targets and intracellular/lineage-marker panels were retired in Phase 1 and are blocked by fail-fast validation (`src/panels.py`, `src/validation.py`).
- **Approved B-Cell Malignancy Scope:** Large B-Cell Lymphoma (`LBCL`), Mantle Cell Lymphoma (`MCL`), and Relapsed/Refractory B-Cell Precursor Acute Lymphoblastic Leukemia (`R/R B-ALL`).
- **Evidence Governance:** RNA transcript detection (`counts > 0`), measured CITE-seq surface protein (`Jardine_2021` `CD19`, `CD20`/`MS4A1`, `CD22` ADT present; absent in `King_2021` and primary disease cohorts `GSE182434`/`GSE32018`/`GSE130116`), HPA v26.0 protein IHC, observed transcript variation, *in silico* variant predictions, and experimentally demonstrated escape (requires verifiable citation) are strictly separated in code, tables, figures, and this report.

---

## 2. Reference sequence QC

Curated NCBI RefSeq **MANE Select** mRNA and CDS records for `CD19`, `MS4A1`, and `CD22` pass 100.0% valid `A/T/G/C` nucleotide completeness, canonical `ATG` start codons, multiples-of-3 CDS frame, terminal stop codons, zero internal stop codons, and 100% (`EXACT_MATCH`) amino acid identity vs. RefSeq `NP_` sequences (`src/genoqc.py`, `src/antigen_escape.py`).

| gene_symbol | target_antigen | accession_version | sequence_type | transcript_status | protein_accession_version | protein_comparison_status | sequence_length_bp | GC_percentage | valid_nucleotide_percentage | cds_valid_orf | translated_protein_length_aa |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | CD19 | NM_001770.6 | mRNA | MANE Select | NP_001761.3 | EXACT_MATCH | 1918 | 59.54 | 100 | — | — |
| MS4A1 | CD20 | NM_152866.3 | mRNA | MANE Select | NP_690605.1 | EXACT_MATCH | 3556 | 37.8 | 100 | — | — |
| CD22 | CD22 | NM_001771.4 | mRNA | MANE Select | NP_001762.2 | EXACT_MATCH | 3274 | 55.13 | 100 | — | — |
| CD19 | CD19 | NM_001770.6_CDS | CDS | MANE Select | NP_001761.3 | EXACT_MATCH | 1671 | 60.98 | 100 | True | 556 |
| MS4A1 | CD20 | NM_152866.3_CDS | CDS | MANE Select | NP_690605.1 | EXACT_MATCH | 894 | 42.06 | 100 | True | 297 |
| CD22 | CD22 | NM_001771.4_CDS | CDS | MANE Select | NP_001762.2 | EXACT_MATCH | 2544 | 54.52 | 100 | True | 847 |

- ![Figure 1: Sequence Length Comparison](../figures/phase8_01_sequence_length_comparison.png)
- ![Figure 2: GC Percentage Comparison](../figures/phase8_02_gc_percentage_comparison.png)
- ![Figure 3: Nucleotide Base Composition QC](../figures/phase8_03_nucleotide_composition_qc.png)

---

## 3. Source dataset and preprocessing methodology

Every primary cohort and normal developmental/safety reference is registered in `config/dataset_manifest.yaml` with accession verification, sorting/enrichment metadata, inclusion status, and SHA-256 verification. Accession-specific preprocessing adapters (`src/preprocessing/scrna_adapters.py`, `src/preprocessing/microarray_adapter.py`, `src/preprocessing/stage4_complementary_adapters.py`) preserve unmodified raw count matrices separately from normalized layers, preserve GEO log2 ratios for Agilent microarrays, and enforce `GSE184031` exclusion from malignant B-cell quantification (`CD19`-depleted TME-only cohort).

| accession_id | disease | inclusion_status | sample_count | cell_count | sorting_enrichment_protocol | processing_method |
| --- | --- | --- | --- | --- | --- | --- |
| GSE182434 | LBCL | included | 16 | 2.842e+04 | FACS-sorted paired CD19+/CD20+ B-cell (*B) and CD19-/CD20- non-B-cell (*NB) fractions across 8 donors (16 samples total) on 10x Genomics scRNA-seq (GPL20301 / GPL24676). | scRNA-seq (10x Genomics; FACS-sorted CD19+/CD20+ B-cell and CD19-/CD20- non-B-cell paired fractions across 8 donors) |
| GSE32018 | MCL | included | 127 | — | Unsorted bulk RNA from freshly frozen lymph nodes and reactive tonsils profiled on Agilent-014850 Whole Human Genome Microarray 4x44K (GPL6480). | bulk_microarray_gene_expression (GPL6480 Agilent 4x44K normalized log-ratios) |
| GSE184031 | MCL | excluded | 4 | 5849 | CD19-depleted PBMCs fixed in methanol at -80C, rehydrated, and profiled with 10x Genomics Single Cell 3' v3. | scRNA-seq (10x Genomics; CD19+ depleted methanol-fixed PBMCs; 1,496 QC-passed TME T cells) |
| GSE130116 | R/R B-ALL | included | 24 | 1.597e+05 | Sony SY3200 FACS sorting with FITC anti-CD45, APC anti-CD19, PE anti-CD10, and DAPI; 10x Genomics Single Cell 3' v2. | scRNA-seq (10x Genomics 3' v2; 1:5 CD19+ : CD19-CD45+ B-ALL fractions plus healthy CD45+ BM) |
| GSE132509 | R/R B-ALL | reference_only | 11 | 3.892e+04 | Unsorted Ficoll-enriched bone marrow mononuclear cells (ETV6-RUNX1 x4, HHD x2, Pre-T x2 [excluded], healthy pediatric PBMMCs x3) on 10x Genomics 3' scRNA-seq. | scRNA-seq (10x Genomics 3'; sparse raw UMI counts reconstructed separately for B-ALL diagnosis vs healthy PBMMC) |

> **Retained Active Cell Counts vs. Raw GEO Cohort Totals:** `GSE182434` retains `3,353` malignant B cells (plus `20` Tonsil `T2` Plasma Cells in Phase 6) out of `28,416` raw cells; `GSE130116` retains `28,073` B-lineage cells (`18,881` in Phase 4 paired Diagnosis+Relapse pseudobulk) out of `159,703` raw cells; `GSE132509` retains `33,236` analyzed cells (`26,339` diagnosis B-ALL + `6,897` healthy pediatric `PBMMC`, with `5,686` `PRE-T` cells excluded from the `38,922` raw total). See `docs/release/COUNT_RECONCILIATION.md` for full reconciliation.

---

## 4. B-cell developmental expression

Normal human B-cell expression is strictly stratified by `(source_dataset, tissue_origin, age_group, sorting_fraction, stage, donor_id)` without pooling fetal bone marrow (`Jardine_2021_Fetal_BM`) with pediatric tonsil (`King_2021_Tonsil`) or single-donor adult FACS tonsil control (`GSE182434_Tonsil_T2`, `n=20` Plasma Cells). **Zero-loss developmental reference:** `results/phase9c_normal_bcell_atlas/` preserves all `3,507` `Jardine_2021_Fetal_BM` B-lineage cells and `25,728` `King_2021_Tonsil` cells (`29,235` combined). The Phase 6 canonical 12-stage projection below (`phase6_bcell_development_rna_summary.csv` and Figure 4) uses `unknown_stage_policy="exclude"`, which retains `1,018` Jardine cells, `24,940` King cells, and `20` `GSE182434_Tonsil_T2` Plasma Cells while dropping `2,489` Jardine (`Pre-Pro-B`, `Pre-B (unsplit)`) and `788` King (`Pre-GC`, `Pre-PB`) cells. Four canonical stages (`Large Pre-BII, Pre-BI, Small Pre-BII, Transitional B`) remain `not_sampled_in_dataset`. Single-donor and pooled-donor strata (`Jardine_2021_Fetal_BM`, `King_2021` 5-year and 9-year strata, `GSE182434_Tonsil_T2`) are explicitly labeled `single_donor_or_pooled_descriptive_only` (`population_level_estimate_permitted = False`). Measured CITE-seq ADT protein channels for `CD19`, `CD20` (`MS4A1`), and `CD22` are preserved in `Jardine_2021_Fetal_BM` (`measured_protein_available = True`, `surface_protein_source = cite_seq_adt`), whereas `King_2021_Tonsil` and `GSE182434_Tonsil_T2` lack ADT (`unavailable_in_dataset` / `not_measured_in_dataset`).

| source_dataset | tissue_origin | age_group | stage | gene_symbol | donor_count | statistical_estimate_scope | population_level_estimate_permitted | total_cells | donor_level_detection_fraction_mean | rna_mean_expression |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Jardine_2021_Fetal_BM | bone_marrow | fifth LMP month stage | Pro-B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 366 | 0.1721 | 0.3833 |
| Jardine_2021_Fetal_BM | bone_marrow | fifth LMP month stage | Pro-B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 366 | 0.2077 | 0.4956 |
| Jardine_2021_Fetal_BM | bone_marrow | fifth LMP month stage | Pro-B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 366 | 0.05464 | 0.05267 |
| Jardine_2021_Fetal_BM | bone_marrow | fifth LMP month stage | Immature B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 403 | 0.3672 | 0.9965 |
| Jardine_2021_Fetal_BM | bone_marrow | fifth LMP month stage | Immature B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 403 | 0.4218 | 1.219 |
| Jardine_2021_Fetal_BM | bone_marrow | fifth LMP month stage | Immature B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 403 | 0.7494 | 2.143 |
| Jardine_2021_Fetal_BM | bone_marrow | fifth LMP month stage | Mature Naive B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 249 | 0.4177 | 0.9758 |
| Jardine_2021_Fetal_BM | bone_marrow | fifth LMP month stage | Mature Naive B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 249 | 0.502 | 1.322 |
| Jardine_2021_Fetal_BM | bone_marrow | fifth LMP month stage | Mature Naive B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 249 | 0.9839 | 3.462 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Mature Naive B | CD19 | 2 | multi_donor_descriptive_summary | False | 686 | 0.8636 | 1.742 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Mature Naive B | CD22 | 2 | multi_donor_descriptive_summary | False | 686 | 0.6853 | 1.307 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Mature Naive B | MS4A1 | 2 | multi_donor_descriptive_summary | False | 686 | 0.9868 | 3.197 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Mature Naive B | CD19 | 2 | multi_donor_descriptive_summary | False | 2443 | 0.7456 | 1.584 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Mature Naive B | CD22 | 2 | multi_donor_descriptive_summary | False | 2443 | 0.5655 | 1.051 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Mature Naive B | MS4A1 | 2 | multi_donor_descriptive_summary | False | 2443 | 0.9666 | 3.081 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Mature Naive B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 301 | 0.7674 | 1.711 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Mature Naive B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 301 | 0.6711 | 1.475 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Mature Naive B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 301 | 0.9801 | 3.376 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Mature Naive B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 977 | 0.8055 | 1.754 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Mature Naive B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 977 | 0.6725 | 1.357 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Mature Naive B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 977 | 0.9959 | 3.363 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Mature Naive B | CD19 | 2 | multi_donor_descriptive_summary | False | 357 | 0.9359 | 2.008 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Mature Naive B | CD22 | 2 | multi_donor_descriptive_summary | False | 357 | 0.7931 | 1.371 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Mature Naive B | MS4A1 | 2 | multi_donor_descriptive_summary | False | 357 | 0.9979 | 3.204 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Mature Naive B | CD19 | 3 | multi_donor_descriptive_summary | True | 797 | 0.823 | 1.654 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Mature Naive B | CD22 | 3 | multi_donor_descriptive_summary | True | 797 | 0.7211 | 1.283 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Mature Naive B | MS4A1 | 3 | multi_donor_descriptive_summary | True | 797 | 0.9806 | 2.912 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Mature Naive B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 273 | 0.8205 | 1.573 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Mature Naive B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 273 | 0.663 | 1.148 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Mature Naive B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 273 | 0.9927 | 3.051 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Mature Naive B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 563 | 0.8224 | 1.441 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Mature Naive B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 563 | 0.7282 | 1.203 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Mature Naive B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 563 | 0.9982 | 3.001 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Activated B | CD19 | 2 | multi_donor_descriptive_summary | False | 6 | 0.7 | 1.786 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Activated B | CD22 | 2 | multi_donor_descriptive_summary | False | 6 | 1 | 1.531 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Activated B | MS4A1 | 2 | multi_donor_descriptive_summary | False | 6 | 1 | 2.992 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Activated B | CD19 | 2 | multi_donor_descriptive_summary | False | 640 | 0.7034 | 1.386 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Activated B | CD22 | 2 | multi_donor_descriptive_summary | False | 640 | 0.5389 | 0.9377 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Activated B | MS4A1 | 2 | multi_donor_descriptive_summary | False | 640 | 0.967 | 3.072 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Activated B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 6 | 0.5 | 1.011 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Activated B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 6 | 0.3333 | 0.5472 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Activated B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 6 | 1 | 3.073 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Activated B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 82 | 0.7683 | 1.701 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Activated B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 82 | 0.6341 | 1.261 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Activated B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 82 | 1 | 3.403 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Activated B | CD19 | 2 | multi_donor_descriptive_summary | False | 15 | 1 | 1.943 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Activated B | CD22 | 2 | multi_donor_descriptive_summary | False | 15 | 0.6111 | 1.033 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Activated B | MS4A1 | 2 | multi_donor_descriptive_summary | False | 15 | 1 | 2.932 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Activated B | CD19 | 3 | multi_donor_descriptive_summary | True | 221 | 0.8295 | 1.616 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Activated B | CD22 | 3 | multi_donor_descriptive_summary | True | 221 | 0.7007 | 1.176 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Activated B | MS4A1 | 3 | multi_donor_descriptive_summary | True | 221 | 1 | 2.899 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Activated B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 8 | 0.75 | 1.24 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Activated B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 8 | 0.875 | 1.634 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Activated B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 8 | 1 | 3.061 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Activated B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 165 | 0.8364 | 1.379 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Activated B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 165 | 0.6485 | 1.028 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Activated B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 165 | 1 | 2.921 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Germinal Center B | CD19 | 2 | multi_donor_descriptive_summary | False | 107 | 0.9068 | 1.677 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Germinal Center B | CD22 | 2 | multi_donor_descriptive_summary | False | 107 | 0.897 | 1.674 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Germinal Center B | MS4A1 | 2 | multi_donor_descriptive_summary | False | 107 | 0.9881 | 3.269 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Germinal Center B | CD19 | 2 | multi_donor_descriptive_summary | False | 8517 | 0.801 | 1.331 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Germinal Center B | CD22 | 2 | multi_donor_descriptive_summary | False | 8517 | 0.8017 | 1.361 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Germinal Center B | MS4A1 | 2 | multi_donor_descriptive_summary | False | 8517 | 0.962 | 2.758 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Germinal Center B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 24 | 0.875 | 1.58 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Germinal Center B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 24 | 0.875 | 1.641 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Germinal Center B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 24 | 1 | 3.559 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Germinal Center B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 1066 | 0.6989 | 1.119 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Germinal Center B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 1066 | 0.7167 | 1.268 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Germinal Center B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 1066 | 0.9493 | 2.78 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Germinal Center B | CD19 | 2 | multi_donor_descriptive_summary | False | 18 | 0.65 | 1.28 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Germinal Center B | CD22 | 2 | multi_donor_descriptive_summary | False | 18 | 0.6625 | 1.132 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Germinal Center B | MS4A1 | 2 | multi_donor_descriptive_summary | False | 18 | 0.95 | 3.15 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Germinal Center B | CD19 | 3 | multi_donor_descriptive_summary | True | 1513 | 0.8711 | 1.439 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Germinal Center B | CD22 | 3 | multi_donor_descriptive_summary | True | 1513 | 0.8746 | 1.559 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Germinal Center B | MS4A1 | 3 | multi_donor_descriptive_summary | True | 1513 | 0.9739 | 2.801 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Germinal Center B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 26 | 0.5385 | 1.062 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Germinal Center B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 26 | 0.5385 | 1.039 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Germinal Center B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 26 | 0.7692 | 2.475 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Germinal Center B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 1313 | 0.9025 | 1.36 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Germinal Center B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 1313 | 0.8842 | 1.389 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Germinal Center B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 1313 | 0.9726 | 2.61 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Memory B | CD19 | 2 | multi_donor_descriptive_summary | False | 5 | 1 | 2.002 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Memory B | CD22 | 2 | multi_donor_descriptive_summary | False | 5 | 1 | 2.089 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Memory B | MS4A1 | 2 | multi_donor_descriptive_summary | False | 5 | 1 | 3.011 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Memory B | CD19 | 2 | multi_donor_descriptive_summary | False | 1477 | 0.8077 | 1.716 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Memory B | CD22 | 2 | multi_donor_descriptive_summary | False | 1477 | 0.5704 | 0.946 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Memory B | MS4A1 | 2 | multi_donor_descriptive_summary | False | 1477 | 0.9826 | 3.252 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Memory B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 1 | 1 | 1.372 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Memory B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 1 | 1 | 1.93 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Memory B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 1 | 1 | 2.548 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Memory B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 667 | 0.8141 | 1.618 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Memory B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 667 | 0.5667 | 0.9659 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Memory B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 667 | 0.9925 | 3.279 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Memory B | CD19 | 2 | multi_donor_descriptive_summary | False | 5 | 1 | 2.146 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Memory B | CD22 | 2 | multi_donor_descriptive_summary | False | 5 | 0.4167 | 0.8517 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Memory B | MS4A1 | 2 | multi_donor_descriptive_summary | False | 5 | 1 | 3.026 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Memory B | CD19 | 3 | multi_donor_descriptive_summary | True | 480 | 0.8533 | 1.677 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Memory B | CD22 | 3 | multi_donor_descriptive_summary | True | 480 | 0.7 | 1.144 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Memory B | MS4A1 | 3 | multi_donor_descriptive_summary | True | 480 | 0.989 | 3.101 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Memory B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 1 | 1 | 1.913 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Memory B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 1 | 0 | 0 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Memory B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 1 | 1 | 2.908 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Memory B | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 596 | 0.8641 | 1.447 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Memory B | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 596 | 0.6493 | 0.9423 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Memory B | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 596 | 0.9983 | 3.024 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Plasmablast | CD19 | 2 | multi_donor_descriptive_summary | False | 44 | 0.746 | 0.6439 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Plasmablast | CD22 | 2 | multi_donor_descriptive_summary | False | 44 | 0.2413 | 0.1877 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Plasmablast | MS4A1 | 2 | multi_donor_descriptive_summary | False | 44 | 0.7333 | 0.7819 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Plasmablast | CD19 | 2 | multi_donor_descriptive_summary | False | 1102 | 0.5947 | 0.5682 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Plasmablast | CD22 | 2 | multi_donor_descriptive_summary | False | 1102 | 0.395 | 0.3625 |
| King_2021_Tonsil | tonsil | 3-year-old stage | Plasmablast | MS4A1 | 2 | multi_donor_descriptive_summary | False | 1102 | 0.5284 | 0.7484 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Plasmablast | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 11 | 0.5455 | 0.5351 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Plasmablast | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 11 | 0.09091 | 0.1625 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Plasmablast | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 11 | 0.5455 | 0.5898 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Plasmablast | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 52 | 0.5 | 0.405 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Plasmablast | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 52 | 0.3077 | 0.2678 |
| King_2021_Tonsil | tonsil | 5-year-old stage | Plasmablast | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 52 | 0.3654 | 0.4635 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Plasmablast | CD19 | 2 | multi_donor_descriptive_summary | False | 16 | 0.8545 | 1.03 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Plasmablast | CD22 | 2 | multi_donor_descriptive_summary | False | 16 | 0.4818 | 0.3657 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Plasmablast | MS4A1 | 2 | multi_donor_descriptive_summary | False | 16 | 0.6182 | 1.002 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Plasmablast | CD19 | 3 | multi_donor_descriptive_summary | True | 123 | 0.6092 | 0.5514 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Plasmablast | CD22 | 3 | multi_donor_descriptive_summary | True | 123 | 0.4522 | 0.4121 |
| King_2021_Tonsil | tonsil | 6-year-old stage | Plasmablast | MS4A1 | 3 | multi_donor_descriptive_summary | True | 123 | 0.4613 | 0.5599 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Plasmablast | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 8 | 0.5 | 0.5051 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Plasmablast | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 8 | 0.125 | 0.0666 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Plasmablast | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 8 | 0.625 | 0.9223 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Plasmablast | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 228 | 0.5614 | 0.4091 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Plasmablast | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 228 | 0.3158 | 0.2169 |
| King_2021_Tonsil | tonsil | 9-year-old stage | Plasmablast | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 228 | 0.4649 | 0.5413 |
| GSE182434_Tonsil_T2 | tonsil | adult_or_unspecified_tonsil_control | Plasma Cell | CD19 | 1 | single_donor_or_pooled_descriptive_only | False | 20 | 0.5 | 0.417 |
| GSE182434_Tonsil_T2 | tonsil | adult_or_unspecified_tonsil_control | Plasma Cell | CD22 | 1 | single_donor_or_pooled_descriptive_only | False | 20 | 0.5 | 0.5713 |
| GSE182434_Tonsil_T2 | tonsil | adult_or_unspecified_tonsil_control | Plasma Cell | MS4A1 | 1 | single_donor_or_pooled_descriptive_only | False | 20 | 0.6 | 0.7685 |

**`GSE132509` Pediatric Reference Evaluation (`phase6_gse132509_pediatric_evaluation.csv`):**

| dataset_accession | cohort_fraction | n_samples | inclusion_status | eligible_for_active_trajectory | paired_relapse_validation_cohort |
| --- | --- | --- | --- | --- | --- |
| GSE132509 | healthy_pediatric_PBMMC_controls | 3 | reference_only | False | False |
| GSE132509 | pediatric_ALL_diagnosis_samples | 8 | reference_only | False | False |

- ![Figure 4: Normal B-Cell Developmental Expression & Surface Protein Gap (Phase 6 12-stage subset: 1,018 Jardine, 24,940 King, 20 T2; 2,489 Jardine and 788 King cells excluded under unknown_stage_policy="exclude"; zero-loss atlas in results/phase9c_normal_bcell_atlas/)](../figures/phase8_04_bcell_development_atlas.png)

---

## 5. LBCL results

In `GSE182434` (`10x` scRNA-seq; `3,353` malignant B cells across `4` DLBCL donors: `3,323` `CD19+CD20+` [`2,498` ABC, `825` GCB] plus `30` `CD19-CD20-` [`28` ABC, `2` GCB]), tumour B cells were purified by **CD19+/CD20+ FACS sorting**. Accordingly, target RNA detection fractions are explicitly flagged as `selection_biased_cd19_cd20_enrichment` and cannot be interpreted as unbiased population-wide antigen positivity across unsorted LBCL cells.

| subtype | sorting_fraction | selection_bias_status | gene_symbol | donor_count | total_cells | detected_cells_total | donor_level_detection_fraction_mean | mean_normalized_expression_mean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ABC | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | CD19 | 3 | 2498 | 2066 | 0.8236 | 0.9765 |
| ABC | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | CD22 | 3 | 2498 | 1692 | 0.6066 | 0.5793 |
| ABC | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | MS4A1 | 3 | 2498 | 2404 | 0.9492 | 2.179 |
| ABC | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | CD19 | 2 | 28 | 16 | 0.6133 | 0.7083 |
| ABC | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | CD22 | 2 | 28 | 10 | 0.2 | 0.3017 |
| ABC | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | MS4A1 | 2 | 28 | 18 | 0.8 | 1.337 |
| GCB | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | CD19 | 1 | 825 | 665 | 0.8061 | 1.008 |
| GCB | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | CD22 | 1 | 825 | 432 | 0.5236 | 0.5931 |
| GCB | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | MS4A1 | 1 | 825 | 808 | 0.9794 | 2.66 |
| GCB | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | CD19 | 1 | 2 | 0 | 0 | 0 |
| GCB | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | CD22 | 1 | 2 | 0 | 0 | 0 |
| GCB | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | MS4A1 | 1 | 2 | 0 | 0 | 0 |

---

## 6. MCL results

In `GSE32018` (`GPL6480` Agilent 4x44K bulk microarray; `24` MCL tumours vs. `13` normal B-cell controls comprising `7` reactive lymph nodes and `6` reactive tonsils), the original values are normalized Agilent `log2` ratios (`log2_ratio_normalized`, group means `2.50–6.35`). Contrasts are computed cleanly as `mean(log2_ratio_MCL) - mean(log2_ratio_Control)` using `python_smyth2004_ebayes_unbenchmarked_against_r_limma` (Smyth empirical Bayes prior d0=2.45, s0^2=0.0715 across 19528 genes), without clipping or cross-platform pooling against scRNA-seq. Sensitivity contrasts vs. lymph node (`n=7`) vs. tonsil (`n=6`) demonstrate control-site dependence: `CD19` differs vs. tonsil (`log2FC = -1.46`, `FDR = 0.011`), vs. lymph node (`log2FC = -0.24`, `FDR = 0.603`), and vs. combined controls (`log2FC = -0.81`, `FDR = 0.062`); `MS4A1` (`all_ctrl log2FC = +0.51`, `FDR = 0.117`; `LN log2FC = +0.86`; `tonsil log2FC = +0.10`) and `CD22` (`all_ctrl log2FC = +0.35`, `FDR = 0.062`; `LN log2FC = +0.55`; `tonsil log2FC = +0.12`) are reported directly from the validated contrast table.

| testing_family | group_a | group_b | gene_symbol | n_biological_a | n_biological_b | group_a_mean | group_b_mean | log2_fold_change | effect_size | p_value | fdr_bh | statistical_method |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mcl_vs_all_normal_controls | malignant | normal_b_cell | CD19 | 24 | 13 | 4.07 | 4.877 | -0.8072 | -0.6905 | 0.04106 | 0.06159 | python_smyth2004_ebayes_unbenchmarked_against_r_limma |
| mcl_vs_all_normal_controls | malignant | normal_b_cell | MS4A1 | 24 | 13 | 6.353 | 5.842 | 0.5102 | 0.5239 | 0.1171 | 0.1171 | python_smyth2004_ebayes_unbenchmarked_against_r_limma |
| mcl_vs_all_normal_controls | malignant | normal_b_cell | CD22 | 24 | 13 | 3.053 | 2.701 | 0.3513 | 0.7278 | 0.03333 | 0.06159 | python_smyth2004_ebayes_unbenchmarked_against_r_limma |
| mcl_vs_normal_lymph_node | MCL | normal_lymph_node | CD19 | 24 | 7 | 4.07 | 4.315 | -0.245 | -0.2119 | 0.6032 | 0.6032 | python_smyth2004_ebayes_unbenchmarked_against_r_limma |
| mcl_vs_normal_lymph_node | MCL | normal_lymph_node | MS4A1 | 24 | 7 | 6.353 | 5.492 | 0.8603 | 0.8377 | 0.04629 | 0.06943 | python_smyth2004_ebayes_unbenchmarked_against_r_limma |
| mcl_vs_normal_lymph_node | MCL | normal_lymph_node | CD22 | 24 | 7 | 3.053 | 2.502 | 0.5505 | 1.172 | 0.007154 | 0.02146 | python_smyth2004_ebayes_unbenchmarked_against_r_limma |
| mcl_vs_reactive_tonsil | MCL | reactive_tonsil | CD19 | 24 | 6 | 4.07 | 5.533 | -1.463 | -1.348 | 0.003586 | 0.01076 | python_smyth2004_ebayes_unbenchmarked_against_r_limma |
| mcl_vs_reactive_tonsil | MCL | reactive_tonsil | MS4A1 | 24 | 6 | 6.353 | 6.251 | 0.1018 | 0.09784 | 0.8203 | 0.8203 | python_smyth2004_ebayes_unbenchmarked_against_r_limma |
| mcl_vs_reactive_tonsil | MCL | reactive_tonsil | CD22 | 24 | 6 | 3.053 | 2.934 | 0.1189 | 0.2378 | 0.5853 | 0.8203 | python_smyth2004_ebayes_unbenchmarked_against_r_limma |
| normal_lymph_node_vs_reactive_tonsil | normal_lymph_node | reactive_tonsil | CD19 | 7 | 6 | 4.315 | 5.533 | -1.218 | -1.005 | 0.05015 | 0.05402 | python_smyth2004_ebayes_unbenchmarked_against_r_limma |
| normal_lymph_node_vs_reactive_tonsil | normal_lymph_node | reactive_tonsil | MS4A1 | 7 | 6 | 5.492 | 6.251 | -0.7585 | -1.6 | 0.005037 | 0.01511 | python_smyth2004_ebayes_unbenchmarked_against_r_limma |
| normal_lymph_node_vs_reactive_tonsil | normal_lymph_node | reactive_tonsil | CD22 | 7 | 6 | 2.502 | 2.934 | -0.4316 | -1.017 | 0.05402 | 0.05402 | python_smyth2004_ebayes_unbenchmarked_against_r_limma |

---

## 7. R/R B-ALL longitudinal results

Metadata verification of `GSE130116` (`10x` scRNA-seq) identified **`n = 7` matched longitudinal patient pairs** (`ETV001–ETV005` `ETV6-RUNX1` and `PH001–PH002` `Ph+`) with paired `diagnosis` and `relapse` B-lineage raw count pseudobulks totaling **`18,881` cells** (`11,020` Diagnosis + `7,861` Relapse out of `28,073` B-lineage cells in `gse130116_rr_ball_bcells_reconstructed.h5ad`, excluding `6,528` Remission and `2,664` Healthy Control cells; sorted as a `1:5 CD19+ / CD19-CD45+` mixture, not `CD19`-only FACS). Paired `pydeseq2` Wald modeling (`~ patient_id + timepoint`) shows `CD19` RNA shift at relapse (`log2FC = -0.5262`, 95% CI `[-1.0617, 0.0093]`, raw `p = 0.0541`, BH `FDR = 0.1624`), while `MS4A1` (`log2FC = +0.2935`, `FDR = 0.4601`) and `CD22` (`log2FC = +0.1774`, `FDR = 0.4601`) show their respective longitudinal shifts.

| gene_symbol | n_biological_a | paired_sample_size | group_a_mean | group_b_mean | log2_fold_change | ci_95_lower | ci_95_upper | p_value | fdr_bh | statistical_method |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | 7 | 7 | 545.1 | 742.9 | -0.5262 | -1.062 | 0.009339 | 0.05413 | 0.1624 | pydeseq2_paired_pseudobulk_wald |
| MS4A1 | 7 | 7 | 820.4 | 535.2 | 0.2935 | -0.4853 | 1.072 | 0.4601 | 0.4601 | pydeseq2_paired_pseudobulk_wald |
| CD22 | 7 | 7 | 472.3 | 421.5 | 0.1774 | -0.2888 | 0.6436 | 0.4558 | 0.4601 | pydeseq2_paired_pseudobulk_wald |

Donor-level RNA detection (`raw_counts > 0`) across `R/R B-ALL` subtypes and timepoints (`phase5_rna_detection_summary.csv`):

| subtype | treatment_status | sorting_fraction | gene_symbol | donor_count | total_cells | donor_level_detection_fraction_mean | mean_normalized_expression_mean |
| --- | --- | --- | --- | --- | --- | --- | --- |
| ETV6-RUNX1_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | CD19 | 5 | 9242 | 0.373 | 0.5403 |
| ETV6-RUNX1_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | CD22 | 5 | 9242 | 0.2578 | 0.3515 |
| ETV6-RUNX1_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | MS4A1 | 5 | 9242 | 0.1401 | 0.2997 |
| ETV6-RUNX1_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | CD19 | 5 | 5560 | 0.3134 | 0.4595 |
| ETV6-RUNX1_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | CD22 | 5 | 5560 | 0.2821 | 0.4042 |
| ETV6-RUNX1_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | MS4A1 | 5 | 5560 | 0.1323 | 0.2998 |
| ETV6-RUNX1_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | CD19 | 4 | 4289 | 0.1491 | 0.2276 |
| ETV6-RUNX1_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | CD22 | 4 | 4289 | 0.1839 | 0.2857 |
| ETV6-RUNX1_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | MS4A1 | 4 | 4289 | 0.4492 | 0.9014 |
| Ph_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | CD19 | 2 | 1778 | 0.5186 | 0.67 |
| Ph_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | CD22 | 2 | 1778 | 0.3054 | 0.3605 |
| Ph_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | MS4A1 | 2 | 1778 | 0.1757 | 0.3607 |
| Ph_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | CD19 | 2 | 2301 | 0.3766 | 0.5023 |
| Ph_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | CD22 | 2 | 2301 | 0.3113 | 0.4323 |
| Ph_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | MS4A1 | 2 | 2301 | 0.3329 | 0.7565 |
| Ph_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | CD19 | 2 | 2239 | 0.1411 | 0.2033 |
| Ph_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | CD22 | 2 | 2239 | 0.1032 | 0.09961 |
| Ph_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | MS4A1 | 2 | 2239 | 0.3066 | 0.7406 |
| healthy_bm_control | healthy_control | CD45+ | CD19 | 4 | 2664 | 0.2544 | 0.3965 |
| healthy_bm_control | healthy_control | CD45+ | CD22 | 4 | 2664 | 0.3768 | 0.6266 |
| healthy_bm_control | healthy_control | CD45+ | MS4A1 | 4 | 2664 | 0.6573 | 1.587 |

- ![Figure 5: Disease-Stratified Multi-Platform Target Profiles](../figures/phase8_05_disease_target_profiles.png)

---

## 8. Single-cell RNA co-detection

Same-cell RNA co-detection metrics across `CD19 + MS4A1`, `CD19 + CD22`, `MS4A1 + CD22`, and `CD19 + MS4A1 + CD22` (`raw_counts > 0`) are aggregated with equal weight per donor (`surface_protein_coexpression_inferred = False`, `dual_target_superiority_proven = False`). In `R/R B-ALL` (`GSE130116`), detection depends strongly on sequencing depth and UMI threshold (`phase5_depth_and_threshold_sensitivity.csv`; Spearman `r` up to `0.56` between UMI depth and `MS4A1`/`CD22` detection), confirming that zero scRNA counts represent technical dropout sensitivity rather than proven antigen loss.

| disease | subtype | treatment_status | sorting_fraction | selection_bias_status | combination_label | donor_count | total_cells | fraction_cells_all_targets_rna_detected_mean | fraction_cells_target_a_only_rna_detected_mean | fraction_cells_target_b_only_rna_detected_mean | fraction_cells_no_target_rna_detected_mean | fraction_cells_any_target_rna_detected_mean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LBCL | ABC | unspecified | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | CD19 + CD22 | 3 | 2498 | 0.5389 | 0.2848 | 0.06777 | 0.1086 | 0.8914 |
| LBCL | ABC | unspecified | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | CD19 + MS4A1 | 3 | 2498 | 0.7935 | 0.03019 | 0.1557 | 0.02066 | 0.9793 |
| LBCL | ABC | unspecified | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | MS4A1 + CD22 | 3 | 2498 | 0.5916 | 0.3576 | 0.01508 | 0.03577 | 0.9642 |
| LBCL | ABC | unspecified | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | CD19 + MS4A1 + CD22 | 3 | 2498 | 0.5261 | — | — | 0.01832 | 0.9817 |
| LBCL | ABC | unspecified | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | CD19 + CD22 | 2 | 28 | 0.16 | 0.4533 | 0.04 | 0.3467 | 0.6533 |
| LBCL | ABC | unspecified | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | CD19 + MS4A1 | 2 | 28 | 0.5333 | 0.08 | 0.2667 | 0.12 | 0.88 |
| LBCL | ABC | unspecified | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | MS4A1 + CD22 | 2 | 28 | 0.14 | 0.66 | 0.06 | 0.14 | 0.86 |
| LBCL | ABC | unspecified | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | CD19 + MS4A1 + CD22 | 2 | 28 | 0.12 | — | — | 0.1 | 0.9 |
| LBCL | GCB | unspecified | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | CD19 + CD22 | 1 | 825 | 0.4667 | 0.3394 | 0.05697 | 0.137 | 0.863 |
| LBCL | GCB | unspecified | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | CD19 + MS4A1 | 1 | 825 | 0.7988 | 0.007273 | 0.1806 | 0.01333 | 0.9867 |
| LBCL | GCB | unspecified | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | MS4A1 + CD22 | 1 | 825 | 0.52 | 0.4594 | 0.003636 | 0.01697 | 0.983 |
| LBCL | GCB | unspecified | CD19+CD20+ | selection_biased_cd19_cd20_enrichment | CD19 + MS4A1 + CD22 | 1 | 825 | 0.4642 | — | — | 0.01212 | 0.9879 |
| LBCL | GCB | unspecified | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | CD19 + CD22 | 1 | 2 | 0 | 0 | 0 | 1 | 0 |
| LBCL | GCB | unspecified | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | CD19 + MS4A1 | 1 | 2 | 0 | 0 | 0 | 1 | 0 |
| LBCL | GCB | unspecified | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | MS4A1 + CD22 | 1 | 2 | 0 | 0 | 0 | 1 | 0 |
| LBCL | GCB | unspecified | CD19-CD20- | selection_biased_cd19_cd20_depleted_fraction | CD19 + MS4A1 + CD22 | 1 | 2 | 0 | — | — | 1 | 0 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + CD22 | 5 | 9242 | 0.1284 | 0.2445 | 0.1293 | 0.4977 | 0.5023 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + MS4A1 | 5 | 9242 | 0.0589 | 0.3141 | 0.08119 | 0.5458 | 0.4542 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | MS4A1 + CD22 | 5 | 9242 | 0.06416 | 0.07592 | 0.1936 | 0.6663 | 0.3337 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + MS4A1 + CD22 | 5 | 9242 | 0.03111 | — | — | 0.4495 | 0.5505 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + CD22 | 5 | 5560 | 0.1351 | 0.1783 | 0.147 | 0.5396 | 0.4604 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + MS4A1 | 5 | 5560 | 0.05392 | 0.2595 | 0.07843 | 0.6082 | 0.3918 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | MS4A1 + CD22 | 5 | 5560 | 0.0667 | 0.06564 | 0.2154 | 0.6523 | 0.3477 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + MS4A1 + CD22 | 5 | 5560 | 0.03242 | — | — | 0.4955 | 0.5045 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + CD22 | 4 | 4289 | 0.04324 | 0.1058 | 0.1407 | 0.7103 | 0.2897 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + MS4A1 | 4 | 4289 | 0.08604 | 0.06303 | 0.3632 | 0.4877 | 0.5123 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | MS4A1 + CD22 | 4 | 4289 | 0.1322 | 0.3171 | 0.05176 | 0.499 | 0.501 |
| R/R B-ALL | ETV6-RUNX1_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + MS4A1 + CD22 | 4 | 4289 | 0.03077 | — | — | 0.4484 | 0.5516 |
| R/R B-ALL | Ph_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + CD22 | 2 | 1778 | 0.2 | 0.3186 | 0.1054 | 0.376 | 0.624 |
| R/R B-ALL | Ph_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + MS4A1 | 2 | 1778 | 0.09139 | 0.4272 | 0.08429 | 0.3971 | 0.6029 |
| R/R B-ALL | Ph_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | MS4A1 + CD22 | 2 | 1778 | 0.08744 | 0.08824 | 0.218 | 0.6064 | 0.3936 |
| R/R B-ALL | Ph_B-ALL | diagnosis | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + MS4A1 + CD22 | 2 | 1778 | 0.05222 | — | — | 0.3269 | 0.6731 |
| R/R B-ALL | Ph_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + CD22 | 2 | 2301 | 0.1789 | 0.1976 | 0.1324 | 0.4911 | 0.5089 |
| R/R B-ALL | Ph_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + MS4A1 | 2 | 2301 | 0.1694 | 0.2072 | 0.1635 | 0.4599 | 0.5401 |
| R/R B-ALL | Ph_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | MS4A1 + CD22 | 2 | 2301 | 0.1896 | 0.1434 | 0.1217 | 0.5453 | 0.4547 |
| R/R B-ALL | Ph_B-ALL | relapse | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + MS4A1 + CD22 | 2 | 2301 | 0.09976 | — | — | 0.4173 | 0.5827 |
| R/R B-ALL | Ph_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + CD22 | 2 | 2239 | 0.04611 | 0.09501 | 0.05708 | 0.8018 | 0.1982 |
| R/R B-ALL | Ph_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + MS4A1 | 2 | 2239 | 0.0255 | 0.1156 | 0.2811 | 0.5778 | 0.4222 |
| R/R B-ALL | Ph_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | MS4A1 + CD22 | 2 | 2239 | 0.02592 | 0.2807 | 0.07728 | 0.6162 | 0.3838 |
| R/R B-ALL | Ph_B-ALL | remission | 1:5_CD19+_to_CD19-CD45+ | selection_biased_cd19_negative_cd45_positive_fraction | CD19 + MS4A1 + CD22 | 2 | 2239 | 0.008696 | — | — | 0.538 | 0.462 |
| R/R B-ALL | healthy_bm_control | healthy_control | CD45+ | cd45_pan_leukocyte_sorted | CD19 + CD22 | 4 | 2664 | 0.1175 | 0.1368 | 0.2593 | 0.4864 | 0.5136 |
| R/R B-ALL | healthy_bm_control | healthy_control | CD45+ | cd45_pan_leukocyte_sorted | CD19 + MS4A1 | 4 | 2664 | 0.1774 | 0.07695 | 0.4799 | 0.2658 | 0.7342 |
| R/R B-ALL | healthy_bm_control | healthy_control | CD45+ | cd45_pan_leukocyte_sorted | MS4A1 + CD22 | 4 | 2664 | 0.313 | 0.3443 | 0.06381 | 0.2789 | 0.7211 |
| R/R B-ALL | healthy_bm_control | healthy_control | CD45+ | cd45_pan_leukocyte_sorted | CD19 + MS4A1 + CD22 | 4 | 2664 | 0.09062 | — | — | 0.2288 | 0.7712 |

- ![Figure 7: Single-Cell RNA Co-Detection Across Approved Targets](../figures/phase8_07_target_coexpression_combinations.png)

---

## 9. Antigen escape and variant evidence

Transcript integrity, AlphaMissense (`AlphaMissense_v1_AFDB_v4`), and AlphaGenome (`AlphaGenome 1 (AG1 / v1)`, Atlas `GENCODE v46 / GRCh38`, pinned SDK `alphagenome==2.1.0`) outputs are organized under three strict evidence categories:
1. `observed_transcript_variation` (none observed directly from canonical MANE Select FASTA alone; `tumor_specific_variation_inferred = False`).
2. `predicted_structural_or_regulatory_impact` (`32,300` theoretically enumerated single amino acid substitutions from EBI AlphaFold DB across `CD19`=`10,564`, `MS4A1`=`5,643`, `CD22`=`16,093`, plus `9,000` theoretically enumerated genomic SNVs scored via AlphaGenome Atlas AVI across promoter and ectodomain-junction windows).
3. `experimentally_demonstrated_antigen_escape` (reserved strictly for citation-validated experimental loss evidence; `0` variant-matrix entries qualify).

**9.1 Canonical MANE Select Boundary & ORF Verification (`phase7_transcript_integrity_qc.csv`):**

| target_symbol | transcript_accession | protein_accession | mrna_length_bp | cds_length_bp | utr5_length_bp | utr3_length_bp | cds_valid_orf | translated_protein_length_aa | tumor_specific_variation_inferred | evidence_category |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | NM_001770.6 | NP_001761.3 | 1918 | 1671 | 30 | 217 | True | 556 | False | canonical_reference |
| MS4A1 | NM_152866.3 | NP_690605.1 | 3556 | 894 | 378 | 2284 | True | 297 | False | canonical_reference |
| CD22 | NM_001771.4 | NP_001762.2 | 3274 | 2544 | 66 | 664 | True | 847 | False | canonical_reference |

**9.2 AlphaMissense Variant Count Audit (`phase7_alphamissense_total_audit.csv`):**  
The legacy 11-target table totals **`82,593`** (`4,347` aa × `19`), resolving the `+5,000` discrepancy against the historical `77,593` figure; the active 3-target panel totals **`32,300`** (`1,700` aa × `19`).

| target_symbol | in_approved_three_target_scope | protein_length_aa | table_total_scored_variants | per_variant_record_count | matches_19x_rule | audit_note |
| --- | --- | --- | --- | --- | --- | --- |
| LEGACY_11_TARGET_TOTAL | False | 4347 | 82593 | — | True | Legacy 11-target sum is 82593 (README previously cited 77593; discrepancy = +5000). |
| ACTIVE_3_TARGET_TOTAL | True | 1700 | 32300 | 3.23e+04 | True | Strict 3-target (CD19, MS4A1, CD22) enumerated substitutions sum = 32300. |

**9.3 Per-Variant AlphaMissense & AlphaGenome AVI Summary (`phase7_variant_impact_summary.csv`):**

| target_symbol | total_scored_variants | frac_likely_pathogenic | median_am_score | p90_am_score | alphagenome_model_version | alphagenome_sdk_version | avi_variants_scored | avi_max_phred | avi_top_variant | avi_top_modality | is_observed_human_or_tumor_variant | evidence_category |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | 10564 | 0.3095 | 0.3604 | 0.8722 | AlphaGenome 1 (AG1 / v1) | 2.1.0 | 3000 | 51.87 | chr16:28932088:G>T | PROTEIN_TERMINATION | False | predicted_structural_or_regulatory_impact |
| MS4A1 | 5643 | 0.2616 | 0.2759 | 0.8348 | AlphaGenome 1 (AG1 / v1) | 2.1.0 | 3000 | 51.76 | chr11:60455946:G>T | MERGED_SPLICING | False | predicted_structural_or_regulatory_impact |
| CD22 | 16093 | 0.2715 | 0.2737 | 0.8843 | AlphaGenome 1 (AG1 / v1) | 2.1.0 | 3000 | 33.02 | chr19:35332075:G>T | MERGED_SPLICING | False | predicted_structural_or_regulatory_impact |

> **AlphaGenome Window Disclosure (`MOD-02`):** Each gene's `3,000` `AlphaGenome AVI` SNVs (`9,000` total) saturate a **`1,000 bp` window** (`3` alternate alleles/bp) around the `GRCh38` transcript locus (`chr16:28931965-28932464` for `CD19`, `chr11:60455752-60456251` for `MS4A1`, `chr19:35331850-35332349` for `CD22`), rather than whole-gene saturation.

> **Method Distinction (`phase8_05` Panel C vs. `phase8_08` Panel B):** In Section 7 and Figure 5 (`phase8_05` Panel C), `phase4_rr_ball_paired_pseudobulk_stats.csv` reports the **primary** longitudinal differential test (`PyDESeq2` paired pseudobulk Wald on summed raw counts, `~ patient_id + timepoint`: `CD19 log2FC = -0.526`, `p = 0.054`, `FDR = 0.162`). In Figure 8 (`phase8_08` Panel B), `phase4_antigen_escape_treatment_shifts.csv` reports an **exploratory** paired *t*-test on donor-level mean `log1p` normalized expression (`exploratory_paired_t_log_expr`: `CD19 delta = -0.106`, `p = 0.179`, `FDR = 0.299`, `CD22 delta = +0.058`, `p = 0.243`, `FDR = 0.299`, `MS4A1 delta = +0.113`, `p = 0.299`, `FDR = 0.299`).

- ![Figure 8: Transcript Integrity & Exploratory Longitudinal Shifts](../figures/phase8_08_transcript_integrity_and_relapse_shifts.png)

---

## 10. Normal-tissue safety and limitations

Normal-tissue off-tumor risk separates **GTEx v10** median RNA expression (TPM; `9` locally curated measured tissues in `data/raw/reference/gtex_normal_tissue_tpm.csv`—remaining GTEx compartments are explicitly `tissue_not_sampled`) from live **Human Protein Atlas v26.0** cell-type-level IHC staining (`49` measured tissues; `12` compartment rows lack HPA protein IHC and carry `safety_inferred_from_missing_protein = False`). In `HPA_v26`, non-B parenchyma in `brain_cortex`, `heart_left_ventricle`, `lung`, `liver`, and `kidney_cortex` stain `not detected` across all 3 targets (including `brain_cortex` `CD22` despite `9.331` TPM in bulk GTEx RNA), whereas `colon_transverse` (`Mucosal lymphoid cells:medium` for `CD19`/`MS4A1`), `appendix` (`Enterocytes - Microvilli:low` for `CD19`), `skin 1` (`MS4A1` `Melanocytes:medium`, `Keratinocytes:low`), `rectum` (`CD19`/`MS4A1` `low`), `ovary` (`Follicle cells:medium` for `CD22`), and `testis` (`Sertoli cells:medium` for `CD22`) show focal cell-type staining. Normal B-lineage depletion (Pro-B/Mature B aplasia and hypogammaglobulinemia) remains an expected on-target liability.

**10.1 Normal Tissue RNA (GTEx v10 Selected Compartments):**

| target_symbol | tissue | gtex_rna_status | gtex_rna_tpm | non_bcell_liability_flag |
| --- | --- | --- | --- | --- |
| CD19 | brain_cortex | measured | 0.1119 | False |
| CD19 | heart_left_ventricle | measured | 0.03659 | False |
| CD19 | lung | measured | 1.418 | False |
| CD19 | liver | measured | 0.3319 | False |
| CD19 | kidney_cortex | measured | 0.4009 | False |
| CD19 | colon_transverse | measured | 1.959 | False |
| CD19 | whole_blood | measured | 8.689 | False |
| CD19 | bone_marrow | tissue_not_sampled | — | False |
| CD19 | spleen | measured | 182.9 | False |
| CD19 | lymph_node | tissue_not_sampled | — | False |
| CD19 | ovary | tissue_not_sampled | — | False |
| CD19 | testis | tissue_not_sampled | — | False |
| MS4A1 | brain_cortex | measured | 0.0479 | False |
| MS4A1 | heart_left_ventricle | measured | 0.05106 | False |
| MS4A1 | lung | measured | 3.654 | False |
| MS4A1 | liver | measured | 0.6324 | False |
| MS4A1 | kidney_cortex | measured | 0.6268 | False |
| MS4A1 | colon_transverse | measured | 1.616 | False |
| MS4A1 | whole_blood | measured | 12.81 | False |
| MS4A1 | bone_marrow | tissue_not_sampled | — | False |
| MS4A1 | spleen | measured | 297.7 | False |
| MS4A1 | lymph_node | tissue_not_sampled | — | False |
| MS4A1 | ovary | tissue_not_sampled | — | False |
| MS4A1 | testis | tissue_not_sampled | — | False |
| CD22 | brain_cortex | measured | 9.331 | False |
| CD22 | heart_left_ventricle | measured | 0.1377 | False |
| CD22 | lung | measured | 7.402 | False |
| CD22 | liver | measured | 0.5457 | False |
| CD22 | kidney_cortex | measured | 0.9021 | False |
| CD22 | colon_transverse | measured | 2.506 | False |
| CD22 | whole_blood | measured | 13.21 | False |
| CD22 | bone_marrow | tissue_not_sampled | — | False |
| CD22 | spleen | measured | 205.5 | False |
| CD22 | lymph_node | tissue_not_sampled | — | False |
| CD22 | ovary | tissue_not_sampled | — | False |
| CD22 | testis | tissue_not_sampled | — | False |

**10.2 Normal Tissue Protein IHC (Live HPA v26.0 Selected Compartments):**

| target_symbol | tissue | hpa_protein_status | hpa_protein_level | hpa_reliability | hpa_source_release | cell_types_evaluated | safety_inferred_from_missing_protein |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | brain_cortex | measured | not detected | enhanced | HPA_v26 | Endothelial cells:not detected; Glial cells:not detected; Neuronal cells:not detected; Neuropil:not detected | False |
| CD19 | heart_left_ventricle | measured | not detected | enhanced | HPA_v26 | Cardiomyocytes:not detected | False |
| CD19 | lung | measured | not detected | enhanced | HPA_v26 | Alveolar cells:not detected; Macrophages:not detected | False |
| CD19 | liver | measured | not detected | enhanced | HPA_v26 | Cholangiocytes:not detected; Hepatocytes:not detected | False |
| CD19 | kidney_cortex | measured | not detected | enhanced | HPA_v26 | Cells in glomeruli:not detected; Cells in tubules:not detected | False |
| CD19 | colon_transverse | measured | low | enhanced | HPA_v26 | Endocrine cells:not detected; Endothelial cells:not detected; Enterocytes:not detected; Enterocytes - Microvilli:not detected; Fibroblasts:not detected; Goblet cells:not detected; Mucosal lymphoid cells:medium | False |
| CD19 | whole_blood | missing_protein_evidence | missing_protein_evidence | missing_protein_evidence | HPA_v26 | missing_protein_evidence | False |
| CD19 | bone_marrow | measured | medium | enhanced | HPA_v26 | Hematopoietic cells:medium | False |
| CD19 | spleen | measured | high | enhanced | HPA_v26 | Cells in red pulp:high; Cells in white pulp:high | False |
| CD19 | lymph_node | measured | high | enhanced | HPA_v26 | Germinal center cells:high; Non-germinal center cells:high | False |
| CD19 | ovary | measured | not detected | enhanced | HPA_v26 | Follicle cells:not detected; Ovarian stroma cells:not detected | False |
| CD19 | testis | measured | not detected | enhanced | HPA_v26 | Cells in seminiferous ducts:not detected; Leydig cells:not detected | False |
| MS4A1 | brain_cortex | measured | not detected | enhanced | HPA_v26 | Endothelial cells:not detected; Glial cells:not detected; Neuronal cells:not detected; Neuropil:not detected | False |
| MS4A1 | heart_left_ventricle | measured | not detected | enhanced | HPA_v26 | Cardiomyocytes:not detected | False |
| MS4A1 | lung | measured | not detected | enhanced | HPA_v26 | Alveolar cells:not detected; Macrophages:not detected | False |
| MS4A1 | liver | measured | not detected | enhanced | HPA_v26 | Cholangiocytes:not detected; Hepatocytes:not detected | False |
| MS4A1 | kidney_cortex | measured | not detected | enhanced | HPA_v26 | Cells in glomeruli:not detected; Cells in tubules:not detected | False |
| MS4A1 | colon_transverse | measured | low | enhanced | HPA_v26 | Endocrine cells:not detected; Endothelial cells:not detected; Enterocytes:not detected; Enterocytes - Microvilli:not detected; Fibroblasts:not detected; Goblet cells:not detected; Mucosal lymphoid cells:medium | False |
| MS4A1 | whole_blood | missing_protein_evidence | missing_protein_evidence | missing_protein_evidence | HPA_v26 | missing_protein_evidence | False |
| MS4A1 | bone_marrow | measured | medium | enhanced | HPA_v26 | Hematopoietic cells:medium | False |
| MS4A1 | spleen | measured | high | enhanced | HPA_v26 | Cells in red pulp:medium; Cells in white pulp:high | False |
| MS4A1 | lymph_node | measured | high | enhanced | HPA_v26 | Germinal center cells:high; Non-germinal center cells:medium | False |
| MS4A1 | ovary | measured | low | enhanced | HPA_v26 | Follicle cells:low; Ovarian stroma cells:not detected | False |
| MS4A1 | testis | measured | not detected | enhanced | HPA_v26 | Cells in seminiferous ducts:not detected; Leydig cells:not detected | False |
| CD22 | brain_cortex | measured | not detected | enhanced | HPA_v26 | Endothelial cells:not detected; Glial cells:not detected; Neuronal cells:not detected; Neuropil:not detected | False |
| CD22 | heart_left_ventricle | measured | not detected | enhanced | HPA_v26 | Cardiomyocytes:not detected | False |
| CD22 | lung | measured | not detected | enhanced | HPA_v26 | Alveolar cells:not detected; Macrophages:not detected | False |
| CD22 | liver | measured | not detected | enhanced | HPA_v26 | Cholangiocytes:not detected; Hepatocytes:not detected | False |
| CD22 | kidney_cortex | measured | not detected | enhanced | HPA_v26 | Cells in glomeruli:not detected; Cells in tubules:not detected | False |
| CD22 | colon_transverse | measured | not detected | enhanced | HPA_v26 | Endothelial cells:not detected; Glandular cells:not detected; Peripheral nerve/ganglion:not detected | False |
| CD22 | whole_blood | missing_protein_evidence | missing_protein_evidence | missing_protein_evidence | HPA_v26 | missing_protein_evidence | False |
| CD22 | bone_marrow | measured | not detected | enhanced | HPA_v26 | Hematopoietic cells:not detected | False |
| CD22 | spleen | measured | high | enhanced | HPA_v26 | Cells in red pulp:medium; Cells in white pulp:high | False |
| CD22 | lymph_node | measured | medium | enhanced | HPA_v26 | Germinal center cells:medium; Non-germinal center cells:low | False |
| CD22 | ovary | measured | medium | enhanced | HPA_v26 | Follicle cells:medium; Ovarian stroma cells:not detected | False |
| CD22 | testis | measured | medium | enhanced | HPA_v26 | Elongated or late spermatids:not detected; Leydig cells:not detected; Pachytene spermatocytes:not detected; Peritubular cells:not detected; Preleptotene spermatocytes:not detected; Round or early spermatids:not detected; Sertoli cells:medium; Spermatogonia cells:not detected | False |

- ![Figure 9: Separated Normal Tissue RNA vs. HPA v26.0 IHC Profile](../figures/phase8_09_normal_tissue_safety.png)

---

## 11. Statistical limitations

1. **RNA ≠ Surface Protein:** Primary malignant cohorts (`GSE182434`, `GSE32018`, `GSE130116`) and `King_2021_Tonsil` lack matched surface-protein CITE-seq ADT; only `Jardine_2021_Fetal_BM` and complementary B-ALL cohort `GSE153358` provide measured CITE-seq ADT for `CD19`, `CD20`, and `CD22`. RNA drop-out and low detection never prove epitope loss.
2. **Sample Size, Single-Donor/Pooled Strata & Case Study Limits:** `GSE182434` GCB (`n=1` donor), `King_2021` ages 5/9 (`n=1` each), `GSE182434_Tonsil_T2` (`n=1`), and `Jardine_2021` (`donor_id='pooled'`) cannot support population-level variance estimation. `GSE153697` is strictly an `n=1` post-CAR-T descriptive case study. `GSE130116` paired DESeq2 (`n=7` patient pairs) has limited statistical power (`CD19` raw `p = 0.0541`, BH `FDR = 0.1624`) and must not be overinterpreted as null evidence against clinical relapse escape.
3. **Sorting Bias, Absent Author Cell Labels & Platform Heterogeneity:** `GSE182434` is FACS-enriched for `CD19+CD20+` B cells; `GSE130116` mixes `CD19+` and `CD19-CD45+` blasts (`1:5`) and lacks author cell-type labels in GEO (B-lineage subset `28,073` cells is marker-verified); `GSE303064` lacks author cell-type labels (unsorted whole-sample detection only); `GSE32018` (`log2` ratio microarray) cannot be placed on the same numeric scale as scRNA-seq; and `Rscript`/`limma` is replaced by its Python Smyth empirical Bayes equivalent due to R not being installed in this runtime (`not_installed_python_smyth_ebayes_used`).
4. **In Silico Saturation Limits & GTEx Scope:** All `32,300` `AlphaMissense` substitutions and `9,000` `AlphaGenome` SNVs (`1,000 bp`/gene windows) are computationally enumerated (`is_observed_human_or_tumor_variant = False`) and do not establish tumour allele frequencies or CAR-T epitope escape. Local GTEx v10 RNA covers `9` measured tissues (`49` tissues in HPA v26.0 IHC).

---

## 12. Reproducibility and provenance

- **Code Version:** Git `61128989655893459f7bef10ecd1bd8f6eaee3af` (`branch=release/stage6`, `dirty=True`)
- **Software Environment:** Python `3.11.18` | `biopython=1.88` | `pandas=2.3.3` | `scipy=1.17.1` | `scanpy=1.11.5` | `anndata=0.12.19` | `pydeseq2=0.5.4` | `alphagenome=2.1.0` | `R/limma=not_installed_python_smyth_ebayes_used`
- **Provenance Logs:** Portable repository-relative paths and SHA-256 checksums are recorded in `results/tables/phase4_statistics_provenance.json`, `results/tables/phase5_rna_detection_coexpression_provenance.json`, `results/tables/phase6_development_safety_provenance.json`, `results/tables/phase7_antigen_escape_provenance.json`, and `results/reports/cartatlas_three_target_scientific_report_provenance.json`.
- **Offline Verification Command:** `MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v`
- **Data Availability:** Reconstructed `.h5ad` matrices are excluded from Git via `.gitignore` and can be regenerated from public NCBI GEO (`GSE182434`, `GSE32018`, `GSE130116`, `GSE153358`, `GSE303064`, `GSE132509`, `GSE153697`), heiDATA (`10.11588/data/VRJUNV`), CELLxGENE / ArrayExpress (`E-MTAB-9003`), GTEx v10, HPA v26.0, EBI AlphaFold DB, and DeepMind AlphaGenome Atlas (`config/dataset_manifest.yaml`, `docs/release/stage5c_raw_source_inventory.csv`, `docs/LICENSING_AND_DATA_TERMS.md`).
- **Sources & Key References:** Morales et al. *Nature* 2022 (MANE Select); Steen et al. *Cancer Cell* 2021 (`GSE182434`, `PMID: 34597589`); Gómez-Abad et al. *Blood* 2011 (`GSE32018`, `PMID: 21937691`); Witkowski et al. *Cancer Cell* 2020 (`GSE130116`/`GSE153358`, `PMID: 32470390`); Jardine et al. *Nature* 2021 (`PMID: 34588693`); King et al. *Sci Immunol* 2021 (`PMID: 33579751`); Caron et al. *Sci Rep* 2020 (`GSE132509`, `PMID: 32415257`); Rabilloud et al. *Nat Commun* 2021 (`GSE153697`, `PMID: 33558546`); Roider et al. *Nat Cell Biol* 2020 (`PMID: 32541878`); `GSE303064` (*Cell Rep Med* 2025, `PMID: 40876452`); Smyth 2004; Love et al. *Genome Biol* 2014; Cheng et al. *Science* 2023 (AlphaMissense); Avsec et al. *Nature* 2026 (AlphaGenome); Neelapu et al. *NEJM* 2017 (`PMID: 29226797`); Wang et al. *NEJM* 2020 (`PMID: 32242358`); Maude et al. *NEJM* 2018 (`PMID: 29385370`); Shah et al. *J Clin Oncol* 2020 (`PMID: 32286905`).
