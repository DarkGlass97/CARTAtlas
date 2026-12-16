# CARTAtlas — Cell, Donor, Sequence & Variant Count Reconciliation

**Audit Scope:** Read-only verification on `main`  
**Audit Date:** `2026-12-16`  
**Companion Table:** [`docs/release/count_reconciliation_master.csv`](count_reconciliation_master.csv)

---

## Q1. GSE130116 (R/R B-ALL)

- **Input File & Filter Used:** Both `src/coexpression.py` (line 1475) and `src/statistics.py` (line 1242) read strictly `data/processed/gse130116_rr_ball_bcells_reconstructed.h5ad` (`28,073 × 33,538`).
  - `src/coexpression.py` evaluates **all `28,073` cells** across all `11` donors (`7` B-ALL patients × `1:5_CD19+_to_CD19-CD45+` and `4` healthy BM controls × `CD45+`), stratified by `(subtype, treatment_status, sorting_fraction, donor_id)`.
  - `src/statistics.py` (`run_paired_pseudobulk_deseq2`) filters to matched Diagnosis and Relapse samples for the `7` B-ALL patients (`18,881` cells across `14` paired pseudobulk samples in `results/tables/phase4_rr_ball_pseudobulk_counts.csv`), explicitly excluding `Remission` (`6,528` cells) and `Healthy_Control` (`2,664` cells).
- **Why `results/tables/phase5_rna_detection_donor_metrics.csv` Sums to `140,365` (`CD19` rows):** The table stacks **5** `(detection_basis, detection_threshold)` slices per `(donor, timepoint)` stratum (`raw_counts > 0.0`, `raw_counts > 1.0`, `raw_counts > 4.0`, `normalized_expression > 0.0`, `normalized_expression > 0.5`). Each single slice (`24` rows) sums to exactly **`28,073`** cells (`28,073 × 5 = 140,365` across `120` `CD19` rows).

| Donor ID | Subtype / Condition | Sorting Fraction | Diagnosis | Relapse | Remission | Healthy Control | Total Cells |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `ETV001` | `ETV6-RUNX1_B-ALL` (`leukemia`) | `1:5_CD19+_to_CD19-CD45+` | 4,803 | 2,587 | 0 | 0 | 7,390 |
| `ETV002` | `ETV6-RUNX1_B-ALL` (`leukemia`) | `1:5_CD19+_to_CD19-CD45+` | 1,010 | 913 | 1,029 | 0 | 2,952 |
| `ETV003` | `ETV6-RUNX1_B-ALL` (`leukemia`) | `1:5_CD19+_to_CD19-CD45+` | 1,597 | 1,174 | 1,819 | 0 | 4,590 |
| `ETV004` | `ETV6-RUNX1_B-ALL` (`leukemia`) | `1:5_CD19+_to_CD19-CD45+` | 910 | 303 | 419 | 0 | 1,632 |
| `ETV005` | `ETV6-RUNX1_B-ALL` (`leukemia`) | `1:5_CD19+_to_CD19-CD45+` | 922 | 583 | 1,022 | 0 | 2,527 |
| `PH001` | `Ph_B-ALL` (`leukemia`) | `1:5_CD19+_to_CD19-CD45+` | 665 | 1,177 | 1,565 | 0 | 3,407 |
| `PH002` | `Ph_B-ALL` (`leukemia`) | `1:5_CD19+_to_CD19-CD45+` | 1,113 | 1,124 | 674 | 0 | 2,911 |
| `HEALTHY001` | `healthy_bm_control` (`healthy_control`) | `CD45+` | 0 | 0 | 0 | 747 | 747 |
| `HEALTHY002` | `healthy_bm_control` (`healthy_control`) | `CD45+` | 0 | 0 | 0 | 327 | 327 |
| `HEALTHY003` | `healthy_bm_control` (`healthy_control`) | `CD45+` | 0 | 0 | 0 | 543 | 543 |
| `HEALTHY004` | `healthy_bm_control` (`healthy_control`) | `CD45+` | 0 | 0 | 0 | 1,047 | 1,047 |
| **Total** | **11 donors (24 GSMs)** | **2 sorting strata** | **11,020** | **7,861** | **6,528** | **2,664** | **28,073** |

- **`obs` Cell-Type Labels & Non-B Exclusion:** `data/processed/gse130116_rr_ball_bcells_reconstructed.h5ad` has **no `cell_type` column** in `obs` (only `condition`, `legacy_subtype`, `timepoint`, `sorting_fraction`, `geo_cell_type_sorting`, `donor_id`, `sample_id`). It is a B-lineage subset derived from the `159,703`-cell full GEO cohort (`131,630` non-B cells removed prior to subsetting), with `uns["source_provenance"]["cell_calling_reconstruction_status"] = "not_independently_reproduced"`. Consequently, whether any residual non-B (T, NK, myeloid) cells remain inside the `28,073`-cell denominator is **`UNVERIFIED` from the retained `obs` metadata alone** (the full `159,703`-cell H5AD was removed in Stage 5B).
- **Intended Grouping Confirmation:** Yes — the `7` sorted B-ALL patients (`25,409` cells across `20` leukemia GSMs) and `4` healthy BM controls (`2,664` cells across `4` `CD45+` GSMs) are separated cleanly in Phase 5, and only the `7` matched Diagnosis + Relapse pairs (`18,881` cells) enter the Phase 4 paired PyDESeq2 model.

---

## Q2. GSE182434 (LBCL)

- **Input File & Filter Used:** Both `src/coexpression.py` (line 1474) and `src/statistics.py` (line 1255) read strictly `data/processed/gse182434_lbcl_malignant_bcells_reconstructed.h5ad` (`3,353 × 49,632`).
- **Why Phase 5 Sums to `16,765` (`CD19` rows):** Like `GSE130116`, `results/tables/phase5_rna_detection_donor_metrics.csv` stacks **5** `(detection_basis, detection_threshold)` slices across the `7` `(donor_id, sorting_fraction)` strata (`3,353 × 5 = 16,765` across `35` `CD19` rows). Each single slice sums to exactly **`3,353`**.

| Donor ID | Published COO | `CD19+CD20+` (`*B`) | `CD19-CD20-` (`*NB`) | Total Malignant B Cells |
| :--- | :--- | ---: | ---: | ---: |
| `DLBCL002` | `ABC` | 1,568 | 0 | 1,568 |
| `DLBCL007` | `GCB` | 825 | 2 | 827 |
| `DLBCL008` | `ABC` | 459 | 3 | 462 |
| `DLBCL111` | `ABC` | 471 | 25 | 496 |
| **Total** | **4 DLBCL donors** | **3,323** | **30** | **3,353** |

- **What the Extra Cells in `gse182434_lbcl_reconstructed.h5ad` (`28,416` total) Are:**
  - `3,353` malignant B cells retained in `gse182434_lbcl_malignant_bcells_reconstructed.h5ad` (`published_cell_type == "B cells"`, `published_tumor_normal == "Tumor"`, `geo_diagnosis` in `ABC DLBCL`, `GCB DLBCL`).
  - `10,219` Follicular Lymphoma / transformed FL cells (`FL1`: `3,328`; `FL2`: `3,813`; `FL3`: `3,078`).
  - `3,829` Normal Tonsil `T2` cells (`1,683` `CD19+CD20+` + `2,146` `CD19-CD20-`, of which `20` are normal `Plasma cells` used in Phase 6).
  - `11,015` non-malignant / TME cells across the 4 DLBCL donors (`DLBCL002`: `3,966`; `DLBCL007`: `607`; `DLBCL008`: `2,538`; `DLBCL111`: `3,904`).
- **FL & Tonsil T2 Exclusion Confirmation:** Confirmed — `0` follicular lymphoma cells and `0` Tonsil `T2` cells exist in `gse182434_lbcl_malignant_bcells_reconstructed.h5ad` or enter any Phase 4 or Phase 5 primary LBCL table.

---

## Q3. Normal B-Cell Atlas (Jardine 2021 & King 2021)

Both `src/development_atlas.py` (`generate_phase6_bcell_development_outputs`) and `results/phase9c_normal_bcell_atlas/` read the **same reconstructed `.h5ad` files** (`jardine2021_fetal_bm_blineage_reconstructed.h5ad` [`3,507`] and `king2021_tonsil_bcells_reconstructed.h5ad` [`25,728`]), not legacy files.

| Source Dataset | Original Stage Label | Canonical / Crosswalk Stage | Reconstructed H5AD | Phase 9C Atlas (`dataset_stage_composition.csv`) | Phase 6 Summary (`phase6_bcell_development_rna_summary.csv`) | Difference & Reason |
| :--- | :--- | :--- | ---: | ---: | ---: | :--- |
| `Jardine_2021_Fetal_BM` | `pre pro B progenitor` | `Pre-Pro-B` | 248 | 248 | 0 | Excluded in Phase 6 (`unknown_stage_policy="exclude"` drops non-12-stage `Pre-Pro-B`) |
| `Jardine_2021_Fetal_BM` | `pro B progenitor` | `Pro-B` | 366 | 366 | 366 | Exact match |
| `Jardine_2021_Fetal_BM` | `pre B progenitor` | `Pre-B (unsplit)` | 2,241 | 2,241 | 0 | Excluded in Phase 6 (`Pre-B (unsplit)` not in 12 canonical stages) |
| `Jardine_2021_Fetal_BM` | `immature B cell` | `Immature B` | 403 | 403 | 403 | Exact match |
| `Jardine_2021_Fetal_BM` | `naive B cell` | `Mature Naive B` | 249 | 249 | 249 | Exact match |
| **Jardine Subtotal** | **5 source stages** | — | **3,507** | **3,507** | **1,018** | **-2,489 cells in Phase 6** |
| `King_2021_Tonsil` | `Naive` | `Mature Naive B` | 6,397 | 6,397 | 6,397 | `4,780` Total + `1,617` MBC_enriched |
| `King_2021_Tonsil` | `Activated` | `Activated B` | 1,143 | 1,143 | 1,143 | `1,108` Total + `35` MBC_enriched |
| `King_2021_Tonsil` | `preGC` | `Pre-GC` | 599 | 599 | 0 | Excluded in Phase 6 (`Pre-GC` not in 12 canonical stages: `591` Total + `8` MBC_enriched) |
| `King_2021_Tonsil` | `GC`, `DZ GC`, `LZ GC`, `Cycling`, `FCRL2/3high GC` | `Germinal Center B` | 12,584 | 12,584 | 12,584 | `12,409` Total + `175` MBC_enriched |
| `King_2021_Tonsil` | `MBC`, `MBC FCRL4+` | `Memory B` | 3,232 | 3,232 | 3,232 | `3,220` Total + `12` MBC_enriched |
| `King_2021_Tonsil` | `prePB` | `Pre-PB` | 189 | 189 | 0 | Excluded in Phase 6 (`Pre-PB` not in 12 canonical stages: `183` Total + `6` MBC_enriched) |
| `King_2021_Tonsil` | `Plasmablast` | `Plasmablast` | 1,584 | 1,584 | 1,584 | `1,505` Total + `79` MBC_enriched |
| **King Subtotal** | **12 source stages** | — | **25,728** | **25,728** | **24,940** | **-788 cells in Phase 6** (`23,796` Total + `1,932` MBC_enriched in H5AD/9C) |
| `GSE182434_Tonsil_T2` | `Plasma cells` | `Plasma Cell` | 20 | 0 | 20 | Added in Phase 6 only (from `gse182434_lbcl_reconstructed.h5ad`) |

- **Authoritative Table:** `results/phase9c_normal_bcell_atlas/target_gene_rna_summary.csv` (paired with `dataset_stage_composition.csv`, `donor_level_rna_summary.csv`, and `jardine_target_adt_summary.csv`) is the authoritative, zero-loss developmental reference table for Jardine 2021 (`3,507` cells) and King 2021 (`25,728` cells). `results/tables/phase6_bcell_development_rna_summary.csv` is the 12-stage canonical subset currently consumed by `src/generate_report.py` and `src/visualize.py` (`phase8_04`), and omits `3,277` transitional B-lineage cells (`2,489` Jardine + `788` King).

---

## Q4. Overlap and Independence

- **Dataset Pairs Sharing Patients or Cells:**
  1. **`GSE130116` ↔ `GSE153358`** (both under SuperSeries `GSE134759`): Share patients **`ETV003`** (`13,570` cells in `GSE153358`) and **`PH002`** (`11,472` cells in `GSE153358`), totaling **`25,042` overlapping-donor cells** (`58.8%` of `GSE153358`). `GSE153358` is strictly a complementary RNA+ADT cohort and is excluded from primary totals.
  2. **`GSE182434` (LBCL primary) ↔ `GSE182434_Tonsil_T2` (Phase 6 reference):** Share the same GEO accession (`GSE182434`) and H5AD parent (`gse182434_lbcl_reconstructed.h5ad`), but share **0 donors and 0 cells** (`DLBCL002/007/008/111` vs. `T2`).
  3. **Phase 6 (`phase6_bcell_development_*`) ↔ Phase 9C (`results/phase9c_normal_bcell_atlas/`):** Share the exact same `Jardine 2021` (`3,507` cells) and `King 2021` (`25,728` cells) reconstructed H5ADs.
- **Independent Primary Counts (Excluding Complementary, Case-Study, and Stage 4 Reference Cohorts):**
  - **Primary Disease Analyses (`GSE182434` + `GSE130116` + `GSE32018`):**
    - **Independent Donors / Bulk Samples:** `4` (`GSE182434` DLBCL) + `11` (`GSE130116`: `7` B-ALL + `4` healthy BM) + `37` (`GSE32018`: `24` MCL + `13` controls) = **`52`** independent donors/samples.
    - **Independent Single Cells:** `3,353` (`GSE182434` malignant B) + `28,073` (`GSE130116` B-lineage) = **`31,426`** independent single cells (plus `37` bulk microarray samples).
  - **Primary Normal B-Cell Reference (`Jardine 2021` + `King 2021` + `GSE182434_Tonsil_T2`):**
    - **Independent Donors:** `7` (`King 2021`) + `1` (`GSE182434_Tonsil_T2`) + `1` pooled fetal BM stratum (`Jardine 2021`, `donor_id='pooled'`; true individual donor count `UNVERIFIED`) = **`8` individual donors + `1` pooled stratum**.
    - **Independent Reference Cells:** `3,507` (`Jardine`) + `25,728` (`King`) + `20` (`T2` Plasma Cells) = **`29,255`** unique cells (`25,978` in the Phase 6 12-stage subset).

---

## Q5. Master Count Table & Totals

| Accession | Disease / Context | Stratum | Assay | Cells | Bulk Samples | Donors | Sorting Fraction | Role | Independent (Primary) | Source File |
| :--- | :--- | :--- | :--- | ---: | ---: | ---: | :--- | :--- | :--- | :--- |
| `GSE130116` | R/R B-ALL | Phase 4 paired DX+REL pseudobulk (`ETV001–005`, `PH001–002`) | scRNA | 18,881 | 0 | 7 | `1:5_CD19+_to_CD19-CD45+` | primary | True | `results/tables/phase4_rr_ball_pseudobulk_counts.csv` |
| `GSE130116` | R/R B-ALL | Phase 5 B-ALL (`11,020` DX + `7,861` REL + `6,528` REM) + Healthy BM (`2,664`) | scRNA | 28,073 | 0 | 11 | `1:5_CD19+_to_CD19-CD45+` / `CD45+` | primary | True | `results/tables/phase5_rna_detection_summary.csv` |
| `GSE130116` | R/R B-ALL | Non-B-lineage cells removed from `159,703` full GEO cohort | scRNA | 131,630 | 0 | 11 | `1:5_CD19+_to_CD19-CD45+` / `CD45+` | excluded | False | `data/processed/gse130116_rr_ball_bcells_reconstructed.h5ad` |
| `GSE182434` | LBCL | Malignant B cells (`ABC` `2,526` [`n=3`], `GCB` `827` [`n=1`]) | scRNA | 3,353 | 0 | 4 | `CD19+CD20+` (`3,323`) / `CD19-CD20-` (`30`) | primary | True | `data/processed/gse182434_lbcl_malignant_bcells_reconstructed.h5ad` |
| `GSE182434` | Normal Tonsil `T2` | Phase 6 Normal Tonsil `T2` Plasma Cells | scRNA | 20 | 0 | 1 | `CD19+CD20+` | reference | True | `results/tables/phase6_bcell_development_rna_summary.csv` |
| `GSE182434` | LBCL / FL / `T2` | Excluded FL/tFL (`10,219`) + non-malignant DLBCL (`11,015`) + non-plasma `T2` (`3,809`) | scRNA | 25,043 | 0 | 8 | `CD19+CD20+` & `CD19-CD20-` | excluded | False | `data/processed/gse182434_lbcl_reconstructed.h5ad` |
| `GSE32018` | MCL | Bulk Agilent microarray (`24` MCL + `7` LN + `6` tonsil; `90` other B-NHL excluded) | bulk | 0 | 37 | 37 | `unsorted_bulk_tissue` | primary | True | `data/processed/gse32018_mcl_bulk_reconstructed.h5ad` |
| `Jardine_2021_Fetal_BM` | Normal B dev. | Phase 9C & H5AD B-lineage (`1,018` in Phase 6; `2,489` unsplit omitted; `5,471` non-B excluded) | CITE-seq | 3,507 | 0 | 1 (`pooled`) | `not_applicable` | reference | True | `data/processed/jardine2021_fetal_bm_blineage_reconstructed.h5ad` |
| `King_2021_Tonsil` | Normal B dev. | Phase 9C & H5AD Tonsil B (`23,796` Total + `1,932` MBC; `24,940` in Phase 6; `788` omitted) | scRNA | 25,728 | 0 | 7 | `Total` & `MBC_enriched` | reference | True | `data/processed/king2021_tonsil_bcells_reconstructed.h5ad` |
| `GSE153358` | R/R B-ALL | Complementary CITE-seq (`9,436` B + `33,185` non-B; `25,042` overlap `ETV003`/`PH002`) | CITE-seq | 42,621 | 0 | 4 | `1:5_CD19+_to_CD19-CD45+` | complementary | False | `results/tables/stage4_gse153358_ball_rna_adt_summary.csv` |
| `GSE303064` | MCL | Complementary unsorted whole-sample scRNA (`59,384` P + `65,819` R; `20` samples) | scRNA | 125,203 | 0 | 11 | `unsorted_whole_sample_no_author_cell_labels` | complementary | False | `results/tables/stage4_gse303064_mcl_primary_targets_summary.csv` |
| `ROIDER_2020_HEIDATA` | LBCL | Complementary unsorted nodal DLBCL (`9,373`) + `rLN` (`6,841`) | scRNA | 16,214 | 0 | 6 | `unsorted_lymph_node` | complementary | False | `results/tables/stage4_roider2020_dlbcl_rln_summary.csv` |
| `GSE132509` | Pediatric B-ALL / BM | Diagnosis B-ALL (`26,339`) + Healthy `PBMMC` (`6,897`); `5,686` `PRE-T` excluded | scRNA | 33,236 | 0 | 9 | `unsorted_ficoll_bm` | reference | False | `results/tables/stage4_gse132509_pediatric_ball_and_healthy_summary.csv` |
| `GSE153697` | Post-CAR-T B-ALL | `n=1` patient hashed `T1`/`T2` `CD19+`/`CD19-` (`524`+`1,189`+`764`+`442`) | scRNA | 2,919 | 0 | 1 | `CD19pos` & `CD19neg` hashed | case_study | False | `results/tables/stage4_gse153697_post_cart_case_summary.csv` |
| `GSE184031` | MCL TME | `CD19`-depleted PBMCs (`4` Stage IV MCL patients) | scRNA | 5,849 | 0 | 4 | `CD19_depleted_PBMC` | excluded | False | `config/dataset_manifest.yaml` |

### Summary Totals

- **All unique cells in active analysis tables (`primary + complementary + reference + case_study`):** **`280,874`** single cells (`31,426` primary disease + `29,255` primary normal reference [Phase 9C + `T2`] + `184,038` complementary + `36,155` Stage 4 reference/case study) + **`37`** bulk microarray samples. *(Note: Phase 5 `donor_metrics` stacks `5` thresholds, yielding `157,130` row-summed `CD19` cells = `5 × 31,426`; Phase 6 canonical summary retains `25,978` normal reference cells.)*
- **Independent primary disease cells & donors:** **`31,426`** single cells (`+ 37` bulk samples) across **`52`** independent donors/samples. (Adding primary normal references brings total independent primary cells to **`60,681`** across **`60` individual donors + `1` pooled fetal BM pool**.)
- **Excluded cells (with reasons):** **`173,679`** cells explicitly excluded across cohorts (`131,630` `GSE130116` non-B cells; `25,043` `GSE182434` FL/tFL, non-malignant DLBCL, and non-plasma `T2` cells; `5,471` `Jardine 2021` non-B cells from `8,978` source; `5,686` `GSE132509` `PRE-T` ALL cells; `5,849` `GSE184031` `CD19`-depleted PBMCs), plus **`3,277`** transitional normal B cells omitted from Phase 6 (`2,489` Jardine + `788` King), **`90`** non-MCL B-NHL bulk samples in `GSE32018`, and `CELLXGENE_BONEMARROWMAP` (excluded by owner policy).

---

## Q6. Sequences and Variants

Confirmed from `data/processed/genoqc_sequence_metrics.csv`, `results/tables/phase7_transcript_integrity_qc.csv`, `results/tables/phase7_alphamissense_total_audit.csv`, `results/tables/phase7_variant_impact_summary.csv`, and the `.csv.gz` variant files under `data/raw/reference/`:

| Target | mRNA RefSeq (`bp`) | CDS RefSeq (`bp`) | Protein (`aa`, Status) | AlphaMissense Rows (`v1_AFDB_v4`) | AlphaGenome AVI Rows (`AG1`, `sdk==2.1.0`) | Variant Origin & Evidence Status |
| :--- | :--- | :--- | :--- | ---: | ---: | :--- |
| `CD19` | `NM_001770.6` (`1,918`) | `NM_001770.6_CDS` (`1,671`) | `NP_001761.3` (`556`, `EXACT_MATCH`) | 10,564 | 3,000 | `is_theoretically_enumerated=True`; `is_observed_human_or_tumor_variant=False` |
| `MS4A1` (`CD20`) | `NM_152866.3` (`3,556`) | `NM_152866.3_CDS` (`894`) | `NP_690605.1` (`297`, `EXACT_MATCH`) | 5,643 | 3,000 | `is_theoretically_enumerated=True`; `is_observed_human_or_tumor_variant=False` |
| `CD22` | `NM_001771.4` (`3,274`) | `NM_001771.4_CDS` (`2,544`) | `NP_001762.2` (`847`, `EXACT_MATCH`) | 16,093 | 3,000 | `is_theoretically_enumerated=True`; `is_observed_human_or_tumor_variant=False` |
| **Total** | **3 MANE Select mRNAs** | **3 MANE Select CDSs** | **3 Proteins (`1,700 aa`)** | **32,300** | **9,000** | **Theoretically enumerated only; `0` observed tumor variants** |

- Verified gzipped data-row counts: `phase7_alphamissense_three_targets_variants.csv.gz` = **`32,300`** rows; `phase7_alphagenome_input_variants.csv.gz` = **`9,000`** rows; `phase7_alphagenome_avi_variant_scores.csv.gz` = **`9,000`** rows. (Legacy 11-target AlphaMissense audit total = `82,593`.)

---

## Discrepancies That Change a Reported Number

| File | Current Value | Correct Value | Explanation |
| :--- | :--- | :--- | :--- |
| `results/tables/phase6_bcell_development_rna_summary.csv` & `results/reports/cartatlas_three_target_scientific_report.md` (Sec. 4) | Jardine `1,018` cells; King `24,940` cells | Jardine `3,507` cells; King `25,728` cells (in `results/phase9c_normal_bcell_atlas/`) | Phase 6 uses `unknown_stage_policy="exclude"`, dropping `2,489` Jardine (`Pre-Pro-B`, `Pre-B (unsplit)`) and `788` King (`Pre-GC`, `Pre-PB`) cells. |
| `results/reports/cartatlas_three_target_scientific_report.md` (Sec. 3, line 54) | `GSE132509` `cell_count` = `3.892e+04` (`38,922`) | `33,236` retained cells (`26,339` B-ALL + `6,897` healthy `PBMMC`) | `38,922` includes `5,686` `PRE-T` cells that were excluded before Stage 4 analysis. |
| `data/processed/gse130116_rr_ball_bcells_reconstructed.h5ad` (`uns["source_provenance"]["retained_cell_count"]`) | `159703` | `28073` (actual `n_obs` of the B-lineage H5AD) | Subset provenance inherited the parent full-cohort `retained_cell_count` (`159,703`) instead of updating to `28,073`. |
| `results/tables/phase4_lbcl_descriptive_summary.csv` vs `results/tables/phase5_rna_detection_summary.csv` | Phase 4: `ABC=2,526`, `GCB=827` | Phase 5: `ABC=2,498` (`CD19+CD20+`) + `28` (`CD19-CD20-`); `GCB=825` + `2` | Phase 4 pools the `30` `CD19-CD20-` malignant B cells within COO; Phase 5 separates sorting fractions. |
| `results/tables/phase5_rna_detection_donor_metrics.csv` (naive column sum caveat) | Naive `sum(total_cells)` on `CD19` rows = `140,365` (`GSE130116`), `16,765` (`GSE182434`) | `28,073` (`GSE130116`), `3,353` (`GSE182434`) per single `(detection_basis, detection_threshold)` slice | Table stacks `5` detection configurations per stratum (`5 × 28,073` and `5 × 3,353`). |
