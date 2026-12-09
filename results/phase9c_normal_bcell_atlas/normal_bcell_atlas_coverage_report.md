# Normal B-Cell Developmental Atlas Coverage and Limitations Report

- **Biological Target Scope:** CD19, MS4A1, CD22 (ADT: CD19, CD20, CD22)
- **Matrix Concatenation:** False (Jardine 2021 and King 2021 kept as separate source-specific AnnData objects)
- **Batch Correction:** False
- **Jardine 2021 Observations:** 3507 B-lineage cells across 5 source stages (`donor_id='pooled'`, fetal bone marrow)
- **King 2021 Observations:** 25728 cells across 12 source stages and 7 donors (pediatric tonsil)
- **King Sorting Fractions:** `Total` (23796 cells) and `MBC_enriched` (1932 cells) stratified separately
- **King Paired Fraction Eligibility:** 6 eligible donors (BCP3, BCP4, BCP5, BCP6, BCP8, BCP9); `BCP2` excluded from paired comparisons (`BCP2_Total` only, 1353 cells)
- **RNA Detection Rule:** Computed strictly from `layers['raw_counts'] > 0`; normalized `X` (`log1p_normalized`) reported separately
- **ADT Coverage:** Jardine 2021 provides `obsm['adt_raw_counts']` and `obsm['adt']` for CD19, CD20, CD22; King 2021 is `not_measured_in_dataset` (no zero imputation)
- **Clinical & Epitope Limitations:** Neither RNA detection nor ADT signal proves clinical surface antigen positivity or CAR-accessible epitope density; RNA non-detection does not prove antigen loss.
