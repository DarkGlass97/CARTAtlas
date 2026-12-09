# Phase 9C-1 — Normal B-Cell Developmental Atlas Integration Design

**Repository:** `/Users/kayfur9705/bioinfo/projects/CARTAtlas`  
**Branch:** `phase9-release-remediation`  
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`  
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` ONLY  
**Phase Type:** Read-Only Design Audit  
**Readiness Verdict:** `READY_WITH_CONDITIONS`

---

## 1. Current Integration Architecture (`src/development_atlas.py`)

`src/development_atlas.py` currently implements normal B-cell developmental profiling (`profile_bcell_development`, `normalize_input_data`, `_extract_embedded_adt`, `_slice_reference_h5ad_three_targets`, `generate_phase6_bcell_development_outputs`) using hardcoded stage maps (`JARDINE_STAGE_MAP`, `KING_STAGE_MAP`) and direct file-loading paths.

Key architectural defects identified in the current code:

1. **Legacy-source bypasses:** `generate_phase6_bcell_development_outputs` loads raw source H5AD files directly (`data/raw/bcell_reference/jardine2021_fetal_bm_citeseq.h5ad` at line 831; `data/raw/bcell_reference/king2021_tonsil_bcells.h5ad` at line 856) and loads a legacy atlas file (`data/processed/gse182434_normal_bcell_atlas.h5ad` at line 880) instead of reading the Phase 9B reconstructed H5ADs with verified data contracts.
2. **Stage exclusions in `JARDINE_STAGE_MAP` (lines 51–55):** Only three of five B-lineage stages are mapped (`pro B progenitor` to `Pro-B`, `immature B cell` to `Immature B`, `naive B cell` to `Mature Naive B`). `pre B progenitor` (2,241 cells) and `pre pro B progenitor` (248 cells) are omitted, dropping 2,489 of 3,507 B-lineage cells (70.97%).
3. **Stage exclusions in `KING_STAGE_MAP` (lines 57–68):** `preGC` (599 cells) and `prePB` (189 cells) are omitted, dropping 788 cells.
4. **Silent sorting-fraction pooling (`profile_bcell_development`, lines 420–423):** Grouping uses `["_source_dataset", tissue_col, "_age_group", stage_col, donor_col]` with no `sorting_fraction` column, silently pooling King's `*_Total` (23,796 cells) and `*_MBC` (1,932 cells) per donor.
5. **Broken ADT extraction (`_extract_embedded_adt`, lines 146–154 & line 813):** Line 813 calls `_extract_embedded_adt(adata[keep_mask])` *after* observation slicing, and `_extract_embedded_adt` only checks `adata.obsm["protein"]` or `adata.obsm["adt"]`—ignoring raw `uns["antibody*"]` and ignoring `obsm["adt_raw_counts"]` in the reconstructed Jardine H5AD.
6. **RNA detection layer mismatch (line 368):** `generate_phase6_bcell_development_outputs` passes `layer=None` to `profile_bcell_development`, evaluating `vals > 0.0` on `adata.X` (`log1p_normalized`) rather than `layers["raw_counts"]`.

---

## 2. Existing Legacy-Source Bypasses

| Location (`src/development_atlas.py`) | Current Behavior | Required Target (Phase 9C-2) |
|---|---|---|
| Line 831 | Reads `data/raw/bcell_reference/jardine2021_fetal_bm_citeseq.h5ad` | Read `data/processed/jardine2021_fetal_bm_blineage_reconstructed.h5ad` |
| Line 856 | Reads `data/raw/bcell_reference/king2021_tonsil_bcells.h5ad` | Read `data/processed/king2021_tonsil_bcells_reconstructed.h5ad` |
| Line 880 | Reads legacy `data/processed/gse182434_normal_bcell_atlas.h5ad` (Tonsil T2 `n=20` Plasma cells, CD19+/CD20+ FACS-sorted) | Retain as explicitly labeled FACS-sorted reference or replace with `gse182434_lbcl_reconstructed.h5ad` stratified by population |
| Line 813 & 146–154 | `_extract_embedded_adt` checks `obsm["protein"]` / `obsm["adt"]` only | Read `obsm["adt_raw_counts"]` and `obsm["adt"]` from reconstructed Jardine H5AD |
| Line 368 | `layer=None` (`adata.X` log1p_normalized) | Use `layers["raw_counts"]` for RNA detection (`detected_cells`), keeping `X` for normalized intensity summaries |

---

## 3. Jardine and King Reconstructed Object Validation

All three reconstructed normal reference H5ADs passed Phase 9B post-implementation verification with zero count mismatches and valid 10-field Data Contracts (`src/qc/data_contract.py`):

| Reconstructed File | Shape (Cells x Features) | Layers | `obsm` Keys | Contract Accession & Scale | Gene ID Type |
|---|---|---|---|---|---|
| `data/processed/jardine2021_fetal_bm_citeseq_reconstructed.h5ad` | `(8978, 35469)` | `raw_counts` | `adt`, `adt_raw_counts` | `JARDINE_2021_FETAL_BM_ATLAS` (`log1p_normalized`) | `Ensembl_gene_id` |
| `data/processed/jardine2021_fetal_bm_blineage_reconstructed.h5ad` | `(3507, 35469)` | `raw_counts` | `adt`, `adt_raw_counts` | `JARDINE_2021_FETAL_BM_ATLAS` (`log1p_normalized`) | `Ensembl_gene_id` |
| `data/processed/king2021_tonsil_bcells_reconstructed.h5ad` | `(25728, 19517)` | `raw_counts` | None | `KING_2021_TONSIL_ATLAS` (`log1p_normalized`) | `Ensembl_gene_id` |

- **Jardine ADT Channels:** Exactly 3 target channels (`['CD19', 'CD20', 'CD22']`), row-aligned (`ALIGN_EQ=True`) with RNA observations in both full and B-lineage objects.
- **Feature Overlap:** Jardine has 35,469 features and King has 19,517 features; 19,275 features are shared, 16,194 are Jardine-only, and 242 are King-only.
- **Target Gene Presence:** All three approved targets are present in both datasets (`CD19` / `ENSG00000177455`, `MS4A1` / `ENSG00000156738`, `CD22` / `ENSG00000012124`).

---

## 4. Complete Source-Stage Inventory

### 4.1 Jardine 2021 (Fetal Bone Marrow, 3,507 B-lineage of 8,978 total cells)

| Source Annotation | Cell Count | % of B-Lineage (n=3,507) | Current `JARDINE_STAGE_MAP` Status |
|---|---|---|---|
| `pre pro B progenitor` | 248 | 7.07% | Dropped (omitted) |
| `pro B progenitor` | 366 | 10.44% | Mapped to `Pro-B` |
| `pre B progenitor` | 2,241 | 63.90% | Dropped (omitted) |
| `immature B cell` | 403 | 11.49% | Mapped to `Immature B` |
| `naive B cell` | 249 | 7.10% | Mapped to `Mature Naive B` |
| Non-B-lineage (27 myeloid/erythroid/stromal/NK/T types) | 5,471 | Excluded from B-lineage subset | Excluded |

### 4.2 King 2021 (Pediatric Tonsil, 25,728 cells across 7 donors)

| Source Annotation | Cell Count | Current `KING_STAGE_MAP` Status |
|---|---|---|
| `Naive` | 6,397 | Mapped to `Mature Naive B` |
| `Activated` | 1,143 | Mapped to `Activated B` |
| `preGC` | 599 | Dropped (omitted) |
| `GC` | 3,720 | Mapped to `Germinal Center B` |
| `DZ GC` | 1,857 | Mapped to `Germinal Center B` |
| `LZ GC` | 599 | Mapped to `Germinal Center B` |
| `Cycling` | 6,298 | Mapped to `Germinal Center B` |
| `FCRL2/3high GC` | 110 | Mapped to `Germinal Center B` |
| `MBC` | 2,108 | Mapped to `Memory B` |
| `MBC FCRL4+` | 1,124 | Mapped to `Memory B` |
| `prePB` | 189 | Dropped (omitted) |
| `Plasmablast` | 1,584 | Mapped to `Plasmablast` |

---

## 5. Proposed Stage Crosswalk with Confidence and Evidence

| Dataset | Source Label | Proposed Standardized Stage | Mapping Confidence | Biological & Provenance Rationale |
|---|---|---|---|---|
| Jardine 2021 | `pre pro B progenitor` | `Pre-Pro-B` | High | Direct 1:1 source label for earliest B-lineage progenitor (248 cells) |
| Jardine 2021 | `pro B progenitor` | `Pro-B` | High | Direct 1:1 source label (366 cells) |
| Jardine 2021 | `pre B progenitor` | `Pre-B (unsplit)` | Medium (dataset-specific) | Source does not split Large vs. Small Pre-B (2,241 cells); must not be forced into split labels |
| Jardine 2021 | `immature B cell` | `Immature B` | High | Direct 1:1 source label (403 cells) |
| Jardine 2021 | `naive B cell` | `Mature Naive B` | Medium (cross-tissue) | Shares `Mature Naive B` label conceptually with King `Naive`, but fetal BM vs. pediatric tonsil must remain separated in reporting |
| Jardine 2021 | 27 non-B-lineage labels | `non_b_lineage_other` | High | Excluded from B-lineage subset (5,471 cells); retained only in full object |
| King 2021 | `Naive` | `Mature Naive B` | High | Direct tonsil naive B-cell label (6,397 cells) |
| King 2021 | `Activated` | `Activated B` | High | Direct tonsil activated B-cell label (1,143 cells) |
| King 2021 | `preGC` | `Pre-GC` | High (dataset-specific) | Distinct tonsillar pre-germinal center transition (599 cells); preserve rather than dropping |
| King 2021 | `GC`, `DZ GC`, `LZ GC`, `Cycling`, `FCRL2/3high GC` | `Germinal Center B` | High (grouped) / Fine-grained optional | Retain fine-grained source label alongside grouped `Germinal Center B` (12,584 cells total) |
| King 2021 | `MBC`, `MBC FCRL4+` | `Memory B` | High (grouped) | Retain fine-grained source label (`MBC` vs. `MBC FCRL4+`) alongside grouped `Memory B` (3,232 cells total) |
| King 2021 | `prePB` | `Pre-PB` | High (dataset-specific) | Distinct tonsillar pre-plasmablast transition (189 cells); preserve rather than dropping |
| King 2021 | `Plasmablast` | `Plasmablast` | High | Direct tonsil plasmablast label (1,584 cells) |

---

## 6. Donor, Tissue, and Age/Source Handling

- **No Unqualified Pooling:** Jardine 2021 (fetal bone marrow, `age = fifth LMP month stage`, `donor_id = 'pooled'`) and King 2021 (pediatric tonsil, 7 donors `BCP2`–`BCP9`, ages 3, 5, 6, 9) must **never** be pooled into a single unqualified developmental trajectory.
- **Single/Pooled Donor Guardrail:** Jardine's `donor_id = 'pooled'` represents a pooled/single-unit fetal sample and must not be reported as a multi-donor population estimate (`donor_count = 1 (pooled)`).
- **Missing Stages:** Stages not present in a dataset (e.g., `Germinal Center B` in fetal bone marrow, or `Pro-B`/`Pre-B` in pediatric tonsil) must be explicitly recorded as `not_sampled_in_dataset`, never zero-filled.
- **GSE132509:** Remains `pending_download` / `reference_only` and must not be activated or pooled as a developmental trajectory without validated source ingestion.

---

## 7. King Sorting-Fraction Strategy

King 2021 contains two distinct sorting fractions across its 7 donors (`BCP2`–`BCP9`):
- `*_Total` (23,796 cells across all 7 donors; `BCP2` has `Total` only with 1,353 cells)
- `*_MBC` / `MBC_enriched` (1,932 cells across 6 donors; missing in `BCP2`)

**Required Design:**
1. Preserve both the verbatim sample/sorting label (`*_Total`, `*_MBC`) and the standardized `sorting_fraction` (`Total`, `MBC_enriched`).
2. Include `sorting_fraction` in all `groupby` keys in `profile_bcell_development`.
3. Never pool `Total` and `MBC_enriched` cells for stage proportions or target-expression summaries.
4. Report `Total` as the primary unbiased tonsillar B-cell reference and `MBC_enriched` as a separate enrichment-biased stratum, noting `BCP2` lacks `MBC_enriched`.

---

## 8. Jardine ADT Integration Strategy

1. **Source Layers:** Read `obsm["adt_raw_counts"]` (raw integer CITE-seq ADT counts) and `obsm["adt"]` (background-normalized ADT values) directly from `jardine2021_fetal_bm_blineage_reconstructed.h5ad`.
2. **Strict 3-Target Scope:** Restrict ADT reporting strictly to `['CD19', 'CD20', 'CD22']` (note `CD20` corresponds to gene `MS4A1`).
3. **Separate Evidence Reporting:** Report RNA (`layers["raw_counts"]` detection and `X` normalized expression) and ADT protein (`obsm["adt_raw_counts"]` and `obsm["adt"]`) in separate columns/tables. Do not infer surface-protein abundance in King 2021 (which has 0 ADT channels) from RNA alone; mark King ADT fields as `not_measured_in_dataset`.

---

## 9. Recommended Atlas Data Model

Keep Jardine (`(3507, 35469)` B-lineage / `(8978, 35469)` full) and King (`(25728, 19517)`) as **separate source-specific reconstructed AnnData objects** referenced by a higher-level atlas manifest and shared stratified analysis functions.

**Do NOT concatenate the AnnData matrices** because:
1. Feature spaces differ substantially (`19,275` shared, `16,194` Jardine-only, `242` King-only).
2. Modalities differ (Jardine includes CITE-seq ADT `obsm['adt_raw_counts']` and `obsm['adt']`; King has RNA only).
3. Biological and technical contexts differ (fetal bone marrow pooled donor vs. pediatric tonsil 7 donors with `Total` vs. `MBC_enriched` sorting).

---

## 10. Donor-Aware Summary Strategy

- **King 2021:** Compute per-donor, per-`sorting_fraction`, per-stage metrics first (`detected_cells`, `total_cells`, `fraction_cells_with_detected_transcript`, mean/median normalized expression), then summarize across donors (`n_donors` per stratum, median and IQR across donors) so high-cell-count donors do not dominate cell-pooled averages.
- **Jardine 2021:** Report cell-level and stage-level summaries explicitly flagged as `donor_id='pooled'` (`n_donors = 1 (pooled)`), without cross-donor variance or population-level statistical inference.

---

## 11. Disease Comparison Boundaries

| Disease Dataset | Assay & Scale | Validated Boundary for Normal Reference Comparison |
|---|---|---|
| `GSE130116` (R/R B-ALL) | scRNA-seq (`raw_counts` + `log1p_normalized`), `CD19+` vs. `CD19-/CD45+` sorted fractions | Compare qualitatively/descriptively with fetal BM `Pro-B`/`Pre-B` context; keep sorting fractions separate; do not pool into a single inferential model across studies |
| `GSE182434` (LBCL: DLBCL & FL) | scRNA-seq (`raw_counts` + `log1p_normalized`), `CD19/CD20`-enriched | Compare descriptively with King `Germinal Center B` / `Memory B` tonsil context; flag `CD19/CD20` sorting bias and separate DLBCL vs. FL |
| `GSE32018` (MCL) | Bulk Agilent microarray (`log2_ratio_normalized`, no `raw_counts`) | **Prohibited** from direct numerical mean/fold-change comparison against scRNA-seq normal references; use within-study LN/tonsil controls only |

---

## 12. Required Code Changes for Phase 9C-2

1. Update `src/development_atlas.py` to load `data/processed/jardine2021_fetal_bm_blineage_reconstructed.h5ad` and `data/processed/king2021_tonsil_bcells_reconstructed.h5ad` (eliminating raw/legacy bypasses).
2. Update `JARDINE_STAGE_MAP` to retain all 5 B-lineage stages (`pre pro B progenitor`, `pro B progenitor`, `pre B progenitor` -> `Pre-B (unsplit)`, `immature B cell`, `naive B cell`).
3. Update `KING_STAGE_MAP` to retain all 12 stages including `preGC` -> `Pre-GC` and `prePB` -> `Pre-PB`, while preserving original fine-grained labels.
4. Update `profile_bcell_development` to stratify by `sorting_fraction` (when present) and compute RNA detection from `layers["raw_counts"]` while keeping normalized expression from `X`.
5. Update `_extract_embedded_adt` (and callers) to read `obsm["adt_raw_counts"]` and `obsm["adt"]` for `['CD19', 'CD20', 'CD22']` only, and clearly mark King ADT metrics as `not_measured_in_dataset`.
6. Update donor-level summary outputs to separate King `Total` vs. `MBC_enriched` and flag Jardine as `pooled`.

---

## 13. Tests Needed for Integration

Add deterministic offline unit tests covering:
1. Loading reconstructed Jardine and King objects and verifying 10-field Data Contracts.
2. Stage-mapping completeness: all 5 Jardine B-lineage stages (including `pre pro B progenitor` and `pre B progenitor`) and all 12 King stages (including `preGC` and `prePB`) are retained with zero unmapped B-lineage cells.
3. Sorting-fraction stratification: King `Total` and `MBC_enriched` are never pooled in `profile_bcell_development`.
4. Raw-count detection vs. normalized expression: `detected_cells` uses `layers["raw_counts"] > 0` while normalized summaries use `X`.
5. Jardine ADT extraction: reads `obsm["adt_raw_counts"]` and `obsm["adt"]` for `CD19`, `CD20`, `CD22` only, and King reports `not_measured_in_dataset`.
6. Strict 3-target enforcement: no non-target gene or ADT channel enters atlas outputs.

---

## 14. Open Scientific Decisions and Risks

1. **King Fine-Grained vs. Grouped GC/MBC Reporting:** Decide whether primary tables report the 12 fine-grained King labels (`DZ GC`, `LZ GC`, `Cycling`, `FCRL2/3high GC`, `MBC`, `MBC FCRL4+`) alongside the 8 grouped stages (`Germinal Center B`, `Memory B`) or as separate companion tables.
2. **Legacy `gse182434_normal_bcell_atlas.h5ad` Disposition:** Confirm whether the `n=20` FACS-sorted tonsil plasma-cell subset from GSE182434 should remain as a supplemental plasma-cell note (with explicit FACS-bias flag) or be excluded from the core Jardine+King normal atlas.
3. **Jardine `Pre-B (unsplit)` Interpretation:** Because fetal BM `pre B progenitor` (2,241 cells) is not split into Large vs. Small Pre-B, any developmental interpretation must note that CD19/MS4A1/CD22 dynamics across Pre-B sub-stages cannot be resolved from Jardine alone.
