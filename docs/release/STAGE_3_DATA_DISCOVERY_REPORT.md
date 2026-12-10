# CARTAtlas — Stage 3: Evidence-Guided Dataset Discovery & Data Adequacy Assessment

**Assessment Date:** `2026-12-10`  
**Amended:** `2026-12-10` (Final Dataset Selection Amendment)  
**Branch:** `release/r1`  
**Primary Biological Targets:** `CD19`, `MS4A1` (`CD20`), `CD22`  
**Conditional Secondary Expression Layer Candidates:** `TNFRSF13C` (`BAFF-R`), `CD79B`, `ROR1`, `CD37`  
**Supporting Artifacts:**
- [`docs/release/stage3_dataset_inventory.csv`](stage3_dataset_inventory.csv) (`20` datasets inventoried)
- [`docs/release/stage3_target_data_eligibility.csv`](stage3_target_data_eligibility.csv) (`21` disease × target eligibility pairs)
- [`docs/release/stage3_dataset_selection_matrix.csv`](stage3_dataset_selection_matrix.csv) (`20` transparent non-numeric evaluations)
- [`docs/release/stage3_search_strategy.md`](stage3_search_strategy.md) (repositories, exact queries, screening rules)

---

## 1. Executive Summary

Stage 3 audited all **7 existing project datasets** and screened **12 public human candidates** across NCBI GEO, CZ CELLxGENE Discover, EBI BioStudies, heiDATA (`doi:10.11588/data/VRJUNV`), and NCBI PubMed/ClinicalTrials.gov (metadata and FTP `HEAD` size verification only; zero files downloaded). Under the **Final Dataset Selection Amendment**, the Stage 4 dataset collection is finalized as follows:

1. **Core Local Reconstructed Datasets (Already Verified on Disk):** `GSE130116` (R/R B-ALL paired post-chemotherapy diagnosis/relapse), `GSE182434` (DLBCL `CD19+/CD20+` FACS-sorted scRNA-seq, `n=4` DLBCL), `GSE32018` (MCL unsorted bulk microarray, `24` MCL vs `13` LN/tonsil controls), `JARDINE_2021` (fetal BM RNA + `CD19`/`CD20`/`CD22` CITE-seq ADT, `n=1` pooled), and `KING_2021` (pediatric tonsil RNA, `n=7`, `Total` vs `MBC_enriched` stratified). `GSE184031` remains `REJECTED_WITH_REASON` (`CD19`-depleted MCL PBMCs).
2. **Approved Complementary Datasets for Stage 4 Assessment & Ingestion (`4` datasets):**
   - **`GSE153358`** (`798.2 MB` `RAW.tar` / processed raw RNA & ADT CSVs): B-ALL CITE-seq (`4` samples: `GSM4642793` `ETV003`, `GSM4642794` `MLL001`, `GSM4642795` `PH002`, `GSM4642796` `PH003`). Confirmed SubSeries of SuperSeries **`GSE134759`** alongside `GSE130116`, overlapping `ETV003` and `PH002` — therefore **not** an independent external replication cohort. Use GEO processed raw RNA/ADT tables and preserve the `1:5` `CD19+/CD19-CD45+` sorting limitation.
   - **`GSE303064`** (`355.9 MB` `GSE303064_RAW.tar`): MCL scRNA-seq + scBCR-seq (`20` samples from `11` patients, including `4` matched primary/relapse pairs: `MC3`, `MC202`, `MC205`, `MC206`). Processed GEO matrices are public; raw FASTQs require controlled access via SND (`DOI: 10.48723/kfy8-5r05`) — no raw FASTQ reconstruction will be claimed.
   - **`GSE153697`** (`52.9 MB` `GSE153697_RAW.tar`): Post-CD19 CAR-T B-ALL case study (`n=1` patient, `GSM4649254` HTO + `GSM4649255` mRNA) preserving all `4` pre/post-treatment `CD19+`/`CD19-` cell groups strictly as `n=1` descriptive evidence.
   - **`GSE132509`** (`202.1 MB` `GSE132509_RAW.tar` + annotations): Independent pediatric B-ALL diagnosis cohort (**include only `4` `ETV6-RUNX1` + `2` `HHD` B-ALL**; **exclude `2` `PRE-T` samples**; keep **`3` healthy pediatric BM `PBMMC_1..3` separate**; diagnosis-only, never relapse; fix manifest PMID `32404982` -> **`32415257`**, `DOI: 10.1038/s41598-020-64929-x`).
3. **Conditionally Approved Datasets Pending Ingestion-Time Verification (`2` datasets):**
   - **`ROIDER_2020_HEIDATA`** (`doi:10.11588/data/VRJUNV`): Verified `RELEASED`, **`CC BY 4.0`**, `15` unrestricted files (`DLBCL1–3.zip`, `rLN1–3.zip`, `AnnotationBcells.tab`, `Annotation_Tcells.tab`, `sample_sheet.tab`, total `~135.5 MB`). Use `DLBCL` and `rLN` for unsorted DLBCL comparison; keep `FL1–4` and `tFL1–2` strictly separate.
   - **`CELLXGENE_HTAN_CHOP_KMT2A`** (`748.6 MB`): `18` infant `KMT2A-r` B-ALL + `5` healthy BM controls. Keep infant `KMT2A-r` separate from other B-ALL cohorts; include only if target features, malignant B-cell annotations, patient IDs, and normal BM controls pass Stage 4 inspection.
4. **Explicitly Deferred (`1` dataset):** **`GSE309375`** (`65` CART19/CART22 B-ALL samples, `199.6 MB`) is **deferred** from primary malignant B-cell target-expression analysis due to its principal CRS/cytokine immune-response focus; inspect metadata only if residual malignant blast identification is needed later.

---

## 2. Historical Dataset Selection Rationale (Documented vs. Retrospective)

Git history (`git log --reverse`) shows all five initial cohorts (`GSE182434`, `GSE32018`, `GSE184031`, `GSE130116`, `GSE132509`) were introduced on `2026-12-08` in commit `725592b` inside `config/dataset_manifest.yaml`, while `JARDINE_2021` and `KING_2021` metadata entries were consolidated in `8d91016` and `de0291d`.

| Dataset | Documented Rationale in Repo (`config/dataset_manifest.yaml` & Git) | Retrospective Scientific Assessment |
|---|---|---|
| `GSE182434` | Selected in `725592b` as primary LBCL/DLBCL scRNA-seq cohort (`4` DLBCL: `3` ABC, `1` GCB; `3` FL excluded; `1` tonsil control `T2`). | Valid for intra-B-cell co-detection inside `CD19+/CD20+` malignant B cells, but `CD19+/CD20+` FACS sorting and `n = 1` GCB preclude prevalence or ABC-vs-GCB inference. |
| `GSE32018` | Selected in `725592b` (`GEO_2019-01-23`) for `24` MCL tumors vs `13` normal controls (`7` LN + `6` tonsil) on unsorted Agilent `GPL6480` microarrays. | Valid unsorted bulk tumor-vs-control contrast (`PMID: 21937691`), but cannot measure single-cell heterogeneity or co-expression. |
| `GSE130116` | Selected in `725592b` for matched longitudinal diagnosis/remission/relapse B-ALL (`n = 7` patients) + `4` healthy BM controls (SubSeries of `GSE134759`). | Valuable post-chemotherapy paired pseudobulk cohort (`n = 7` pairs), requiring explicit `1:5` sorting caveat and post-chemo vs post-CAR-T distinction. |
| `GSE184031` | Listed in `725592b` as MCL scRNA-seq (`4` samples), then restricted to `excluded` / `tme_only_mode` due to `CD19+` depletion. | Properly rejected for B-cell targets; MCL single-cell gap is now addressed by `GSE303064`. |
| `GSE132509` | Drafted in `725592b`, marked `pending_download` in Phase 2 (manifest still records erroneous `PMID: 32404982` instead of `32415257`). | Independent diagnosis-only pediatric ALL (`ETV6-RUNX1`, `HHD`; excluding `PRE-T`) + `n=3` separate healthy pediatric BM (`PBMMC`). |
| `JARDINE_2021` & `KING_2021` | CELLxGENE downloads for fetal BM early B-lineage + CITE-seq ADT (`Jardine`) and pediatric tonsil (`King`). | Complementary compartments that must remain separated; `Jardine` has paired RNA+ADT (`n=1` pooled), `King` has `7` donors without ADT. |

---

## 3. Existing Dataset Adequacy Audit

Empirical target non-zero detection fractions (scRNA-seq `layers["raw_counts"]` or legacy `layers["counts"] > 0`) and bulk microarray `log2`-ratio means (`GSE32018`) were verified directly from local `.h5ad` files on `2026-12-10`:

| Dataset & Stratum | Cells / Samples | `CD19` | `MS4A1` | `CD22` | `TNFRSF13C` | `CD79B` | `ROR1` | `CD37` | Decisive Adequacy & Selection Bias Assessment |
|---|---|---|---|---|---|---|---|---|---|
| **`GSE182434` DLBCL** (`DLBCL002`, `007`, `008`, `111`, `CD19+CD20+` malignant) | `3,323` (`+30` `*NB` = `3,353`) | `78.4–85.6%` | `88.7–98.0%` | `33.6–76.5%` | `15.9–42.2%` | `85.6–98.5%` | `0.1–1.1%` | `94.1–99.9%` | **`CD19+/CD20+` FACS bias:** Supports co-detection within sorted malignant DLBCL B cells (`n=4`); **cannot** estimate unbiased `CD19-`/`CD20-` prevalence or ABC-vs-GCB inference (`n=1` GCB). |
| **`GSE32018` MCL Bulk** (`24` MCL vs `13` LN/tonsil) | `24` MCL / `13` ctrl | `4.07` vs `4.88` | `6.35` vs `5.84` | `3.05` vs `2.70` | `3.19` vs `2.35` | `4.61` vs `4.49` | `+0.85` vs `-1.44` | `3.49` vs `3.38` | **Unsorted bulk:** Valid tumor-vs-control `log2` ratio contrasts (LN vs tonsil sensitivity); cannot resolve single-cell co-expression. |
| **`GSE130116` ETV6-RUNX1** (Diag / Relapse) | `9,242` / `5,560` | `46.6%` / `37.4%` | `13.7%` / `12.9%` | `29.1%` / `29.6%` | `21.0%` / `17.2%` | `82.8%` / `66.6%` | `0.1%` / `0.0%` | `59.3%` / `60.1%` | **Post-chemotherapy longitudinal:** `159,703` reconstructed cells; `1:5` `CD19+`/`CD19-CD45+` mix biases `CD19-` blast prevalence; paired `PyDESeq2` valid (`n=7` total). |
| **`GSE130116` Ph+ B-ALL** (Diag / Relapse) | `1,778` / `2,301` | `51.7%` / `37.8%` | `18.1%` / `33.2%` | `30.1%` / `31.2%` | `17.1%` / `19.9%` | `77.1%` / `81.6%` | `0.1%` / `0.5%` | `76.2%` / `75.8%` | Same sorting and post-chemotherapy caveats as above (`n=2` Ph+ limits subtype-only tests). |
| **`JARDINE_2021` Fetal BM** (`5` B-lineage stages) | `3,507` (`n=1` pooled) | `17.2–45.2%` RNA; ADT `10.2–16.7` | `5.5–98.4%` RNA; ADT `0.16–5.78` | `20.8–50.2%` RNA; ADT `3.10–8.64` | `12.0–72.7%` | `90.8–96.4%` | `1.6–20.3%` | `81.0–97.6%` | Paired RNA + CITE-seq ADT (`CD19`, `CD20`, `CD22`); `donor_id='pooled'` and unsplit `pre B progenitor` (`2,241` cells) restrict inference. |
| **`KING_2021` Pediatric Tonsil** (`Total` vs `MBC_enriched`) | `23,796` / `1,932` (`7` donors) | `49.4–85.8%` (`Total`) | `48.1–99.5%` (`Total`) | `34.2–87.4%` (`Total`) | `27.4–52.5%` (`Total`) | `62.1–94.0%` (`Total`) | `0.0–1.5%` | `59.4–98.0%` | Multi-donor (`n=7`) secondary lymphoid RNA atlas (`BCP2` Total-only); `0` ADT channels, lacks BM progenitors and `Transitional B`. |
| **`GSE184031` MCL PBMC** | `5,849` (`4` donors) | `.var` only | `.var` only | `.var` only | `.var` only | `.var` only | `.var` only | `.var` only | **`CD19`-depleted PBMCs:** Strictly rejected (`REJECTED_WITH_REASON`) for target analysis. |

---

## 4. Candidate Datasets & Confirmed Decisions

Full metadata and URLs are tabulated in [`docs/release/stage3_dataset_inventory.csv`](stage3_dataset_inventory.csv):

| Accession | Domain / Context | Publication & Verified IDs | Size (MB) | Key Verified Conditions & Decisions | Classification |
|---|---|---|---|---|---|
| **`GSE153358`** | B-ALL CITE-seq (`4` samples: `ETV003`, `MLL001`, `PH002`, `PH003`) | Witkowski et al., *Cancer Cell* 2020; `PMID: 32470390` | `798.2` (`RAW.tar` + processed CSVs) | SubSeries of SuperSeries `GSE134759` (overlaps `ETV003`, `PH002` in `GSE130116`; **not** independent replication); use processed RNA/ADT CSVs; keep `1:5` sorting caveat. | `ACCEPTED_COMPLEMENTARY` |
| **`GSE303064`** | MCL primary + relapse scRNA-seq + scBCR-seq (`20` samples / `11` patients) | *Cell Rep Med* 2025; `PMID: 40876452`; `DOI: 10.1016/j.xcrm.2025.102318` | `355.9` (GEO `RAW.tar`) | `4` matched P/R pairs (`MC3`, `MC202`, `MC205`, `MC206`), `4` primary-only, `3` relapse-only. Processed matrices public on GEO; raw FASTQs controlled on SND (`doi:10.48723/kfy8-5r05`). | `ACCEPTED_COMPLEMENTARY` |
| **`GSE153697`** | Pre-CAR-T (`T1`) vs `CD19-` post-CAR-T relapse (`T2`) B-ALL (`4` HTO groups) | Rabilloud et al., *Nat Commun* 2021; `PMID: 33558546` | `52.9` (`RAW.tar`) | Preserve all `4` `CD19+`/`CD19-` pre/post-treatment cell groups; `n=1` patient descriptive case study only (zero population inference). | `CONDITIONALLY_ACCEPTED` |
| **`GSE132509`** | Independent pediatric B-ALL diagnosis (`4` `ETV6-RUNX1`, `2` `HHD`; `2` `PRE-T` excluded) + `3` `PBMMC` | Caron et al., *Sci Rep* 2020; `PMID: 32415257`; `DOI: 10.1038/s41598-020-64929-x` | `202.1` (`RAW.tar`) | Exclude `PRE-T`, keep `3` healthy `PBMMC` separate, diagnosis-only (never relapse), fix manifest PMID `32404982` -> `32415257`. | `ACCEPTED_COMPLEMENTARY` |
| **`ROIDER_2020_HEIDATA`** | Unsorted nodal `DLBCL1–3` & `rLN1–3` (+ `FL1–4`, `tFL1–2` separate) | Roider et al., *Nat Cell Biol* 2020; `PMID: 32541878`; `doi:10.11588/data/VRJUNV` | `135.5` (`DLBCL`+`rLN`+tabs) | Verified `RELEASED`, **`CC BY 4.0`**, `restricted=False`; use `DLBCL` + `rLN`, keep `FL` and `tFL` strictly separate from primary DLBCL. | `CONDITIONALLY_ACCEPTED` |
| **`CELLXGENE_HTAN_CHOP_KMT2A`** | Unsorted infant `KMT2A`-r B-ALL (`18` patients) + `5` healthy BM | Chen et al., *Blood* 2022; `DOI: 10.1182/blood.2021013442` | `748.6` | Verify target features, malignant B-cell annotations, patient IDs, & normal BM controls; keep infant `KMT2A-r` separate from other B-ALL cohorts. | `CONDITIONALLY_ACCEPTED` |
| **`GSE309375`** | Post-CART19/CART22 B-ALL (`65` PB/BM samples; CRS study) | *J Immunother Cancer* 2026; `PMID: 42320984` | `199.6` | **Deferred** from primary malignant B-cell target ingestion due to CRS/cytokine immune focus. | `PENDING_SOURCE_VERIFICATION` |
| **`CELLXGENE_TRIANA_2021`** | Adult healthy BM (`6` targeted + `1` WTA donor) | Triana et al., *Nat Immunol* 2021; `DOI: 10.1038/s41590-021-01059-0` | `59.4` / `121.9` | Not selected for active atlas (`Jardine 2021` + `King 2021` core); `6`-donor dataset uses targeted panel. | `CONDITIONALLY_ACCEPTED` |
| **`GSE241405`** | Pediatric B-ALL developmental atlas (`89` samples) | *Nat Cancer* 2025; `PMID: 40579588` | `7,664.5` | Not selected for Stage 4 (`7.66 GB` exceeds `2 GB` rule and risks `18 GiB` disk). | `PENDING_SOURCE_VERIFICATION` |
| **`GSE252608`** | Nodal B-NHL CITE-seq (`102` samples) | Roider et al., *Nat Cell Biol* 2024; `PMID: 38379051` | Controlled (`EGA`) | Removed from GEO `2024-05-09`; requires DUA to EGA `EGAS50000000342`. | `PENDING_DATA_ACCESS` |
| **`CELLXGENE_LBCL_LME_2025`** | LBCL microenvironment snMultiome (`227` donors) | Li et al., *Cancer Cell* 2025; `DOI: 10.1016/j.ccell.2025.06.002` | `6,505.9` | Rejected: public H5AD omits malignant B cells (LME only) and exceeds `2 GB`. | `REJECTED_WITH_REASON` |
| **`GSE267097`** / **`GSE162234`** | DLBCL leukapheresis PBMCs (`PMID: 41071708`) / MCL cell line (`PMID: 33668876`) | `PMID: 41071708` / `PMID: 33668876` | — | Rejected: non-tumor PBMC immune products / *in vitro* cell line. | `REJECTED_WITH_REASON` |

---

## 5. Disease-Specific Primary Target Data Coverage (`CD19`, `MS4A1`, `CD22`)

- **R/R B-ALL:** Covered by `GSE130116` (paired post-chemo diagnosis/relapse RNA, `n=7`), `GSE153358` (CITE-seq RNA + ADT check, `n=4`, overlapping `ETV003`/`PH002`), `GSE153697` (`n=1` post-CD19 CAR-T relapse case study), `GSE132509` (`n=6` diagnosis `ETV6-RUNX1`/`HHD` + `3` separate healthy pediatric BM), and conditionally `CELLXGENE_HTAN_CHOP_KMT2A` (`18` infant `KMT2A-r`).
- **LBCL / DLBCL:** `CD19`, `MS4A1`, `CD22` expression & co-detection in `GSE182434` (`CD19+/CD20+` FACS-sorted, `n=4`), complemented by unsorted nodal `DLBCL1–3` + `rLN1–3` from `ROIDER_2020_HEIDATA` (`CC BY 4.0`, conditional on zip/annotation verification).
- **MCL:** Unsorted bulk `log2` ratio contrasts in `GSE32018` (`24` MCL vs `13` controls), now complemented at single-cell resolution by `GSE303064` (`20` tumors / `11` patients, `4` matched primary/relapse pairs).

---

## 6. Disease-Specific Secondary Target Eligibility (`TNFRSF13C`, `CD79B`, `ROR1`, `CD37`)

Per the locked two-gate policy (Clinical Evidence Gate + Expression Adequacy Gate in [`docs/release/stage3_target_data_eligibility.csv`](stage3_target_data_eligibility.csv)):

| Target | LBCL / DLBCL | MCL | R/R B-ALL |
|---|---|---|---|
| **`TNFRSF13C` (`BAFF-R`)** | **`ELIGIBLE_FOR_EXPRESSION_REVIEW`** (`NCT06191887`, `NCT05370430` Phase 1; `PMID: 31554741`; `15.9–42.2%` RNA) | **`ELIGIBLE_FOR_EXPRESSION_REVIEW`** (`NCT06191887`, `NCT05370430` Phase 1; `3.19` vs `2.35` bulk `log2`; scRNA via `GSE303064`) | **`ELIGIBLE_FOR_EXPRESSION_REVIEW`** (`NCT04690595` Phase 1; `17.1–21.0%` RNA across `7` patients) |
| **`CD79B`** | **`ELIGIBLE_FOR_EXPRESSION_REVIEW`** (`NCT06026319` bivalent CD79b/CD19; original `PMID: 31439577` + correction `PMID: 38745479`; `85.6–98.5%` RNA) | **`ELIGIBLE_FOR_EXPRESSION_REVIEW`** (`NCT06026319` explicitly lists MCL; `PMID: 31439577` + `PMID: 38745479`; `4.61` vs `4.49` bulk `log2` + `GSE303064`) | **`CLINICAL_EVIDENCE_INSUFFICIENT`** (detected in `66.6–82.8%` of B-ALL cells, but no B-ALL CAR-T trial verified) |
| **`ROR1`** | **`ELIGIBLE_FOR_EXPRESSION_REVIEW`** (`NCT05694364` COMPLETED; `NCT05588440` TERMINATED; **low-expression caveat:** `0.1–1.1%` RNA) | **`ELIGIBLE_FOR_EXPRESSION_REVIEW`** (`NCT05694364` COMPLETED; `NCT02706392` TERMINATED slow accrual, `n=21`, derived `PMID: 33357452` solid tumors; `+0.85` vs `-1.44` bulk enrichment) | **`EXPRESSION_DATA_INSUFFICIENT`** (`NCT05694364`/`NCT02706392` list ALL, but `ROR1` is virtually absent [`0.0–0.5%`] in `GSE130116`) |
| **`CD37`** | **`ELIGIBLE_FOR_EXPRESSION_REVIEW`** (`PMID: 38781564` *Blood* 2024 Phase 1; `NCT04136275` COMPLETED; `94.1–99.9%` RNA) | **`PENDING_VERIFICATION`** (bulk `3.49` vs `3.38`; verify MCL subgroup in `PMID: 38781564` / `NCT04136275`) | **`CLINICAL_EVIDENCE_INSUFFICIENT`** (`59.3–76.2%` RNA, but no B-ALL CAR-T trial verified) |

---

## 7. Normal B-Cell Reference Coverage Gaps

1. **Unsampled Early BM & Transitional Sub-Stages (`Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, `Transitional B`):** `Jardine 2021` (`n=1` pooled fetal, unsplit `pre B progenitor`) and `King 2021` (`n=7` pediatric tonsil) leave `Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, and `Transitional B` explicitly `not_sampled_in_dataset`; `GSE132509` contributes only coarse `3` healthy pediatric BM `PBMMC` donors (`B cells + Mono`).
2. **Tonsil Surface ADT:** `King 2021` has `0` ADT channels; paired surface protein measurements across germinal center, memory, and plasmablast stages remain `not_measured_in_dataset`.

---

## 8. Rejected & Deferred Datasets

- **`GSE184031` (`REJECTED_WITH_REASON`):** `CD19`-depleted MCL PBMCs (`n=4`); unusable for CAR-T target expression.
- **`CELLXGENE_LBCL_LME_2025` (`REJECTED_WITH_REASON`):** Public `6.51 GB` H5AD excludes malignant LBCL B cells (LME only).
- **`GSE267097` (`REJECTED_WITH_REASON`):** `CD45+` leukapheresis PBMCs/infusion products, not DLBCL tumor biopsies.
- **`GSE162234` (`REJECTED_WITH_REASON`):** *In vitro* MCL cell line.
- **`GSE252608` (`PENDING_DATA_ACCESS`):** Removed from GEO (`2024-05-09`); controlled-access EGA (`EGAS50000000342`).
- **`GSE309375` (`PENDING_SOURCE_VERIFICATION` — Deferred):** Post-CART19/CART22 CRS study (`199.6 MB`); deferred from Stage 4 primary malignant target ingestion.
- **`GSE241405` (`PENDING_SOURCE_VERIFICATION` — Not selected):** `7.66 GB` archive exceeds `2 GB` limit and `18 GiB` free disk guardrail.

---

## 9. Explicit Dataset-to-Scientific-Question, Modality, Bias & Figure Mapping

| Dataset | Scientific Question Supported | Target Genes Measurable | Modality | Sample / Donor Resolution | Selection Bias | Supported Figure Types | Conclusions That Must NOT Be Drawn |
|---|---|---|---|---|---|---|---|
| **`GSE130116`** | Paired diagnosis-vs-chemotherapy-relapse expression shifts (`PyDESeq2`); B-ALL target threshold sensitivity & co-detection | Primary: `CD19`, `MS4A1`, `CD22`; Secondary: `TNFRSF13C` (`ROR1` <=0.5% only) | scRNA-seq (`raw_counts` + `log1p`) | `7` matched B-ALL pairs + `4` healthy BM (`159,703` total cells) | `1:5` `CD19+` / `CD19-CD45+` flow-sorted mixture | Longitudinal paired volcano/dot plot; donor-level co-detection heatmap; depth sensitivity curves | Must NOT claim post-CAR-T antigen escape, unbiased `CD19-` prevalence, or `p`-values across pooled single cells |
| **`GSE153358`** | Paired RNA vs surface ADT protein concordance in B-ALL (`CD19`, `CD20`, `CD22`) | Primary: `CD19`, `MS4A1`/`CD20`, `CD22` (verify ADT CSVs) | CITE-seq (processed raw RNA + raw ADT) | `4` B-ALL patients (`ETV003`, `MLL001`, `PH002`, `PH003`); `2` overlap `GSE130116` | Inherits `1:5` `CD19+` / `CD19-CD45+` sorting mix; SuperSeries `GSE134759` | Companion RNA-vs-ADT scatter/violin concordance panel | Must NOT claim independent external replication of `GSE130116` or population prevalence (`n=4`) |
| **`GSE153697`** | Pre-CAR-T (`T1`) vs post-CD19 CAR-T `CD19-` relapse (`T2`) subclonal shift across `4` HTO groups | Verify `CD19`, `MS4A1`, `CD22`, `TNFRSF13C` | scRNA-seq + HTO (`4` cell groups) | `n=1` patient (`2` libraries: HTO + mRNA) | Minimal (`CD19+`/`CD19-` groups HTO-tagged within 1 patient) | Single-patient paired case-study distribution & co-detection panel | Must NOT generalize frequency or run inferential statistics (`n=1` patient) |
| **`GSE132509`** | Independent diagnosis pediatric B-ALL (`ETV6-RUNX1`, `HHD`) expression + separate pediatric healthy BM reference (`PBMMC`) | Verify `CD19`, `MS4A1`, `CD22`, `TNFRSF13C` upon ingestion | scRNA-seq (`10x 3'`) | `6` B-ALL (`4` `ETV6-RUNX1`, `2` `HHD`) + `3` healthy BM (`2` `PRE-T` excluded) | Verify unsorted BM/PBMMC protocol at ingestion | Independent diagnosis validation & pediatric normal BM developmental panel | Must NOT pool `PBMMC` with malignant ALL, include `PRE-T`, or label as relapse cohort |
| **`CELLXGENE_HTAN_CHOP_KMT2A`** *(cond.)* | Infant `KMT2A-r` B-ALL target expression & co-detection vs `5` healthy BM controls | Verify all primary + secondary targets | scRNA-seq (`10x 3' v3`) | `18` infant `KMT2A-r` B-ALL + `5` healthy BM | Keep infant `KMT2A-r` distinct from childhood/adult subtypes | Infant `KMT2A-r` subgroup target violin & co-detection supplement | Must NOT pool infant `KMT2A-r` with `ETV6-RUNX1`/`Ph+` cohorts as homogeneous B-ALL |
| **`GSE182434`** | Within-B-cell target distributions & primary/secondary co-detection in DLBCL (`CD19+/CD20+` enriched) | Primary + Secondary (`CD79B`, `CD37`, `TNFRSF13C`, `ROR1` <=1.1%) | scRNA-seq (`10x 5'`) | `4` DLBCL (`3` ABC, `1` GCB; `3` FL excluded) + `1` tonsil `T2` | **HIGH:** `CD19+/CD20+` FACS selection | Sorted DLBCL per-donor detection & combination barplots | Must NOT claim unbiased `CD19-`/`CD20-` prevalence or ABC-vs-GCB differential p-values (`n=1` GCB) |
| **`ROIDER_2020_HEIDATA`** *(cond.)* | Unsorted DLBCL (`DLBCL1–3`) vs reactive LN (`rLN1–3`) target prevalence & co-detection | Verify all primary + DLBCL secondary targets | scRNA-seq (`10x`, `CC BY 4.0`) | `3` DLBCL + `3` rLN (`FL1–4` & `tFL1–2` strictly separate) | Unsorted nodal biopsies (`AnnotationBcells.tab` verify) | Unsorted DLBCL vs rLN target distribution & co-detection companion panel | Must NOT pool `FL`/`tFL` into DLBCL or claim powered subtype inference (`n=3`) |
| **`GSE32018`** | Unsorted MCL bulk tumor-vs-LN (`n=7`) and vs-tonsil (`n=6`) differential `log2` ratios | Primary + Secondary (`TNFRSF13C`, `CD79B`, `ROR1` enriched, `CD37`) | Agilent 4x44K bulk microarray (`log2` ratio) | `24` MCL + `7` LN + `6` tonsil (`37` samples) | Unsorted bulk tissue (mixed TME + tumor RNA) | Empirical Bayes forest/dot contrast plots (combined + LN/tonsil sensitivity) | Must NOT infer single-cell co-expression or numerically compare `log2` ratios directly to scRNA-seq means |
| **`GSE303064`** | MCL single-cell malignant heterogeneity, primary-vs-relapse dynamics (`4` matched pairs), & co-detection | Verify primary + MCL secondary targets (`TNFRSF13C`, `CD79B`, `ROR1`, `CD37`) | scRNA-seq + scBCR-seq | `20` tumors / `11` patients (`4` matched P/R pairs) | Verify sorting in *Cell Rep Med* 2025; FASTQ controlled on SND | MCL scRNA-seq donor distribution, primary-vs-relapse paired dot plot, co-detection | Must NOT claim raw FASTQ reconstruction or pool primary and relapse samples as independent replicates |
| **`JARDINE_2021`** | Paired fetal BM RNA vs surface CITE-seq ADT protein concordance across early B progenitors | Primary (`CD19`, `MS4A1`/`CD20`, `CD22` RNA+ADT); Secondary (RNA only) | scRNA-seq + CITE-seq ADT | `3,507` B-lineage cells (`n=1` pooled fetal BM lane) | Single pooled fetal BM (`5th LMP mo`), unsplit Pre-B | Dual-modality fetal BM RNA vs ADT developmental figure | Must NOT treat pooled donor as population estimate (`n=1`) or equate ADT signal with CAR epitope density |
| **`KING_2021`** | Multi-donor (`n=7`) tonsillar mature B developmental RNA trajectories (`Total` vs `MBC_enriched` separate) | Primary + Secondary (RNA only; `0` ADT) | scRNA-seq (`10x`) | `7` donors (`25,728` cells; `BCP2` Total-only) | Stratified `Total` vs `MBC_enriched` (`BCP2` excluded from paired contrast) | Donor-level (`n=7`) median/IQR tonsil stage trajectory (`Total` primary, `MBC` separate) | Must NOT pool `Total` + `MBC_enriched`, impute ADT (`not_measured_in_dataset`), or pool with fetal BM |

---

## 10. Normal B-Cell Developmental Atlas Coverage Integration

Across `Jardine 2021` (`3,507` fetal BM B-lineage, RNA+ADT) and `King 2021` (`25,728` pediatric tonsil, `7` donors, `Total` vs `MBC_enriched`), plus single-donor `GSE182434` normal tonsil `T2` (`Plasma Cell`, `n=20` FACS-sorted cells), the active developmental reference covers `Pro-B` (fetal BM), `Immature B` (fetal BM), `Mature Naive B` (fetal BM + pediatric tonsil), `Activated B`, `Germinal Center B`, `Memory B`, and `Plasmablast` / `Plasma Cell`, whereas `Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, and `Transitional B` remain explicitly `not_sampled_in_dataset` (`unsplit pre B progenitor` is preserved separately in `results/phase9c_normal_bcell_atlas/`). CITE-seq ADT remains restricted strictly to `Jardine` (`CD19`, `CD20`, `CD22`) + `GSE153358` (B-ALL check).

---

## 11. Final Stage 4 Ingestion List

| Priority Tier | Accession / Source | Status | Exact Ingestion Scope & Mandatory Guardrails for Stage 4 |
|---|---|---|---|
| **Core Local** | `GSE130116`, `GSE182434`, `GSE32018`, `JARDINE_2021`, `KING_2021` | **Already Reconstructed** | Connect Phases 4–6, `src/visualize.py`, and `src/generate_report.py` to reconstructed `.h5ad` files + `validate_data_contract()` (`CRIT-01`, `CRIT-02`, `CRIT-03`, `HIGH-01`..`HIGH-05`). |
| **Approved (1)** | **`GSE153358`** | **Approved** | Ingest processed GEO raw RNA (`counts.rna.raw.csv.gz`), raw ADT (`counts.adt.raw.csv.gz`), & `metadata.csv.gz`; verify `4` patients (`ETV003`, `MLL001`, `PH002`, `PH003`), SuperSeries `GSE134759` overlap (`ETV003`/`PH002`), & `1:5` sorting caveat; not independent replication. |
| **Approved (2)** | **`GSE303064`** | **Approved** | Ingest `GSE303064_RAW.tar` (`355.9 MB`) processed GEO matrices (`20` samples / `11` patients, `4` P/R pairs); document SND controlled-access FASTQs (`doi:10.48723/kfy8-5r05`) without claiming FASTQ reconstruction. |
| **Approved (3)** | **`GSE153697`** | **Approved** | Ingest `GSE153697_RAW.tar` / matrices (`52.9 MB`); preserve `4` pre/post-CAR-T `CD19+/CD19-` groups strictly as `n=1` descriptive case study. |
| **Approved (4)** | **`GSE132509`** | **Approved** | Ingest `GSE132509_RAW.tar` (`202.1 MB`) + annotations; retain `6` diagnosis B-ALL (`ETV6-RUNX1`, `HHD`) & `3` separate healthy pediatric `PBMMC`; exclude `2` `PRE-T`; fix manifest `PMID: 32415257`. |
| **Conditional (5)** | **`ROIDER_2020_HEIDATA`** | **Conditional** | Ingest `DLBCL1–3.zip`, `rLN1–3.zip`, & annotation `.tab` files (`~135.5 MB`, `CC BY 4.0`) from `doi:10.11588/data/VRJUNV` after format verification; keep `FL`/`tFL` separate. |
| **Conditional (6)** | **`CELLXGENE_HTAN_CHOP_KMT2A`** | **Conditional** | Inspect `748.6 MB` H5AD for targets, malignant B-cell annotations, patient IDs, & `5` healthy BM controls; ingest only if validated and keep infant `KMT2A-r` separate. |
| **Deferred (7)** | **`GSE309375`** | **Deferred** | Do **not** ingest for primary malignant B-cell target expression; optional metadata-only blast check later. |
