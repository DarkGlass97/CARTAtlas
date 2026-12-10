# CARTAtlas — Stage 2 Clinical Evidence Review & Scope Lock

**Review Date:** `2026-12-09`  
**Branch:** `release/r1` (`82570d74d690c8f9baf6c605184b6f29c0eaa3d7`, ahead 1 of `origin/release/r1` `c995b39`)  
**Review Mode:** Strictly Read-Only  
**Executive Verdict:** **`APPROVED_WITH_CONDITIONS`**

---

## 1. Task 1 — Stage 2 Artifacts & Git State Verification

- **Current Branch & HEAD:** `release/r1` at `82570d74d690c8f9baf6c605184b6f29c0eaa3d7` (`docs(release): Stage 2 sourced CAR-T clinical evidence table and secondary target proposal`).
- **Commit `82570d7` Status:** Present locally; `1` commit ahead of `origin/release/r1` (`c995b39`). `main` and `origin/main` remain untouched at `ed37702`.
- **Stage 2 Deliverables:** Both `docs/release/stage2_clinical_evidence_table.csv` (18 lines / 17 target-disease rows) and `docs/release/STAGE_2_REPORT.md` (51 lines) are **committed** in `82570d7`.
- **Working Tree:** Only `?? docs/release/PROJECT_SUMMARY.md` is untracked; no tracked files are dirty.

---

## 2. Task 2 — Evidence Summary by Disease & Target

All `15` cited NCT trials and all cited PMIDs were independently verified against ClinicalTrials.gov API v2 and NCBI PubMed E-utilities on `2026-12-09`.

### 2.1 Primary Targets (`CD19`, `MS4A1`, `CD22`)

| Disease | Target | Classification | Verified Source Evidence & Trial Status | What Remains Unproven |
|---|---|---|---|---|
| **LBCL** | `CD19` | **Approved clinical target** | FDA-approved (axi-cel, tisa-cel, liso-cel); `PMID: 29226797`, `PMID: 32888407`; `NCT04792489` (Phase 2, RECRUITING) | None for regulatory status |
| **LBCL** | `MS4A1` (`CD20`) | **Published human clinical evidence** | `PMID: 32556247` (tandem CD19/CD20, Blood 2020); `PMID: 42933440` (zamto-cel tandem CD20-CD19, Lancet Oncol 2026); `NCT03097770` (COMPLETED), `NCT04792489` (RECRUITING) | Single-agent CD20 regulatory approval |
| **LBCL** | `CD22` | **Published human clinical evidence** | `PMID: 38996463` (Frank et al., Lancet 2024); `NCT06340737` (Phase 1 RECRUITING); `NCT03287817` (AUTO3 TERMINATED) | Regulatory approval |
| **MCL** | `CD19` | **Approved clinical target** | FDA-approved (brexu-cel, liso-cel); `PMID: 32242358` (ZUMA-2, NEJM 2020); `NCT04792489` (includes MCL, RECRUITING) | None for regulatory status |
| **MCL** | `MS4A1` (`CD20`) | **Published human clinical evidence** (B-NHL tandem) | `PMID: 32556247` (B-NHL tandem CD19/CD20); `NCT03097770` (COMPLETED, includes MCL) | Dedicated MCL-only CD20 monotherapy trial |
| **MCL** | `CD22` | **Target under clinical investigation** | `NCT06340737` (Phase 1 RECRUITING, includes `Mantle Cell Lymphoma`) | Published MCL-specific CD22 clinical efficacy |
| **R/R B-ALL** | `CD19` | **Approved clinical target** | FDA-approved (tisa-cel, brexu-cel, obe-cel); `PMID: 29385370`, `PMID: 39602653`; `NCT06559189`, `NCT06343090` (RECRUITING) | None for regulatory status |
| **R/R B-ALL** | `MS4A1` (`CD20`) | **Target under clinical investigation** | `NCT03097770` (COMPLETED, includes `B-cell Adult Acute Lymphoblastic Leukemia`, tandem CD19/CD20) | Single-target CD20 efficacy in B-ALL |
| **R/R B-ALL** | `CD22` | **Published human clinical evidence** | `PMID: 32286905` (Shah et al., JCO 2020); `NCT06559189`, `NCT06343090` (RECRUITING) | Regulatory approval |

### 2.2 Conditional Secondary Candidates (`TNFRSF13C`, `CD79B`, `ROR1`, `CD37`)

- **`TNFRSF13C` (`BAFF-R`):** **Target under clinical investigation** in LBCL (`NCT06191887`, `NCT05370430` Phase 1 RECRUITING), MCL (`NCT06191887`, `NCT05370430` RECRUITING), and R/R B-ALL (`NCT04690595` Phase 1 ACTIVE_NOT_RECRUITING), supported by preclinical `PMID: 31554741`. Published human clinical efficacy remains unproven.
- **`CD79B`:** **Target under clinical investigation** in LBCL (`NCT06026319` Phase 1 RECRUITING, CD79b-19 CAR-T) and MCL (`NCT06026319` also lists `Mantle Cell Lymphoma`, omitted in Stage 2 table); preclinical `PMID: 38745479` (note: this PMID is a Correction notice).
- **`ROR1`:** **Target under clinical investigation** in LBCL (`NCT05694364` COMPLETED, `NCT05588440` TERMINATED), MCL (`NCT05694364` COMPLETED, `NCT02706392` TERMINATED), and ALL (`NCT05694364`, `NCT02706392` list ALL, omitted in Stage 2 table).
- **`CD37`:** **Published human clinical evidence** in R/R CD37+ lymphoma (`PMID: 38781564`, Blood 2024; `NCT04136275` Phase 1 COMPLETED).

---

## 3. Task 3 — Disease-Specific Secondary Target Eligibility Matrix

Expression availability was independently verified in `data/processed/gse182434_lbcl_malignant_bcells_reconstructed.h5ad`, `data/processed/gse32018_mcl_bulk_reconstructed.h5ad`, and `data/processed/gse130116_rr_ball_reconstructed.h5ad` (all 4 genes present in all 3 files).

| Target | LBCL / DLBCL | MCL | R/R B-ALL |
|---|---|---|---|
| **`TNFRSF13C` (`BAFF-R`)** | `ELIGIBLE_FOR_EXPRESSION_REVIEW` | `ELIGIBLE_FOR_EXPRESSION_REVIEW` | `ELIGIBLE_FOR_EXPRESSION_REVIEW` |
| **`CD79B`** | `ELIGIBLE_FOR_EXPRESSION_REVIEW` | `PENDING_VERIFICATION` | `CLINICAL_EVIDENCE_INSUFFICIENT` |
| **`ROR1`** | `ELIGIBLE_FOR_EXPRESSION_REVIEW` | `ELIGIBLE_FOR_EXPRESSION_REVIEW` | `PENDING_VERIFICATION` |
| **`CD37`** | `ELIGIBLE_FOR_EXPRESSION_REVIEW` | `PENDING_VERIFICATION` | `CLINICAL_EVIDENCE_INSUFFICIENT` |

---

## 4. Task 4 — Methodology Audit & Missing/Unsupported Claims

1. **Omitted Disease-Trial Mappings (Medium):** `NCT06026319` (`CD79B`) also lists `Mantle Cell Lymphoma`, and `NCT05694364` / `NCT02706392` (`ROR1`) also list `Acute Lymphoblastic Leukemia`, but Stage 2 omitted `CD79B` from MCL and `ROR1` from R/R B-ALL.
2. **Correction Notice Cited Instead of Original Article (Low):** `PMID: 38745479` (`CD79B`) is a *Correction* notice (`Clin Cancer Res 2024 May 15`) rather than the original research article.
3. **Methodology Documentation Gap (Low):** `STAGE_2_REPORT.md` states the APIs and retrieval date (`2026-12-09`) but does not log the exact search query strings or inclusion/exclusion workflow in the report body.

---

## 5. Recommended Corrections (Not Implemented Here)

1. Add `CD79B` (MCL, `NCT06026319`) and `ROR1` (R/R B-ALL, `NCT05694364`, `NCT02706392`) rows—or mark them `PENDING_VERIFICATION`—in `docs/release/stage2_clinical_evidence_table.csv` if secondary expression analysis is desired for those disease-target pairs.
2. Replace `PMID: 38745479` (Correction notice) with the primary Ormhøj et al. research PMID alongside the correction.
3. Record exact ClinicalTrials.gov / PubMed query parameters in `STAGE_2_REPORT.md` for full auditability.

---

## 6. Stage 3 Readiness Decision

**Decision:** **Stage 3 (Data discovery) CAN begin** under the locked target policy (`CD19`, `MS4A1`, `CD22` as primary targets; `TNFRSF13C`, `CD79B`, `ROR1`, `CD37` restricted to a separate conditional secondary expression layer for their `ELIGIBLE_FOR_EXPRESSION_REVIEW` disease pairs only), subject to your final approval.
