# Release Stage 2 Report — Clinical Evidence Table & Secondary Target Proposal

**Branch:** `release/r1`  
**Retrieval Date:** `2026-12-09` (via NCBI PubMed E-utilities and ClinicalTrials.gov API v2)  
**CSV Artifact:** `docs/release/stage2_clinical_evidence_table.csv`

---

## 1. Sourced Clinical Evidence Table (Per Disease)

Four evidence tiers are kept strictly separate: (1) Regulatory approval / clinical use, (2) Published clinical study, (3) Registered clinical trial, and (4) Preclinical (supplement only). Unverified cells are marked `UNVERIFIED`.

| Disease | Target | Tier | Regulatory Approval / Clinical Use | Published Clinical Study | Registered Clinical Trial | Preclinical (Supplement) | Citations (`2026-12-09`) |
|---|---|---|---|---|---|---|---|
| LBCL | `CD19` | Primary | FDA-approved (axi-cel, tisa-cel, liso-cel) | Neelapu et al. NEJM 2017; Abramson et al. Lancet 2020 | `NCT04792489` (Phase 2) | Not needed | `PMID: 29226797`, `PMID: 32888407`, `NCT04792489` |
| LBCL | `MS4A1` (`CD20`) | Primary | None (investigational) | Tong et al. Blood 2020; Zamto-cel Lancet Oncol 2026 | `NCT03097770` (COMPLETED), `NCT04792489` | Supporting only | `PMID: 32556247`, `PMID: 42933440`, `NCT03097770` |
| LBCL | `CD22` | Primary | None (investigational) | Frank et al. Lancet 2024 | `NCT06340737` (RECRUITING), `NCT03287817` (TERMINATED) | Supporting only | `PMID: 38996463`, `NCT06340737`, `NCT03287817` |
| LBCL | `TNFRSF13C` (`BAFF-R`) | Secondary (proposed) | None | `UNVERIFIED` | `NCT06191887`, `NCT05370430` (Phase 1 RECRUITING) | Qin et al. Sci Transl Med 2019 | `NCT06191887`, `NCT05370430`, `PMID: 31554741` |
| LBCL | `CD79B` | Secondary (proposed) | None | `UNVERIFIED` | `NCT06026319` (CD79b-19, Phase 1 RECRUITING) | Ormhoj et al. Clin Cancer Res | `NCT06026319`, `PMID: 38745479` |
| LBCL | `ROR1` | Secondary (proposed) | None | `UNVERIFIED` | `NCT05694364` (COMPLETED), `NCT05588440` (TERMINATED) | `PMID: 40249196` | `NCT05694364`, `NCT05588440`, `PMID: 40249196` |
| LBCL | `CD37` | Secondary (proposed) | None | Phase 1 CAR-37 Blood 2024 | `NCT04136275` (COMPLETED) | In `PMID: 38781564` | `PMID: 38781564`, `NCT04136275` |
| MCL | `CD19` | Primary | FDA-approved (brexu-cel, liso-cel) | Wang et al. NEJM 2020 | `NCT04792489` | Not needed | `PMID: 32242358`, `NCT04792489` |
| MCL | `MS4A1` (`CD20`) | Primary | None (investigational) | Tong et al. Blood 2020 (B-NHL) | `NCT03097770` (COMPLETED) | Supporting only | `PMID: 32556247`, `NCT03097770` |
| MCL | `CD22` | Primary | None | `UNVERIFIED` | `NCT06340737` (R/R B-NHL Phase 1) | `UNVERIFIED` | `NCT06340737` |
| MCL | `TNFRSF13C` (`BAFF-R`) | Secondary (proposed) | None | `UNVERIFIED` | `NCT06191887`, `NCT05370430` (RECRUITING) | Qin et al. Sci Transl Med 2019 | `NCT06191887`, `NCT05370430`, `PMID: 31554741` |
| MCL | `ROR1` | Secondary (proposed) | None | `UNVERIFIED` | `NCT05694364` (COMPLETED), `NCT02706392` (TERMINATED) | `PMID: 40249196` | `NCT05694364`, `NCT02706392`, `PMID: 40249196` |
| R/R B-ALL | `CD19` | Primary | FDA-approved (tisa-cel, brexu-cel, obe-cel) | Maude et al. NEJM 2018; Roddie et al. NEJM 2024 | `NCT06559189`, `NCT06343090` | Not needed | `PMID: 29385370`, `PMID: 39602653`, `NCT06559189` |
| R/R B-ALL | `MS4A1` (`CD20`) | Primary | None | `UNVERIFIED` | `NCT03097770` (tandem CD19/CD20) | Low/variable in B-ALL | `NCT03097770` |
| R/R B-ALL | `CD22` | Primary | None (investigational) | Shah et al. J Clin Oncol 2020 | `NCT06559189`, `NCT06343090` | Supporting only | `PMID: 32286905`, `NCT06559189`, `NCT06343090` |
| R/R B-ALL | `TNFRSF13C` (`BAFF-R`) | Secondary (proposed) | None | `UNVERIFIED` | `NCT04690595` (Phase 1 ACTIVE_NOT_RECRUITING) | Qin et al. Sci Transl Med 2019 | `NCT04690595`, `PMID: 31554741` |
| R/R B-ALL | `IL3RA` (`CD123`) | Excluded | None | `UNVERIFIED` | `NCT04430530` (TERMINATED) | AML/myeloid focus | `NCT04430530` |

---

## 2. Proposed Secondary Expression Layer Targets (For User Approval)

The following **4 secondary targets** are proposed as a **separate expression layer** (strictly excluded from primary 3-target combinations, per Stage 4 Rule 7):

1. **`TNFRSF13C` (`BAFF-R`):** Active Phase 1 CAR-T trials across all three malignancies (`NCT06191887`, `NCT05370430` in LBCL/MCL; `NCT04690595` in R/R B-ALL) plus preclinical CD19-loss rescue (`PMID: 31554741`).
2. **`CD79B`:** Active Phase 1 CAR-T trial in NHL/LBCL (`NCT06026319`) and preclinical efficacy (`PMID: 38745479`).
3. **`ROR1`:** Completed/terminated Phase 1/2 CAR-T trials in LBCL and MCL (`NCT05694364`, `NCT05588440`, `NCT02706392`).
4. **`CD37`:** Published Phase 1 clinical study in R/R CD37+ lymphoma (`PMID: 38781564`, `NCT04136275` completed).

**Excluded:** `IL3RA` (`CD123`) (primarily AML; B-ALL post-CD19 trial `NCT04430530` terminated) and non-CAR-T pan-lineage/intracellular markers (`CD24`, `CD38`, `CD40`, `CD72`, `PAX5`, `BCL6`, `MKI67`).

---

## 3. Verification & Next Step

- Offline test suite (`python -m unittest discover -s tests`): run below before committing.
- **STOP:** Awaiting user approval of the proposed secondary target list (`TNFRSF13C`, `CD79B`, `ROR1`, `CD37`) and `"continue"` before starting **Stage 3 (Data discovery)**.
