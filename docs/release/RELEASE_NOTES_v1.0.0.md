# CARTAtlas v1.0.0 — Draft Release Notes

**Status:** Draft Release Package (Prepared on `release/stage6`; awaiting owner review and PR merge to `main`)  
**Repository:** `https://github.com/DarkGlass97/CARTAtlas`  
**Code License:** MIT ([`LICENSE`](../../LICENSE))

---

## Highlights

- **Strict Target Governance:** Primary 3-target reference panel (`CD19`, `MS4A1` / `CD20`, `CD22`) enforced across sequence QC, disease expression, co-detection, normal B-cell development, normal-tissue safety, and in-silico variant impact; conditional secondary candidates (`TNFRSF13C`, `CD79B`, `ROR1`, `CD37`) isolated in a disease-gated Stage 2–4 layer.
- **Verified Counts (`docs/release/COUNT_RECONCILIATION.md`):**
  - `31,426` independent primary single cells (`28,073` `GSE130116` B-ALL B-lineage + `3,353` `GSE182434` DLBCL malignant B cells) across `52` independent primary donors/samples (`4` LBCL, `11` B-ALL/BM, `37` `GSE32018` MCL/control bulk microarrays).
  - `280,874` single cells across all active tables (including `25,042` overlapping `GSE153358` cells from `ETV003` and `PH002`).
  - `18,881` cells across `7` matched Diagnosis/Relapse pairs in the primary `GSE130116` `PyDESeq2` model.
  - Zero-loss normal B-cell atlas in `results/phase9c_normal_bcell_atlas/` (`3,507` Jardine 2021 fetal BM RNA+ADT + `25,728` King 2021 tonsil RNA); Phase 6 canonical projection (`phase8_04`) drops `2,489` Jardine and `788` King cells under `unknown_stage_policy="exclude"`.
  - `3` MANE Select mRNA/CDS pairs (`100%` `EXACT_MATCH`), `32,300` theoretical `AlphaMissense` substitutions, and `9,000` theoretical `AlphaGenome AVI` SNVs (`1,000 bp`/gene windows).
- **Traceable Visuals & Guardrails:** `10` measurement-aware 300 DPI PNGs with verified SHA-256 checksums (`docs/release/figure_to_data_traceability.csv`) and `slice_id` aggregation guardrails on Phase 5 tables.

## Key Limitations & Third-Party Data Terms

- **100% Dry-Lab Research Only:** Not for clinical decision-making. RNA detection does not prove surface protein density or CAR-T efficacy; in-silico variants are theoretically enumerated (`is_observed_human_or_tumor_variant=False`).
- **Platform & Annotation Limits:** `GSE130116` (`1:5` sort) and `GSE303064` lack author cell-type labels; `GSE182434` is `CD19+CD20+` FACS-enriched; `GSE153697` is `n=1`; `Jardine 2021` is `donor_id='pooled'`; `Rscript`/`limma` is unbenchmarked locally (`python_smyth2004_ebayes_unbenchmarked_against_r_limma`); local GTEx v10 covers `9` measured tissues (`49` in HPA v26.0 IHC).
- **Third-Party Terms:** See [`docs/LICENSING_AND_DATA_TERMS.md`](../LICENSING_AND_DATA_TERMS.md) (`CC BY 4.0`, `CC BY-SA 3.0`, GTEx Open Access, SND controlled FASTQs, and DeepMind AlphaGenome Research-Only / Non-Commercial ToS).
