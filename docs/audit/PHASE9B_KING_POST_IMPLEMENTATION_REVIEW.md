# Phase 9B-4E — King 2021 Independent Post-Implementation Review

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (read-only code, parity, sorting, stage, and regression review; no biological targets added)
**Final Verdict:** `APPROVED_WITH_RECOMMENDATIONS`

---

## 1. Repository State

- **Branch & Commit:** `phase9-release-remediation` at `ed37702ba37fc7f00904662152135a324680b0b7` (`115` entries in `git status --porcelain=v1 -uall` prior to this report).
- **Reconstructed H5AD status:** `data/processed/king2021_tonsil_bcells_reconstructed.h5ad` (`686,951,824` bytes) is **gitignored** by `.gitignore` line 17 (`*.h5ad`).
- **Source preservation:** `data/raw/bcell_reference/king2021_tonsil_bcells.h5ad` (`214,369,325` bytes) and all prior reconstructed H5ADs and reports remain untouched.

---

## 2. Code Review (`src/preprocessing/scrna_adapters.py`, `test_king2021_adapter.py`)

- `reconstruct_king2021_from_source` (lines 1577–1734):
  - Validates unique `obs_names`, `.raw` presence, `var_names == raw.var_names`, non-null `donor_id` / `Sample` / `author_cell_type`, and non-negative integer `.raw.X` counts.
  - Extracts `.raw.X` as sparse `int32` CSR into `layers["raw_counts"]` and preserves sparse `float32` `X` separately without dense conversions.
  - Refuses `king2021_tonsil_bcells.h5ad` and existing destinations; writes via `.tmp.h5ad` + `os.replace`.

---

## 3. Independent Count Parity & Normalized `X` Verification

- **Shape & uniqueness:** `(25728, 19517)`, `25,728` unique `obs_names`, exact `var_names` and `raw.var_names` order.
- **`layers["raw_counts"]` parity:** `42,280,117` non-zero integer entries, `0` non-integer/negative values, **`0` mismatches** against source `.raw.X`.
- **`X` parity & scale:** `42,280,117` non-zero `float32` entries, **`0` mismatches** against source `.X` (`log1p`-normalized on full pre-filter library size; `expm1(X) * totals_filtered / raw_counts` median `9823.4`).

---

## 4. Donor, Sorting-Fraction & Developmental-Stage Validation

- **Sorting fractions:** `*_Total` -> `Total` (`23,796` cells); `*_MBC` -> `MBC_enriched` (`1,932` cells); `source_sorting_label` preserved separately (`*_Total`, `*_MBC`).
- **Donor-by-fraction breakdown (`7` donors, `6` with both fractions, `BCP2` with `BCP2_Total` only = `1,353` cells):** `BCP2` (`1,353` Total / `0` MBC), `BCP3` (`1,376` / `157`), `BCP4` (`523` / `258`), `BCP5` (`12,069` / `659`), `BCP6` (`2,983` / `345`), `BCP8` (`2,517` / `196`), `BCP9` (`2,975` / `317`); sum = `25,728`.
- **All `12` developmental stages (`author_cell_type` -> `published_stage_label`):** `Naive` (`6,397`), `Cycling` (`6,298`), `GC` (`3,720`), `MBC` (`2,108`), `DZ GC` (`1,857`), `Plasmablast` (`1,584`), `Activated` (`1,143`), `MBC FCRL4+` (`1,124`), `preGC` (`599` -> `Pre-GC`), `LZ GC` (`599`), `prePB` (`189` -> `Pre-PB`), `FCRL2/3high GC` (`110`); sum = `25,728`.

---

## 5. Data Contract & Provenance

- `validate_data_contract(rec, expected_assay_type="scrna_seq", require_raw_counts=True)` passed (`value_scale="log1p_normalized"`, `gene_identifier_type="Ensembl_gene_id"`, `raw_counts_layer="raw_counts"`, `source_accession="KING_2021_TONSIL_ATLAS"`).
- `uns["source_provenance"]` records source SHA-256, `.raw.X`/`.raw.var`/`X` origins, `7` donors, `Total` (`23,796`) / `MBC_enriched` (`1,932`) counts, and `donor_sorting_summary` (highlighting `BCP2` `both_fractions_present = False`). Confirmed `"adt_contract" not in rec.uns`.

---

## 6. Downstream Integration Risks (`src/development_atlas.py`)

1. **Direct raw source read (`src/development_atlas.py` lines 856–866):** `generate_phase6_bcell_development_outputs` loads `data/raw/bcell_reference/king2021_tonsil_bcells.h5ad` directly via `_slice_reference_h5ad_three_targets` instead of `king2021_tonsil_bcells_reconstructed.h5ad` (`layers["raw_counts"]`).
2. **Silent `Total` + `MBC` pooling (lines 797, 857–876):** Groups solely by `donor_id`, pooling `*_Total` (`23,796`) and `*_MBC` (`1,932`) within the `6` paired donors.
3. **Omitted stages (`KING_STAGE_MAP` lines 57–68):** Omits `preGC` (`599` cells) and `prePB` (`189` cells), dropping `788` cells during stage mapping.
4. **Minimum integration changes needed:** Point Phase 6 to `king2021_tonsil_bcells_reconstructed.h5ad`, stratify by `sorting_fraction` (`Total` vs. `MBC_enriched`), and include `preGC` / `prePB` in `KING_STAGE_MAP`.

---

## 7. Cross-Dataset Regression, Full Tests & Memory Assessment

- **Targeted cross-dataset tests (`King`, `Jardine`, `GSE130116`, `GSE182434`, `GSE32018`, `Phase 3`):** **21 passed in 0.619s**.
- **Full offline suite (`python -m unittest discover -s tests -v`):** **`114` passed, `0` failed, `0` skipped** in `14.608s`.
- **Memory & output size (`1,789.6 MB` peak RSS, `686,951,824` bytes):** Consistent with holding both `X` (`float32` CSR, `42.28M` nnz) and `layers["raw_counts"]` (`int32` CSR, `42.28M` nnz) plus `obs`/`var` metadata without dense conversion.

---

## 8. Remaining Recommendations & Final Verdict

| Severity | Finding | Location | Recommendation |
| :--- | :--- | :--- | :--- |
| `MODERATE` | `src/development_atlas.py` still loads raw King H5AD, pools `Total`/`MBC`, and omits `preGC`/`prePB`. | `src/development_atlas.py` | Wire `king2021_tonsil_bcells_reconstructed.h5ad`, stratify by `sorting_fraction`, and add `preGC`/`prePB` in integration phase. |
| `LOW` | `reconstructed.h5ad` stores both `X` and `layers["raw_counts"]` (`686.95 MB` vs `214.37 MB` source), which is expected for uncompressed dual-scale storage. | `src/preprocessing/scrna_adapters.py` | Acceptable; optionally enable HDF5 `gzip` compression if smaller disk footprint is desired later. |

- **Final Verdict:** `APPROVED_WITH_RECOMMENDATIONS` — Code correctness, exact `.raw.X` (`0` mismatches) and `.X` (`0` mismatches) parity, donor and `*_Total`/`*_MBC` stratification, all `12` developmental stages, data contract, cross-dataset regression (`21 / 21`), and full offline tests (`114 / 114`) are independently verified.
