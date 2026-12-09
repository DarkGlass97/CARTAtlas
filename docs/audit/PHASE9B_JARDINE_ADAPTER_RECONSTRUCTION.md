# Phase 9B-4B — Jardine 2021 RNA + ADT Reference Reconstruction

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (RNA & ADT reference reconstruction only; no additional biological targets introduced)
**Final Verdict:** `RECONSTRUCTION_VERIFIED`

---

## 1. Files Changed and Rationale

| File | Action | Rationale |
| :--- | :--- | :--- |
| `docs/audit/PHASE9B_NORMAL_BCELL_REFERENCE_SOURCE_AUDIT.md` | Modified (preflight) | Corrected combined B-lineage exclusion arithmetic (`2,241` `pre B progenitor` [`63.90%`] + `248` `pre pro B progenitor` [`7.07%`] = `2,489 / 3,507` [`70.97%`], rather than `63.9%`). |
| `src/preprocessing/scrna_adapters.py` | Modified | Added `JARDINE_B_LINEAGE_STAGE_MAP`, `_extract_jardine_target_adt`, `derive_jardine2021_blineage_subset`, and `reconstruct_jardine2021_from_source`. |
| `src/preprocessing/__init__.py` | Modified | Exported `reconstruct_jardine2021_from_source` and `derive_jardine2021_blineage_subset`. |
| `tests/unit/test_jardine2021_adapter.py` | Created | Added 3 deterministic offline synthetic tests covering `.raw.X` extraction, metadata-driven ADT channel selection, `obsm` alignment on slicing, `pre B`/`pre pro B` preservation, validation errors, and overwrite protection. |
| `data/processed/jardine2021_fetal_bm_citeseq_reconstructed.h5ad` | Created (gitignored) | Atomic full reconstruction (`346,186,886` bytes, `(8978, 35469)`). |
| `data/processed/jardine2021_fetal_bm_blineage_reconstructed.h5ad` | Created (gitignored) | Atomic B-lineage subset (`127,136,375` bytes, `(3507, 35469)`) derived directly from `jardine2021_fetal_bm_citeseq_reconstructed.h5ad`. |
| `docs/audit/PHASE9B_JARDINE_ADAPTER_RECONSTRUCTION.md` | Created | This reconstruction and verification report. |

---

## 2. Audit Arithmetic Correction

Recalculated all 5 source-defined B-lineage stages in `jardine2021_fetal_bm_citeseq.h5ad` (`n = 3,507` B-lineage cells out of `8,978` total):

| Source Stage (`cell.labels`) | Cells | % of B-Lineage (`3,507`) | Canonical Stage (`bcell_stage`) |
| :--- | ---: | ---: | :--- |
| `pre pro B progenitor` | 248 | 7.07% | `Pre-Pro-B` |
| `pro B progenitor` | 366 | 10.44% | `Pro-B` |
| `pre B progenitor` | 2,241 | 63.90% | `Pre-B (unsplit)` |
| `immature B cell` | 403 | 11.49% | `Immature B` |
| `naive B cell` | 249 | 7.10% | `Mature Naive B` |
| **Total B-Lineage** | **3,507** | **100.00%** | — |

- Combined `pre B progenitor` (`2,241`) + `pre pro B progenitor` (`248`) = **`2,489 / 3,507` (`70.97%`)**, whereas `63.90%` applies to `pre B progenitor` alone. Both are now preserved in `bcell_stage` and `published_stage_label`.

---

## 3. RNA Extraction & ADT Channel Alignment

- **RNA (`layers["raw_counts"]` & `X`):** Extracted `.raw.X` (`22,131,157` non-zeros) as `int32` CSR into `layers["raw_counts"]` without dense conversion, preserving normalized `X` (`float32` CSR, `20,068,367` non-zeros) and all `8,978 × 35,469` Ensembl features.
- **ADT (`obsm["adt_raw_counts"]` & `obsm["adt"]`):** Dynamically mapped `uns["antibody_features"]` (`198` unique proteins) to extract strictly `["CD19", "CD20", "CD22"]` (`CD19` pos `12`, `bg_mean=6.3816`; `CD20` pos `20`, `bg_mean=-0.1732`; `CD22` pos `87`, `bg_mean=5.1895`).
  - `obsm["adt_raw_counts"]`: `int32` DataFrame indexed by `obs_names` (integer raw ADT counts).
  - `obsm["adt"]`: `float32` DataFrame indexed by `obs_names` (background-normalized ADT values).
  - Both slice automatically 1-to-1 when AnnData observations are subsetted; the remaining `195` non-target ADT channels are excluded from active outputs.

---

## 4. B-Lineage Subset Derivation, Provenance & Data Contracts

- **Subset derivation:** `jardine2021_fetal_bm_blineage_reconstructed.h5ad` `(3507, 35469)` was derived directly from `full_adata` (`7,765,451` RNA non-zeros), preserving exact `obs_names`, stage labels, and aligned `obsm["adt_raw_counts"]` / `obsm["adt"]`.
- **Contracts:** RNA validated via `validate_data_contract(..., expected_assay_type="scrna_seq", require_raw_counts=True)` (`value_scale="log1p_normalized"`, `gene_identifier_type="Ensembl_gene_id"`, `raw_counts_layer="raw_counts"`). ADT metadata/contract recorded separately in `uns["adt_contract"]` (`assay_type="cite_seq_adt"`, `raw_adt_obsm_key="adt_raw_counts"`, `normalized_adt_obsm_key="adt"`).

---

## 5. Test Results & Real-Data Parity

- **Targeted tests (`test_jardine2021_adapter.py` + `test_phase3_preprocessing.py`):** `8` passed in `0.239s`.
- **Full offline suite (`python -m unittest discover -s tests -v`):** **`111` passed, `0` failed, `0` skipped** in `14.305s` (`108` prior + `3` new).
- **Real-data parity:**
  - Full RNA `layers["raw_counts"]` vs. source `.raw.X`: **`0` mismatches** (`22,131,157` non-zeros).
  - Full raw ADT `obsm["adt_raw_counts"]` vs. `uns["antibody_raw.X"]`: **`0` mismatches** (`CD19`, `CD20`, `CD22`).
  - Full normalized ADT `obsm["adt"]` vs. `uns["antibody.X"]`: **`0.0` max diff**.
  - B-lineage subset (`3,507` cells) vs. full reconstructed H5AD: **`0` RNA mismatches**, **`0` raw ADT mismatches**, **`0.0` normalized ADT max diff**.
- **Runtime & Peak Memory:** `2.37s`, peak RSS `1,499.2 MB`.

---

## 6. Unresolved Limitations & Final Verdict

- **Limitations:** Jardine `donor_id` is `'pooled'` (`fifth LMP month stage`), representing a pooled-donor fetal BM cohort (`single_donor_or_pooled_descriptive_only`); `src/development_atlas.py::JARDINE_STAGE_MAP` and `config/dataset_manifest.yaml` remain to be wired to the reconstructed H5ADs in the integration phase.
- **Final Verdict:** `RECONSTRUCTION_VERIFIED` — Both `jardine2021_fetal_bm_citeseq_reconstructed.h5ad` `(8978, 35469)` and `jardine2021_fetal_bm_blineage_reconstructed.h5ad` `(3507, 35469)` are reproducibly reconstructed with exact RNA and 3-target ADT parity (`0` mismatches), aligned `obsm` slicing, preserved `pre B progenitor` (`2,241`) and `pre pro B progenitor` (`248`) stages, valid contracts, and `111 / 111` passing offline tests.
