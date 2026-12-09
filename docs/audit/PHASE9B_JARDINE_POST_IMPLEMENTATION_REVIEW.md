# Phase 9B-4C — Jardine 2021 Post-Implementation Code and Regression Audit

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (read-only code, parity, alignment, and regression audit; no biological targets added)
**Final Verdict:** `APPROVED_WITH_RECOMMENDATIONS`

---

## 1. Repository State

- **Branch & Commit:** `phase9-release-remediation` at `ed37702ba37fc7f00904662152135a324680b0b7`.
- **Tracked `git diff --stat`:** `27` tracked files modified (`5534 insertions(+), 2195 deletions(-)`), all from Phases 1–8 prior to Phase 9B.
- **Phase 9B-4B files (untracked):** `src/preprocessing/scrna_adapters.py`, `src/preprocessing/__init__.py`, `tests/unit/test_jardine2021_adapter.py`, `docs/audit/PHASE9B_JARDINE_ADAPTER_RECONSTRUCTION.md`, plus preflight arithmetic fix in `docs/audit/PHASE9B_NORMAL_BCELL_REFERENCE_SOURCE_AUDIT.md`.
- **Reconstructed H5ADs (gitignored by `.gitignore` line 17 `*.h5ad`):**
  - `data/processed/jardine2021_fetal_bm_citeseq_reconstructed.h5ad` (`346,186,886` bytes)
  - `data/processed/jardine2021_fetal_bm_blineage_reconstructed.h5ad` (`127,136,375` bytes)
- **Existing files confirmed untouched:** `jardine2021_fetal_bm_citeseq.h5ad` (`170,199,028` bytes), `gse130116_rr_ball_reconstructed.h5ad` (`3,037,686,639` bytes), `gse182434_lbcl_reconstructed.h5ad` (`837,909,840` bytes), `gse32018_mcl_bulk_reconstructed.h5ad` (`7,916,432` bytes), and all prior Phase 9 audit reports.

---

## 2. Complete Code Review

- `reconstruct_jardine2021_from_source` and `derive_jardine2021_blineage_subset` (`src/preprocessing/scrna_adapters.py` lines 1274–1558):
  - Extracts `.raw.X` as sparse `int32` CSR into `layers["raw_counts"]` without dense conversion, validates `var_names == raw.var_names`, and preserves normalized `X` separately.
  - `_extract_jardine_target_adt` validates `(n_obs, 198)` alignment, rejects duplicate/empty antibody names or non-integer raw ADT counts, maps `CD19`, `CD20`, and `CD22` dynamically via `antibody_features["protein"]` (indices `12`, `20`, `87`), and stores strictly those 3 channels in observation-aligned `obsm["adt_raw_counts"]` and `obsm["adt"]` DataFrames.
  - Refuses `jardine2021_fetal_bm_citeseq.h5ad` and existing destinations; writes via `.tmp.h5ad` + `os.replace`.

---

## 3. Independent RNA & ADT Parity, Antibody Metadata & Alignment

| Check | Result |
| :--- | :--- |
| Full RNA shape & uniqueness | `(8978, 35469)`, `8,978` unique `obs_names` |
| B-lineage subset shape & uniqueness | `(3507, 35469)`, `3,507` unique `obs_names` |
| Full RNA `layers["raw_counts"]` vs. `.raw.X` | `22,131,157` non-zeros, **`0` mismatches** |
| Subset RNA `layers["raw_counts"]` vs. full | `7,765,451` non-zeros, **`0` mismatches** |
| Target ADT channels (`obsm["adt_raw_counts"]`, `obsm["adt"]`) | Strictly `['CD19', 'CD20', 'CD22']` (indices `12, 20, 87`) |
| Full & subset raw ADT vs. `uns["antibody_raw.X"]` | **`0` mismatches** |
| Full & subset normalized ADT vs. `uns["antibody.X"]` | **`0.0` max abs diff** |
| `adt_contract` & `data_contract` | Both valid (`scrna_seq` + `cite_seq_adt`) |
| AnnData slicing test (`fa_mem[:10].copy()`) | `obsm["adt_raw_counts"]` & `obsm["adt"]` sliced 1-to-1 (`(10, 3)`) |

---

## 4. Developmental-Stage & B-Lineage Subset Verification

- All `32` source stages in `jardine2021_fetal_bm_citeseq.h5ad` (`8,978` cells) match `published_stage_label` 100% (`ALL_32_STAGES_MATCH_SOURCE: True`).
- B-lineage subset (`3,507` cells) preserves exact relative order and all `5` B-lineage stages: `pre B progenitor` (`2,241`, `63.90%`), `immature B cell` (`403`, `11.49%`), `pro B progenitor` (`366`, `10.44%`), `naive B cell` (`249`, `7.10%`), `pre pro B progenitor` (`248`, `7.07%`); combined `pre B progenitor` + `pre pro B progenitor` = `2,489 / 3,507` (`70.97%`).

---

## 5. Cross-Dataset Regression & Full Offline Tests

- **Targeted cross-dataset tests (`test_jardine2021_adapter.py`, `test_gse130116_sparse_adapter.py`, `test_gse182434_sparse_adapter.py`, `test_gse32018_microarray_adapter.py`, `test_phase3_preprocessing.py`):** **18 passed in 0.516s**.
- **Full offline test suite (`python -m unittest discover -s tests -v`):** **`111` passed, `0` failed, `0` skipped** in `14.149s`.

---

## 6. Memory Assessment & Remaining Recommendations

- **Memory assessment:** `1,499.2 MB` peak RSS and `2.37s` runtime are consistent with loading the `170 MB` `8,978 × 35,469` source H5AD and writing two sparse-RNA + 3-channel-ADT H5ADs (`346 MB` and `127 MB`).

| Severity | Finding | Location | Recommendation |
| :--- | :--- | :--- | :--- |
| `MODERATE` | `src/development_atlas.py::JARDINE_STAGE_MAP` and `config/dataset_manifest.yaml` still point to the raw source file and drop `pre B progenitor` / `pre pro B progenitor`. | `src/development_atlas.py`, `config/dataset_manifest.yaml` | Wire `jardine2021_fetal_bm_blineage_reconstructed.h5ad` and updated stage map in the integration phase. |
| `LOW` | `anndata` emits a `FutureWarning` for `/` characters inside `uns["adt_contract"]["original_source_*_key"]` string/dict keys during HDF5 write. | `src/preprocessing/scrna_adapters.py` | Optional cleanup: avoid `/` in `uns` dict keys if future `anndata` versions disallow them. |

---

## 7. Final Verdict

- **Verdict:** `APPROVED_WITH_RECOMMENDATIONS` — Code quality, exact RNA and 3-target ADT parity (`0` mismatches), `obsm` slicing alignment, preservation of all `3,507` B-lineage cells (`2,241` `pre B progenitor` + `248` `pre pro B progenitor`), cross-dataset regression (`18 / 18`), and full offline tests (`111 / 111`) are all independently verified.
