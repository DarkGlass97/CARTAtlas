# Phase 9B-4D — King 2021 Sparse Reference Adapter Reconstruction

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (RNA reference ingestion and metadata preservation only; no additional biological targets introduced)
**Final Verdict:** `RECONSTRUCTION_VERIFIED`

---

## 1. Files Changed and Why

| File | Action | Rationale |
| :--- | :--- | :--- |
| `src/preprocessing/scrna_adapters.py` | Modified | Added `KING_B_LINEAGE_STAGE_MAP` and `reconstruct_king2021_from_source` to extract `.raw.X` integer UMI counts into `layers["raw_counts"]`, preserve `.raw.var` feature order, and retain `*_Total` vs. `*_MBC` sorting fractions separately. |
| `src/preprocessing/__init__.py` | Modified | Exported `reconstruct_king2021_from_source`. |
| `tests/unit/test_king2021_adapter.py` | Created | Added 3 deterministic offline synthetic tests covering `.raw.X`/`.raw.var`, sparse integer UMI preservation, `*_Total` vs. `*_MBC` mapping, donor-by-fraction summary, invalid metadata rejection, data contract, and atomic overwrite protection. |
| `data/processed/king2021_tonsil_bcells_reconstructed.h5ad` | Created (gitignored) | Atomic reconstructed output (`686,951,824` bytes, `(25728, 19517)`); original `data/raw/bcell_reference/king2021_tonsil_bcells.h5ad` left untouched. |
| `docs/audit/PHASE9B_KING_ADAPTER_RECONSTRUCTION.md` | Created | This reconstruction and verification report. |

---

## 2. Source H5AD, `.raw.X` & `.raw.var` Handling

- **Source:** `data/raw/bcell_reference/king2021_tonsil_bcells.h5ad` (SHA-256 `604cd92bcae6a6f8078b02667aa16a34ebc8135454698886e746e54b47e39381`).
- **Feature & matrix alignment:** `.var_names` and `.raw.var_names` match 1-to-1 across all `19,517` Ensembl features (`VAR_EQ_RAW_VAR = True`). `.raw.X` (`42,280,117` non-zero integer UMI counts, `0` non-integer/negative) was extracted as sparse `int32` CSR into `layers["raw_counts"]`, while `X` (`float32` CSR, `log1p`-normalized `[0.1571, 8.0825]`) was preserved separately without dense conversion.
- **No ADT data:** Confirmed `obsm` contains only `['X_pca', 'X_umap']` and `uns` has no antibody channels; no ADT contract was created.

---

## 3. Donor, Sample & Sorting-Fraction Metadata

- **Original fields preserved:** `obs["donor_id"]`, `obs["source_sample_id"]` (`Sample`), `obs["published_stage_label"]` (`author_cell_type`), `obs["tissue_origin"] = "tonsil"`, `obs["age_group"]` (`development_stage`).
- **Sorting-fraction mapping:** `*_Total` -> `sorting_fraction = "Total"` (`source_sorting_label = "*_Total"`, `23,796` cells, `enriched_cell_types = "lymphocyte"`); `*_MBC` -> `sorting_fraction = "MBC_enriched"` (`source_sorting_label = "*_MBC"`, `1,932` cells, `enriched_cell_types = "memory B cell"`). Fractions are never merged.
- **Stage mapping:** `KING_B_LINEAGE_STAGE_MAP` preserves all `12` published stages including `preGC` (`Pre-GC`, `599` cells) and `prePB` (`Pre-PB`, `189` cells).

| Donor ID | `*_Total` Cells | `*_MBC` Cells | Total Cells | Both Fractions Present | Source Samples |
| :--- | ---: | ---: | ---: | :--- | :--- |
| `BCP2` | 1,353 | 0 | 1,353 | False | `BCP2_Total` |
| `BCP3` | 1,376 | 157 | 1,533 | True | `BCP3_MBC,BCP3_Total` |
| `BCP4` | 523 | 258 | 781 | True | `BCP4_MBC,BCP4_Total` |
| `BCP5` | 12,069 | 659 | 12,728 | True | `BCP5_MBC,BCP5_Total` |
| `BCP6` | 2,983 | 345 | 3,328 | True | `BCP6_MBC,BCP6_Total` |
| `BCP8` | 2,517 | 196 | 2,713 | True | `BCP8_MBC,BCP8_Total` |
| `BCP9` | 2,975 | 317 | 3,292 | True | `BCP9_MBC,BCP9_Total` |
| **Total** | **23,796** | **1,932** | **25,728** | **6 True, 1 False** | **13 samples** |

---

## 4. Data Contract & Provenance

- `validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)` passed (`value_scale="log1p_normalized"`, `gene_identifier_type="Ensembl_gene_id"`, `raw_counts_layer="raw_counts"`, `source_accession="KING_2021_TONSIL_ATLAS"`).
- `uns["source_provenance"]` records source SHA-256, `.raw.X` / `.raw.var` / `X` origins, `7` donor IDs, `Total` (`23,796`) vs. `MBC_enriched` (`1,932`) counts, and the full `donor_sorting_summary` table.

---

## 5. Test Results & Real-Data Parity

- **Targeted cross-dataset tests (`test_king2021_adapter.py`, `test_jardine2021_adapter.py`, `test_gse130116_sparse_adapter.py`, `test_gse182434_sparse_adapter.py`, `test_gse32018_microarray_adapter.py`, `test_phase3_preprocessing.py`):** **21 passed in 0.582s**.
- **Full offline suite (`python -m unittest discover -s tests -v`):** **`114` passed, `0` failed, `0` skipped** in `14.106s` (`111` prior + `3` new).
- **Real-data parity:** Shape `(25728, 19517)`, `686,951,824` bytes, `42,280,117` non-zeros in `layers["raw_counts"]`, **`0` raw-count mismatches** vs. source `.raw.X`, `3.72s` runtime, `1,789.6 MB` peak RSS.

---

## 6. Downstream Compatibility, Limitations & Final Verdict

- **Downstream compatibility:** `src/development_atlas.py` currently reads the raw source file directly, pools `*_Total` and `*_MBC` per donor, and omits `preGC`/`prePB`; wiring `king2021_tonsil_bcells_reconstructed.h5ad` in the integration phase will enable sorting-stratified (`Total` vs. `MBC_enriched`) analysis.
- **Final Verdict:** `RECONSTRUCTION_VERIFIED` — `data/processed/king2021_tonsil_bcells_reconstructed.h5ad` `(25728, 19517)` is reproducibly reconstructed from `king2021_tonsil_bcells.h5ad` with `0` raw-count mismatches across `42,280,117` non-zeros, exact donor and `*_Total` (`23,796`) / `*_MBC` (`1,932`) preservation, valid data contract, and `114 / 114` passing offline tests.
