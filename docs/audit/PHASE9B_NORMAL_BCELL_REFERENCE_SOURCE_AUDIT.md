# Phase 9B-4A — Normal B-Cell Reference Source and Metadata Audit

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (read-only source and metadata audit; no biological targets added)

---

## 1. Repository and Reference-File Inventory

- **Branch & Commit:** `phase9-release-remediation` at `ed37702ba37fc7f00904662152135a324680b0b7` (`109` entries in `git status --porcelain=v1 -uall` prior to this report).

| File Path | Size (Bytes) | SHA-256 Checksum | Role |
| :--- | ---: | :--- | :--- |
| `data/raw/bcell_reference/jardine2021_fetal_bm_citeseq.h5ad` | 170,199,028 | `7fcd1c0647069892b920ee94ea6e0186efe71c0dec0a86757297aaaedd0973a0` | Jardine et al. 2021 Fetal BM CITE-seq (CELLxGENE source) |
| `data/raw/bcell_reference/king2021_tonsil_bcells.h5ad` | 214,369,325 | `604cd92bcae6a6f8078b02667aa16a34ebc8135454698886e746e54b47e39381` | King et al. 2021 Pediatric Tonsil B cells (CELLxGENE source) |
| `data/processed/bcell_development_reference_combined.h5ad` | 4,511,675 | — (processed) | Legacy combined 30-gene reference (`29,255 × 30`) |
| `data/raw/GSE184031/GSE184031_RAW.tar` | 66,426,880 | — | Excluded CD19-depleted MCL PBMC cohort |
| `data/raw/GSE184031/GSE184031_series_matrix.txt.gz` | 2,853 | — | Excluded GSE184031 series matrix |

- **Callers:** `src/preprocessing/scrna_adapters.py::preprocess_normal_bcell_reference` and `src/development_atlas.py::generate_phase6_bcell_development_outputs`.

---

## 2. Jardine 2021 RNA Data Integrity (`jardine2021_fetal_bm_citeseq.h5ad`)

- **Shape:** `(8978, 35469)` (`8,978` unique cells × `35,469` Ensembl features with `var["gene_symbols"]` / `var["feature_name"]`).
- **Matrices:**
  - `X`: `csr_matrix` (`float32`, `20,068,367` nnz) — normalized expression.
  - `raw.X`: `csr_matrix` (`float32`, `22,131,157` nnz), range `[1.0, 15664.0]`, **`non_int = 0`, `neg = 0`** — verified integer raw RNA UMI counts.
  - `layers`: empty (`[]`).
- **Metadata:** `obs["donor_id"] = "pooled"` (`8,978`), `obs["lanes"] = "SIGAH2_SIGAH12"` (`8,978`), `obs["tissue"] = "bone marrow"` (`8,978`), `obs["development_stage"] = "fifth LMP month stage"` (`8,978`).

---

## 3. Jardine 2021 ADT Matrix & Antibody-Feature Validation

- **`uns["antibody_raw.X"]`:** Dense `float32` `ndarray`, shape `(8978, 198)`, range `[0.0, 3338.0]`, **`non_int = 0`, `neg = 0`** (integer raw ADT counts).
- **`uns["antibody.X"]`:** Dense `float32` `ndarray`, shape `(8978, 198)`, range `[-4.5197, 147.7354]`, `1,777,644` non-integers, `983,173` negative values (background-normalized ADT values).
- **`uns["antibody_features"]`:** `pd.DataFrame` `(198, 2)` with columns `['bg_mean', 'protein']` and `198` unique antibody index names (`0` missing/duplicate).
- **Target ADT channels:**
  - `CD19`: position `12` (`bg_mean = 6.3816`, `protein = 'CD19'`)
  - `CD20`: position `20` (`bg_mean = -0.1732`, `protein = 'CD20'`)
  - `CD22`: position `87` (`bg_mean = 5.1895`, `protein = 'CD22'`)

---

## 4. RNA / ADT Cell Alignment Assessment

- In the un-sliced `jardine2021_fetal_bm_citeseq.h5ad`, RNA `n_obs = 8,978` matches `antibody.X.shape[0] = 8,978` and `antibody_raw.X.shape[0] = 8,978`.
- **Critical slicing risk:** Because `antibody.X` and `antibody_raw.X` reside in `adata.uns` rather than `adata.obsm`, standard AnnData slicing (`adata[keep_mask]`) subsets `obs`, `X`, and `raw.X` while leaving `uns["antibody.X"]` and `uns["antibody_raw.X"]` at `(8978, 198)` — silently breaking RNA/ADT row alignment.
- Furthermore, `src/development_atlas.py::_extract_embedded_adt` only checks `adata.obsm["protein"]` / `adata.obsm["adt"]` and ignores `uns["antibody*"]`, causing Phase 6 to falsely report `0` ADT channels (`0 CITE-seq ADT protein channels present in CELLxGENE file`).

---

## 5. Developmental-Stage Metadata & the 2,241 Excluded `pre B progenitor` Cells

- Out of `8,978` total cells in `jardine2021_fetal_bm_citeseq.h5ad`, `3,507` belong to B-lineage stages and `5,471` are non-B myeloid/erythroid/stromal populations:
  - `pre B progenitor`: `2,241`
  - `immature B cell`: `403`
  - `pro B progenitor`: `366`
  - `naive B cell`: `249`
  - `pre pro B progenitor`: `248`
- **Why `2,241` `pre B progenitor` cells were excluded:** `bcell_development_reference_combined.h5ad` retains all `3,507` Jardine B-lineage cells (`pre B progenitor = 2,241` [`63.90%`], `immature B cell = 403` [`11.49%`], `pro B progenitor = 366` [`10.44%`], `naive B cell = 249` [`7.10%`], `pre pro B progenitor = 248` [`7.07%`]), whereas `src/development_atlas.py::JARDINE_STAGE_MAP` only maps `pro B progenitor`, `immature B cell`, and `naive B cell` (`1,018` cells, `29.03%`), excluding `2,241` `pre B progenitor` (`63.90%`) and `248` `pre pro B progenitor` (`7.07%`) cells — `2,489 / 3,507` (`70.97%`) combined — because the canonical 12-stage schema splits Pre-B into `Large Pre-B` / `Small Pre-B` and Jardine's label is unsplit. Excluding `70.97%` (`2,489 / 3,507`) of Jardine's B-lineage cells silently is unsupported; `pre B progenitor` and `pre pro B progenitor` should be preserved under explicit stage labels.

---

## 6. King 2021 Raw-Count, Metadata & Sorting-Fraction Reconciliation (`king2021_tonsil_bcells.h5ad`)

- **Shape:** `(25728, 19517)` (`25,728` unique cells × `19,517` genes, all `Lineage == 'B Cells'`, `tissue == 'tonsil'`).
- **Matrices:** `X` (`csr_matrix`, `float32`, `42,280,117` nnz) and `raw.X` (`csr_matrix`, `float32`, `42,280,117` nnz, range `[1.0, 4951.0]`, **`non_int = 0`, `neg = 0`** — verified integer raw RNA UMI counts).
- **Developmental stages (`author_cell_type`):** `Naive` (`6,397`), `Cycling` (`6,298`), `GC` (`3,720`), `MBC` (`2,108`), `DZ GC` (`1,857`), `Plasmablast` (`1,584`), `Activated` (`1,143`), `MBC FCRL4+` (`1,124`), `LZ GC` (`599`), `preGC` (`599`), `prePB` (`189`), `FCRL2/3high GC` (`110`). (`KING_STAGE_MAP` currently omits `preGC` and `prePB`.)
- **Donor-level `*_Total` vs. `*_MBC` sorting fractions (`obs["Sample"]`):** `6` of `7` donors contain both sorting fractions (`enriched_cell_types`: `lymphocyte` `23,796` vs. `memory B cell` `1,932`):

| Donor ID | `*_Total` Cells | `*_MBC` Cells | Total Cells | Age Stage (`development_stage`) |
| :--- | ---: | ---: | ---: | :--- |
| `BCP2` | 1,353 | 0 | 1,353 | `6-year-old stage` (`10x 3' v2`) |
| `BCP3` | 1,376 | 157 | 1,533 | `6-year-old stage` |
| `BCP4` | 523 | 258 | 781 | `6-year-old stage` |
| `BCP5` | 12,069 | 659 | 12,728 | `3-year-old stage` |
| `BCP6` | 2,983 | 345 | 3,328 | `5-year-old stage` |
| `BCP8` | 2,517 | 196 | 2,713 | `3-year-old stage` |
| `BCP9` | 2,975 | 317 | 3,292 | `9-year-old stage` |
| **Total** | **23,796** | **1,932** | **25,728** | **7 donors, 13 samples** |

---

## 7. GSE184031 and GSE132509 Status

- **GSE184031 (`EXCLUDED_WITH_JUSTIFICATION`):** Local source (`GSE184031_RAW.tar`, `GSE184031_series_matrix.txt.gz`) and processed (`gse184031_mcl_tme.h5ad`) files exist, but `config/dataset_manifest.yaml` marks `inclusion_status = "excluded"` because samples are **CD19-depleted methanol-fixed PBMCs** (`Stage_IV_MCL`). Remains excluded from malignant B-cell and normal B-cell developmental analyses.
- **GSE132509 (`BLOCKED`):** `version = "pending_download"`, `inclusion_status = "pending_download"`, `downloaded_file_urls = []`. No local raw or H5AD files exist; contains `3` healthy pediatric PBMMC controls + `8` diagnosis-only pediatric ALL samples (`not_paired_relapse`). Remains blocked until downloaded and audited separately.

---

## 8. Current Adapter Risks & Modality-Specific Data-Contract Requirements

- **Current adapter gaps (`preprocess_normal_bcell_reference` in `src/preprocessing/scrna_adapters.py`):**
  1. Ignores `.raw.X` and sets `raw_counts_available=False` even though both Jardine and King `.raw.X` contain verified integer UMI counts.
  2. Does not extract or align Jardine's `uns["antibody.X"]` / `uns["antibody_raw.X"]` into observation-aligned `obsm` DataFrames before subsetting.
  3. Does not preserve King's `Sample` (`*_Total` vs `*_MBC`) sorting fractions into `sorting_fraction`.
- **Contract requirements:**
  - **Jardine RNA & King RNA:** `assay_type = "scrna_seq"`, `raw_counts_available = True`, `raw_counts_layer = "raw_counts"` (populated from `.raw.X`), `X` normalized, explicit `donor_id`, `published_stage_label`, `tissue_origin`, and `sorting_fraction` (`*_Total` vs `*_MBC` for King).
  - **Jardine ADT (separate from RNA raw-count contract):** Store aligned `(n_obs, 198)` ADT matrices in `obsm` (e.g. `obsm["adt_raw_counts"]` and `obsm["adt_normalized"]` as `pd.DataFrame` indexed by `obs_names` with `antibody_features` columns) so AnnData slicing preserves 1-to-1 row alignment, plus `uns["adt_provenance"]` documenting raw integer vs. background-normalized semantics. Never interpret ADT as CAR-accessible epitope density or clinical antigen positivity.

---

## 9. Dataset-Specific Readiness Verdicts

| Dataset | Verdict | Rationale |
| :--- | :--- | :--- |
| **Jardine 2021** (`jardine2021_fetal_bm_citeseq.h5ad`) | `READY_WITH_CONDITIONS` | Verified integer RNA (`raw.X`) and ADT (`uns["antibody_raw.X"]`) sources; requires aligned `obsm` ADT extraction before slicing, `raw_counts` preservation, and retaining `pre B progenitor` (`2,241` cells) / `pre pro B progenitor` (`248` cells). |
| **King 2021** (`king2021_tonsil_bcells.h5ad`) | `READY_WITH_CONDITIONS` | Verified integer RNA (`raw.X`) and donor/stage metadata; requires `raw_counts` preservation and explicit `*_Total` vs. `*_MBC` sorting-fraction separation. |
| **GSE184031** | `EXCLUDED_WITH_JUSTIFICATION` | CD19-depleted methanol-fixed MCL PBMCs; unsuitable for normal B-cell development or malignant B-cell target quantification. |
| **GSE132509** | `BLOCKED` | `pending_download` in manifest; no local raw or H5AD files available. |
