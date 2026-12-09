# Phase 9B — GSE130116 Barcode, Feature, and Matrix Dimension Validation

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (structural/source validation only; no target analysis performed)
**Verdict:** `VERIFIED`

---

## 1. Repository-Wide Search, File Paths, Sizes, and Checksums

A repository-wide search (`find . -maxdepth 5`) for `GSE130116_barcodes.tsv.gz`, `GSE130116_features.tsv.gz`, and `GSE130116_RAW.tar*` located exactly one copy of each expected file, all under `data/raw/GSE130116/`. No `.part_download` or duplicate copies exist.

| File Path | Size (Bytes) | SHA-256 Checksum | Integrity Status |
| :--- | ---: | :--- | :--- |
| `data/raw/GSE130116/GSE130116_RAW.tar` | 1,185,290,240 | `1c52c6d5293e15945a2fd6b5e4fc3226c4608540c87c892ec954a948f47e2278` | Valid TAR; all 24 `.matrix.mtx.gz` members passed full streamed gzip CRC/EOF verification |
| `data/raw/GSE130116/GSE130116_barcodes.tsv.gz` | 2,550,196 | `750df68d888f18f1300f12918c0d4f56e003b7c4778eb0d7430fc7c1d45fc42e` | Passed `gzip -t` |
| `data/raw/GSE130116/GSE130116_features.tsv.gz` | 304,728 | `7fa9dec83e1f504114fe6815e75ceb5571d1c172e7a58a13b0903491f3cf8d63` | Passed `gzip -t` |
| `data/raw/GSE130116/GSE130116_series_matrix.txt.gz` | 4,343 | `279a924050c3e48243223236aa978d81edc8cb9129851b6ea8bab7dc4ae599f4` | Readable GEO series metadata (24 GSMs) |

---

## 2. Barcode and Feature Record Counts

Inspected read-only via `gzip.open` without modifying or decompressing files to disk:

- **`GSE130116_barcodes.tsv.gz`**:
  - Total records: `737,280`
  - Unique barcodes: `737,280`
  - First record: `AAACCTGAGAAACCAT-1`
  - Last record: `TTTGTCATCTTTCCTC-1`
  - Interpretation: Matches the standard 10x Genomics Chromium v2 737,280-barcode whitelist (raw unfiltered barcode axis).
- **`GSE130116_features.tsv.gz`**:
  - Total records: `33,538`
  - Unique Ensembl feature IDs (column 1): `33,538`
  - Feature types (column 3): `['Gene Expression']`
  - First record: `['ENSG00000243485', 'MIR1302-2HG', 'Gene Expression']`

---

## 3. TAR Archive Inventory and Per-Sample Matrix Dimension Comparison

`data/raw/GSE130116/GSE130116_RAW.tar` was inspected in-memory via `tarfile` and `gzip.GzipFile` **without extracting any member to disk**.

- Total TAR members: `24` (all unique `.matrix.mtx.gz` files; no per-sample barcode or feature files inside the TAR).
- All 24 members passed full streamed gzip decompression integrity (`CRC/EOF` verified).
- All 24 members share the Matrix Market header `%%MatrixMarket matrix coordinate integer general`.
- Every single matrix reports dimension line `33538 737280 <nnz>`, matching `GSE130116_features.tsv.gz` (`33,538` features) and `GSE130116_barcodes.tsv.gz` (`737,280` barcodes) exactly.

| # | TAR Member Filename | Uncompressed/TAR Member Size (Bytes) | Gzip Stream Check | Matrix Rows (Features) | Matrix Cols (Barcodes) | Non-Zero Entries (`nnz`) | Matches `33,538` Features & `737,280` Barcodes |
| ---: | :--- | ---: | :--- | ---: | ---: | ---: | :--- |
| 1 | `GSM3732336_ETV001_NYU_DIAGNOSIS.matrix.mtx.gz` | 77,432,319 | Passed | 33,538 | 737,280 | 19,372,135 | Yes |
| 2 | `GSM3732337_ETV001_NYU_RELAPSE.matrix.mtx.gz` | 72,994,458 | Passed | 33,538 | 737,280 | 18,017,853 | Yes |
| 3 | `GSM3732338_ETV002_COG_DIAGNOSIS.matrix.mtx.gz` | 37,492,277 | Passed | 33,538 | 737,280 | 8,843,859 | Yes |
| 4 | `GSM3732339_ETV002_COG_RELAPSE.matrix.mtx.gz` | 58,482,904 | Passed | 33,538 | 737,280 | 13,992,675 | Yes |
| 5 | `GSM3732340_ETV002_COG_REMISSION.matrix.mtx.gz` | 49,615,440 | Passed | 33,538 | 737,280 | 11,824,959 | Yes |
| 6 | `GSM3732341_ETV003_SJ_DIAGNOSIS.matrix.mtx.gz` | 47,991,922 | Passed | 33,538 | 737,280 | 11,659,372 | Yes |
| 7 | `GSM3732342_ETV003_SJ_RELAPSE.matrix.mtx.gz` | 45,966,630 | Passed | 33,538 | 737,280 | 11,112,537 | Yes |
| 8 | `GSM3732343_ETV003_SJ_REMISSION.matrix.mtx.gz` | 79,829,036 | Passed | 33,538 | 737,280 | 19,196,327 | Yes |
| 9 | `GSM3732344_ETV004_COG_DIAGNOSIS.matrix.mtx.gz` | 50,401,322 | Passed | 33,538 | 737,280 | 12,013,536 | Yes |
| 10 | `GSM3732345_ETV004_COG_RELAPSE.matrix.mtx.gz` | 29,277,904 | Passed | 33,538 | 737,280 | 6,875,874 | Yes |
| 11 | `GSM3732346_ETV004_COG_REMISSION.matrix.mtx.gz` | 37,625,475 | Passed | 33,538 | 737,280 | 8,881,570 | Yes |
| 12 | `GSM3732347_ETV005_COG_DIAGNOSIS.matrix.mtx.gz` | 41,065,165 | Passed | 33,538 | 737,280 | 9,688,717 | Yes |
| 13 | `GSM3732348_ETV005_COG_RELAPSE.matrix.mtx.gz` | 38,257,364 | Passed | 33,538 | 737,280 | 9,112,733 | Yes |
| 14 | `GSM3732349_ETV005_COG_REMISSION.matrix.mtx.gz` | 33,310,967 | Passed | 33,538 | 737,280 | 7,870,786 | Yes |
| 15 | `GSM3732350_HEALTHY001_LONZA_CD45.matrix.mtx.gz` | 33,790,892 | Passed | 33,538 | 737,280 | 8,082,439 | Yes |
| 16 | `GSM3732351_HEALTHY002_WC4_CD45.matrix.mtx.gz` | 39,765,912 | Passed | 33,538 | 737,280 | 9,550,289 | Yes |
| 17 | `GSM3732352_HEALTHY003_SC_CD45.matrix.mtx.gz` | 45,817,647 | Passed | 33,538 | 737,280 | 10,854,817 | Yes |
| 18 | `GSM3732353_HEALTHY004_SC_CD45.matrix.mtx.gz` | 43,415,193 | Passed | 33,538 | 737,280 | 10,354,176 | Yes |
| 19 | `GSM3732354_PH001_COG_DIAGNOSIS.matrix.mtx.gz` | 29,883,910 | Passed | 33,538 | 737,280 | 7,066,064 | Yes |
| 20 | `GSM3732355_PH001_COG_RELAPSE.matrix.mtx.gz` | 65,818,029 | Passed | 33,538 | 737,280 | 15,926,641 | Yes |
| 21 | `GSM3732356_PH001_COG_REMISSION.matrix.mtx.gz` | 77,870,291 | Passed | 33,538 | 737,280 | 18,361,466 | Yes |
| 22 | `GSM3732357_PH002_SJ_DIAGNOSIS.matrix.mtx.gz` | 46,362,244 | Passed | 33,538 | 737,280 | 11,285,066 | Yes |
| 23 | `GSM3732358_PH002_SJ_RELAPSE.matrix.mtx.gz` | 51,843,267 | Passed | 33,538 | 737,280 | 12,726,712 | Yes |
| 24 | `GSM3732359_PH002_SJ_REMISSION.matrix.mtx.gz` | 50,955,011 | Passed | 33,538 | 737,280 | 12,486,147 | Yes |

---

## 4. Explicit Linkage in GEO Metadata and Archive Structure

The linkage between the shared barcode/feature files and the 24 `.matrix.mtx.gz` files is **explicitly established by GEO metadata** (not inferred solely from matching dimensions):

1. **`!Series_supplementary_file`** in `GSE130116_series_matrix.txt.gz` lists the three series-level supplementary files together:
   - `ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130116/suppl/GSE130116_RAW.tar`
   - `ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130116/suppl/GSE130116_barcodes.tsv.gz`
   - `ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130116/suppl/GSE130116_features.tsv.gz`
2. **`!Sample_data_processing`** across all 24 samples (`GSM3732336` through `GSM3732359`) explicitly specifies:
   - `"Supplementary_files_format_and_content: barcodes.tsv: Raw barcodes."`
   - `"Supplementary_files_format_and_content: features.tsv: Raw genes."`
   - `"Supplementary_files_format_and_content: *matrix.mtx: Raw gene-barcode matrices."`
3. **`!Sample_supplementary_file_1`** across all 24 samples maps `GSM3732336`–`GSM3732359` one-to-one to the 24 `GSM37323xx_*.matrix.mtx.gz` filenames contained inside `GSE130116_RAW.tar`.

---

## 5. Read-Only Comparison with Legacy H5AD (`data/processed/gse130116_rr_ball.h5ad`)

Inspected `data/processed/gse130116_rr_ball.h5ad` in backed read-only mode (`anndata.read_h5ad(..., backed="r")`):

- **Shape:** `(159703, 33538)` (`159,703` cells × `33,538` genes).
- **Feature alignment:**
  - `adata.var["ensembl_id"]` matches all `33,538` Ensembl IDs in `GSE130116_features.tsv.gz` in exact order (`True`).
  - `adata.var["original_gene_symbol"]` matches all `33,538` gene symbols in `GSE130116_features.tsv.gz` in exact order (`True`).
  - `adata.var_names` differs from `original_gene_symbol` at `24` entries solely due to `anndata` uniqueness suffixes (`-1`, e.g. `RGS5-1`, `TBCE-1`, `PDE11A-1`, `LINC01238-1`, `PRSS50-1`).
- **Sample (GSM) alignment:**
  - `adata.obs["gsm_accession"]` contains `24` unique GSM accessions matching `GSM3732336`–`GSM3732359` in `GSE130116_series_matrix.txt.gz` (`True`).
- **Barcode alignment:**
  - `adata.obs["cell_id"]` values follow the `<GSM>_<BARCODE>-1` format (e.g., `GSM3732336_AAACCTGAGATGGGTC-1`).
  - Splitting on the first `_` yields `159,703 / 159,703` (`100%`) barcodes present in `GSE130116_barcodes.tsv.gz`.

---

## 6. Observed Scope Notes (Non-Blocking for Dimension Validation)

1. **Unfiltered 10x whitelist vs. filtered cell count:** The 24 `.matrix.mtx.gz` matrices use the unfiltered 10x Chromium v2 `737,280`-barcode whitelist, whereas `gse130116_rr_ball.h5ad` contains `159,703` filtered cells. Downstream adapter reconstruction from `GSE130116_RAW.tar` will need explicit cell-calling / empty-droplet filtering (not performed in this verification step).
2. **Manifest registration:** `GSE130116_RAW.tar` is not yet listed in `config/dataset_manifest.yaml` (untouched per Phase 9B restrictions).

---

## 7. Final Verdict and Repository Preservation

- **Verdict:** `VERIFIED` — `GSE130116_barcodes.tsv.gz`, `GSE130116_features.tsv.gz`, and `GSE130116_RAW.tar` exist at their expected paths, pass all gzip/TAR integrity checks, are explicitly linked by GEO series and sample metadata, exhibit exact `33,538 × 737,280` dimension compatibility across all 24 sample matrices, and match 100% of the feature IDs, GSM accessions, and barcode whitelist references in `data/processed/gse130116_rr_ball.h5ad`.
- **Preservation:** `GSE130116_RAW.tar` was not extracted; no existing raw files, H5ADs, code, tests, configurations, or reports were modified, renamed, moved, or deleted; and no Git commits or pushes were performed.
