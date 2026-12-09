# Phase 9B — GSE130116 Count-Level Source Parity Validation

**Date:** 2026-12-09
**Branch:** `phase9-release-remediation`
**Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
**Biological Scope:** Strictly `CD19`, `MS4A1` (`CD20`), and `CD22` (source-to-H5AD count parity audit only; no downstream biological analysis performed)
**Final Verdict:** `EXACT_PARITY`

---

## 1. Repository State

- **Current branch:** `phase9-release-remediation` (from `ed37702ba37fc7f00904662152135a324680b0b7`)
- **Initial Git status count:** `96` entries (`git status --porcelain=v1 -uall | wc -l`) prior to creating this report.
- **Confirmed Phase 9 audit & validation reports:**
  - `docs/audit/PHASE9_RELEASE_READINESS_AUDIT.md` (44,302 bytes)
  - `docs/audit/PHASE9_RECOVERY_BASELINE.md` (19,814 bytes)
  - `docs/audit/PHASE9B_SOURCE_ADAPTER_INVENTORY.md` (31,672 bytes)
  - `docs/audit/PHASE9B_GSE130116_SOURCE_RECOVERY.md` (3,707 bytes)
  - `docs/audit/PHASE9B_GSE130116_MATRIX_DIMENSION_VALIDATION.md` (9,597 bytes)
- **Confirmed legacy H5AD:** `data/processed/gse130116_rr_ball.h5ad` (1,373,925,684 bytes), shape `(159703, 33538)`, `layers["counts"]` stored as `csr_matrix` (`encoding-type: csr_matrix`, `encoding-version: 0.1.0`, `float32`, `187,182,464` non-zero entries).

---

## 2. Source File Checksums

| File Path | Size (Bytes) | SHA-256 Checksum |
| :--- | ---: | :--- |
| `data/raw/GSE130116/GSE130116_RAW.tar` | 1,185,290,240 | `1c52c6d5293e15945a2fd6b5e4fc3226c4608540c87c892ec954a948f47e2278` |
| `data/raw/GSE130116/GSE130116_barcodes.tsv.gz` | 2,550,196 | `750df68d888f18f1300f12918c0d4f56e003b7c4778eb0d7430fc7c1d45fc42e` |
| `data/raw/GSE130116/GSE130116_features.tsv.gz` | 304,728 | `7fa9dec83e1f504114fe6815e75ceb5571d1c172e7a58a13b0903491f3cf8d63` |
| `data/raw/GSE130116/GSE130116_series_matrix.txt.gz` | 4,343 | `279a924050c3e48243223236aa978d81edc8cb9129851b6ea8bab7dc4ae599f4` |

---

## 3. Identity Mapping & Pre-Comparison Verification

All mappings were constructed strictly from the official GEO files and read-only H5AD metadata without modifying or extracting files:

1. **GSM accession to TAR member:** Each of the `24` TAR members (`GSM3732336_*.matrix.mtx.gz` through `GSM3732359_*.matrix.mtx.gz`) mapped 1-to-1 to the `24` unique values in `obs["gsm_accession"]`.
2. **Barcode identifier to shared column index:** All `737,280` barcodes in `GSE130116_barcodes.tsv.gz` are unique (`0`-based column indices `0..737,279`, matching 1-based Matrix Market column indices `c - 1`).
3. **Ensembl feature identifier to shared row index:** All `33,538` Ensembl IDs in `GSE130116_features.tsv.gz` are unique and match `var["ensembl_id"]` in `data/processed/gse130116_rr_ball.h5ad` in **exact positional order** (`0`-based row indices `0..33,537`, matching 1-based Matrix Market row indices `r - 1`).
4. **Legacy H5AD observation to `(GSM, barcode)` key:** Every `obs["cell_id"]` follows `<GSM>_<BARCODE>-1` where `<GSM>` matches `obs["gsm_accession"]`.
   - Total H5AD cells: `159,703`
   - Unique `(gsm_accession, barcode)` pairs: `159,703` (`0` duplicates)
   - Unmapped barcodes against `GSE130116_barcodes.tsv.gz`: `0`
   - Missing or ambiguous GSM/feature mappings: `0`
5. **`layers["counts"]` integer verification:** Across all `187,182,464` non-zero entries in `layers["counts"]` (`float32`), `0` non-integer values, `0` negative values, and `0` non-finite values were observed (`max_val = 26531.0`, well within exact `float32` integer precision of `2^24 = 16,777,216`).

---

## 4. Per-GSM Cell Counts and Exact Count Comparison Results

Each `.matrix.mtx.gz` member was streamed directly from `GSE130116_RAW.tar` and transposed from `(feature × barcode)` to `(cell × feature)` for only the retained H5AD cells of that GSM, then compared element-by-element (`mtx_csr - h5_csr`) with **zero tolerance** (`int64`).

| # | GSM Accession | Legacy Cells | Mapped Source Barcodes | Unmapped Barcodes | Missing Features | Source Retained NNZ | H5AD `layers["counts"]` NNZ | Mismatched Entries | Max Abs Diff | Exact Equality |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| 1 | `GSM3732336` | 8,732 | 8,732 | 0 | 0 | 16,357,092 | 16,357,092 | 0 | 0 | True |
| 2 | `GSM3732337` | 7,103 | 7,103 | 0 | 0 | 12,419,761 | 12,419,761 | 0 | 0 | True |
| 3 | `GSM3732338` | 4,769 | 4,769 | 0 | 0 | 4,998,801 | 4,998,801 | 0 | 0 | True |
| 4 | `GSM3732339` | 7,118 | 7,118 | 0 | 0 | 8,786,476 | 8,786,476 | 0 | 0 | True |
| 5 | `GSM3732340` | 6,352 | 6,352 | 0 | 0 | 7,428,095 | 7,428,095 | 0 | 0 | True |
| 6 | `GSM3732341` | 5,729 | 5,729 | 0 | 0 | 8,624,910 | 8,624,910 | 0 | 0 | True |
| 7 | `GSM3732342` | 5,573 | 5,573 | 0 | 0 | 8,113,631 | 8,113,631 | 0 | 0 | True |
| 8 | `GSM3732343` | 17,854 | 17,854 | 0 | 0 | 12,690,094 | 12,690,094 | 0 | 0 | True |
| 9 | `GSM3732344` | 9,138 | 9,138 | 0 | 0 | 8,755,042 | 8,755,042 | 0 | 0 | True |
| 10 | `GSM3732345` | 4,221 | 4,221 | 0 | 0 | 3,863,880 | 3,863,880 | 0 | 0 | True |
| 11 | `GSM3732346` | 5,650 | 5,650 | 0 | 0 | 4,832,693 | 4,832,693 | 0 | 0 | True |
| 12 | `GSM3732347` | 7,554 | 7,554 | 0 | 0 | 6,776,074 | 6,776,074 | 0 | 0 | True |
| 13 | `GSM3732348` | 4,990 | 4,990 | 0 | 0 | 6,212,406 | 6,212,406 | 0 | 0 | True |
| 14 | `GSM3732349` | 4,089 | 4,089 | 0 | 0 | 4,997,093 | 4,997,093 | 0 | 0 | True |
| 15 | `GSM3732350` | 4,914 | 4,914 | 0 | 0 | 5,919,743 | 5,919,743 | 0 | 0 | True |
| 16 | `GSM3732351` | 4,348 | 4,348 | 0 | 0 | 6,471,807 | 6,471,807 | 0 | 0 | True |
| 17 | `GSM3732352` | 6,116 | 6,116 | 0 | 0 | 6,729,225 | 6,729,225 | 0 | 0 | True |
| 18 | `GSM3732353` | 6,839 | 6,839 | 0 | 0 | 7,579,984 | 7,579,984 | 0 | 0 | True |
| 19 | `GSM3732354` | 2,428 | 2,428 | 0 | 0 | 3,208,383 | 3,208,383 | 0 | 0 | True |
| 20 | `GSM3732355` | 6,583 | 6,583 | 0 | 0 | 9,957,122 | 9,957,122 | 0 | 0 | True |
| 21 | `GSM3732356` | 17,064 | 17,064 | 0 | 0 | 6,911,056 | 6,911,056 | 0 | 0 | True |
| 22 | `GSM3732357` | 4,243 | 4,243 | 0 | 0 | 7,669,046 | 7,669,046 | 0 | 0 | True |
| 23 | `GSM3732358` | 4,302 | 4,302 | 0 | 0 | 8,998,340 | 8,998,340 | 0 | 0 | True |
| 24 | `GSM3732359` | 3,994 | 3,994 | 0 | 0 | 8,881,710 | 8,881,710 | 0 | 0 | True |

---

## 5. Aggregate Parity Statistics

- **GSM samples compared:** `24 / 24`
- **Total retained H5AD cells:** `159,703 / 159,703` (`100%` mapped)
- **Features per cell:** `33,538 / 33,538` (`100%` mapped in exact order)
- **Total cell-by-feature entries compared:** `5,356,119,214` (`159,703 × 33,538`)
- **Total non-zero entries in GEO source (retained cells):** `187,182,464`
- **Total non-zero entries in H5AD `layers["counts"]`:** `187,182,464`
- **Total mismatched count entries:** `0`
- **Global maximum absolute difference:** `0`
- **Execution wall time:** `41.8s`

---

## 6. Discrepancies Investigation

No numerical, structural, orientation, identifier, or rounding discrepancies were observed across any of the `24` GSM matrices or `159,703` retained cells.

---

## 7. Memory-Safe Processing Methodology

- `GSE130116_RAW.tar` was read sequentially via `tarfile.open(..., "r")` and `gzip.GzipFile` without extracting any archive member to disk.
- No dense `33,538 × 737,280` matrix was ever allocated. For each GSM, a `737,280`-element `int32` column lookup array (`~2.9 MB`) mapped only the GSM's retained barcodes to local row indices `0..(N_gsm - 1)`.
- Matrix Market coordinate triples were streamed in `2,000,000`-row chunks via `pandas.read_csv(..., engine="c")`, filtered on-the-fly to retained barcode columns, transposed to `(cell × feature)` CSR matrices (`int64`), and compared directly against the corresponding `h5py` CSR slice of `layers["counts"]`.

---

## 8. Exact Numerical Parity vs. Structural Identity Matching

- **Exact numerical parity (established):** For all `159,703` retained cells across all `33,538` features, `data/processed/gse130116_rr_ball.h5ad` `layers["counts"]` is **100% integer-identical** (`0` mismatches out of `187,182,464` non-zeros and `5,356,119,214` total entries) to the official GEO `.matrix.mtx.gz` files in `GSE130116_RAW.tar`.
- **Structural / cell-calling distinction (separate scope):** The official GEO matrices span the unfiltered `737,280`-barcode 10x Chromium v2 whitelist, whereas `gse130116_rr_ball.h5ad` contains `159,703` filtered cells. This audit establishes that the `159,703` retained cells' counts are genuinely derived without alteration from the official GEO matrices; reproducing the `737,280 -> 159,703` cell-calling/filtering decision itself belongs to downstream adapter/QC reconstruction.

---

## 9. Final Verdict and Repository Preservation

- **Final Verdict:** `EXACT_PARITY`
- **Repository Preservation:** No source code, tests, manifest, existing reports, raw files, TAR archives, or H5AD files were modified, extracted, moved, or deleted, and no Git commits or pushes were performed.
