# CARTAtlas — Phase 9B-2A GSE130116 Official GEO Source Recovery

**Report Date:** 2026-12-09 (`09:02 +03:00`)  
**Branch:** `phase9-release-remediation`  
**HEAD Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`  
**Biological Scope:** `CD19`, `MS4A1` (`CD20`), and `CD22` **ONLY**  
**Recovery Status:** **ACTIVE DOWNLOAD IN PROGRESS** *(transfer still running; terminal verdict pending completion)*

---

## 1. Repository Branch, Commit & Initial Git Status

- **Current Branch:** `phase9-release-remediation`
- **Current Commit:** `ed37702ba37fc7f00904662152135a324680b0b7`
- **Git Working Tree:** Preserved intact (`27` modified tracked files; `67` pre-existing untracked files plus this new report; `0` staged/deleted/other changes; `0` commits/pushes).

---

## 2. Official GEO Source & Initial Directory State

- **Official GEO Page:** `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130116`
- **Official Supplementary Archive URL:** `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130116/suppl/GSE130116_RAW.tar`
- **Official Server `Content-Length`:** `1,185,290,240` bytes (`HTTP/2 200`, `accept-ranges: bytes`)
- **Existing Untouched Files in `data/raw/GSE130116/`:**
  - `GSE130116_barcodes.tsv.gz`: `2,550,196` bytes (`sha256: 750df68d888f18f1300f12918c0d4f56e003b7c4778eb0d7430fc7c1d45fc42e`)
  - `GSE130116_features.tsv.gz`: `304,728` bytes (`sha256: 7fa9dec83e1f504114fe6815e75ceb5571d1c172e7a58a13b0903491f3cf8d63`)
  - `GSE130116_series_matrix.txt.gz`: `4,343` bytes (`sha256: 279a924050c3e48243223236aa978d81edc8cb9129851b6ea8bab7dc4ae599f4`)
- **Final Archive (`data/raw/GSE130116/GSE130116_RAW.tar`):** Not yet present (transfer in progress into `.part_download`).

---

## 3. Active Download Inspection & Recovery Action

- **Active Background Task:** `cfc141fa-ffff-47e7-9ad7-78924ed9c4e2/task-1030` (started `2026-12-09T05:45:10Z` / `08:45:10+03:00`)
- **Active OS Process ID (`PID`):** `59739`
  - Command: `curl -L --fail --silent --show-error -C - -o data/raw/GSE130116/GSE130116_RAW.tar.part_download https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130116/suppl/GSE130116_RAW.tar`
- **Partial-Download File:** `data/raw/GSE130116/GSE130116_RAW.tar.part_download`
  - Observed at start of Phase 9B-2A (`09:02`): `706,191,360` bytes -> `728,973,312` bytes (`~61.5%` of `1,185,290,240` bytes; actively growing).
- **Recovery Action Taken:** **None — no duplicate download launched and running PID `59739` was not interrupted.**
- **Errors Encountered:** None during active transfer inspection (`ps` was blocked inside the default sandbox, so PID `59739` was verified via `pgrep` outside the sandbox).

---

## 4. Pending Completion Checks

Because PID `59739` is still transferring `GSE130116_RAW.tar.part_download`, the following steps remain pending until the download completes:

| Check | Current Status |
| :--- | :--- |
| Final byte size (`1,185,290,240` bytes) | Pending transfer completion (`728,973,312` bytes / `61.5%` complete) |
| Final SHA-256 checksum | Pending transfer completion |
| TAR integrity & member listing | Pending transfer completion |
| Representative MTX / barcode / feature dimension check | Pending transfer completion |
| Comparison against `data/processed/gse130116_rr_ball.h5ad` | Pending transfer completion |
| Rename `.part_download` -> `GSE130116_RAW.tar` | Pending transfer completion & validation |

---

## 5. Current Verdict

**Current Status:** **ACTIVE DOWNLOAD IN PROGRESS (`PID 59739`, `task-1030`)** — Terminal verdict (`VERIFIED_SOURCE`, `VERIFIED_SOURCE_WITH_LIMITATIONS`, `DOWNLOAD_BLOCKED`, or `VALIDATION_BLOCKED`) cannot be assigned until PID `59739` completes and TAR/SHA-256 validation is executed.
