# CARTAtlas — Count Fix & GSE130116 Cell Identity Report

**Branch:** `fix/count-reconciliation` (created from `main`)  
**Date:** `2026-12-16`  
**Prior Reconciliation Commit:** `b4d38a0ee993b162c794ec72ac6f119e9ee87524` (`docs/release/COUNT_RECONCILIATION.md`, `docs/release/count_reconciliation_master.csv`)

---

## 1. Task 1 — GSE130116 B-Lineage Cell Identity Check

### 1.1 Subset Derivation Rule & Source

- **Code:** `src/preprocessing/scrna_adapters.py::derive_gse130116_bcells_subset()` (lines 1737–1794) reconstructs `data/processed/gse130116_rr_ball_bcells_reconstructed.h5ad` (`28,073 × 33,538`) by intersecting `cell_id` against the legacy pre-remediation `gse130116_rr_ball_bcells.h5ad` manifest (`keep_mask = rec.obs["cell_id"].astype(str).isin(keep_ids)`).
- **GEO Source Metadata:** No author cell-type annotation file exists in the official GEO archive (`GSE130116_RAW.tar`, `GSE130116_barcodes.tsv.gz`, `GSE130116_features.tsv.gz`, `GSE130116_series_matrix.txt.gz`). Consequently, the legacy `28,073`-cell B-lineage subset was derived by a marker-based heuristic (`uns["source_provenance"]["cell_calling_reconstruction_status"] = "not_independently_reproduced"`), and `obs` in `gse130116_rr_ball_bcells_reconstructed.h5ad` has no `cell_type` column.

### 1.2 Raw-Count Marker Verification (`N = 28,073`)

Evaluated directly on `layers["raw_counts"] > 0` across all `28,073` cells in `data/processed/gse130116_rr_ball_bcells_reconstructed.h5ad`:

- **Core 7 B-lineage markers (`CD79A`, `CD79B`, `MS4A1`, `CD19`, `PAX5`, `VPREB1`, `IGLL1`):** `27,759 / 28,073` (`98.88%`) express at least one core B-lineage marker.
- **Extended 10 B-lineage markers (`+ CD22`, `EBF1`, `MME`):** `28,073 / 28,073` (**`100.00%`**) express at least one B-lineage marker.
- **T-cell markers (`CD3E`, `CD3D`) and myeloid markers (`LYZ`, `S100A8`):** `0 / 28,073` (**`0.00%`**).
- **NK marker (`NKG7`):** `5,452 / 28,073` (`19.42%`) have `NKG7 > 0` (mostly co-expressed with B-lineage markers in leukemic/progenitor blasts); only **`54 / 28,073` (`0.19%`)** express `NKG7 > 0` without any of the 7 core B markers, and **all `54 / 54` express `CD22`, `EBF1`, or `MME`**.
- **Neither core 7 B nor T/NK/myeloid markers:** `260 / 28,073` (`0.93%`), all of which express `CD22`, `EBF1`, or `MME`.

| Donor ID | Cells | `CD79A`% | `CD79B`% | `CD19`% | `MS4A1`% | `PAX5`% | `VPREB1`% | `IGLL1`% | `CD3E`% | `NKG7`% | `LYZ`% | Core 7 B% | `NKG7` Only (`n`) | Max Target Shift if `NKG7`-Only Removed (`CD19` / `MS4A1` / `CD22` pp) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `ETV001` | 7,390 | 83.86 | 87.36 | 53.96 | 8.31 | 41.04 | 71.15 | 63.27 | 0.00 | 26.50 | 0.00 | 99.39 | 20 (`0.27%`) | `+0.146` / `+0.023` / `+0.059` |
| `ETV002` | 2,952 | 55.22 | 47.66 | 28.90 | 39.02 | 25.54 | 3.83 | 8.71 | 0.00 | 9.04 | 0.00 | 96.92 | 11 (`0.37%`) | `+0.108` / `+0.146` / `+0.112` |
| `ETV003` | 4,590 | 57.30 | 76.54 | 24.10 | 21.15 | 17.63 | 28.28 | 26.30 | 0.00 | 24.23 | 0.00 | 99.69 | 7 (`0.15%`) | `+0.037` / `+0.032` / `+0.031` |
| `ETV004` | 1,632 | 69.98 | 61.40 | 29.17 | 24.75 | 26.35 | 41.48 | 38.05 | 0.00 | 5.94 | 0.00 | 98.04 | 3 (`0.18%`) | `+0.054` / `+0.046` / `-0.020` |
| `ETV005` | 2,527 | 60.86 | 49.03 | 19.83 | 15.67 | 16.54 | 19.19 | 29.48 | 0.00 | 4.55 | 0.00 | 98.10 | 1 (`0.04%`) | `+0.008` / `+0.006` / `+0.008` |
| `HEALTHY001` | 747 | 82.20 | 45.11 | 22.62 | 74.70 | 19.14 | 7.23 | 7.63 | 0.00 | 11.65 | 0.00 | 100.00 | 0 (`0.00%`) | `0.000` / `0.000` / `0.000` |
| `HEALTHY002` | 327 | 72.17 | 72.17 | 24.46 | 40.98 | 24.16 | 21.10 | 32.42 | 0.00 | 13.15 | 0.00 | 98.78 | 1 (`0.31%`) | `+0.075` / `+0.126` / `+0.097` |
| `HEALTHY003` | 543 | 76.61 | 82.87 | 27.62 | 62.62 | 9.94 | 15.10 | 16.57 | 0.00 | 9.02 | 0.00 | 99.82 | 0 (`0.00%`) | `0.000` / `0.000` / `0.000` |
| `HEALTHY004` | 1,047 | 91.50 | 85.48 | 27.03 | 84.62 | 25.50 | 6.49 | 5.25 | 0.00 | 11.94 | 0.00 | 99.90 | 0 (`0.00%`) | `0.000` / `0.000` / `0.000` |
| `PH001` | 3,407 | 55.56 | 46.84 | 28.59 | 38.74 | 11.74 | 0.29 | 23.28 | 0.00 | 21.81 | 0.00 | 98.30 | 10 (`0.29%`) | `+0.084` / `+0.114` / `-0.003` |
| `PH002` | 2,911 | 57.61 | 75.85 | 36.62 | 23.12 | 21.47 | 48.44 | 45.14 | 0.00 | 29.41 | 0.00 | 99.31 | 1 (`0.03%`) | `+0.013` / `+0.008` / `+0.009` |

- **Timepoint Summary:** `Diagnosis` (`11,020` cells: `98.81%` core B, `15` `NKG7`-only [`0.14%`]); `Relapse` (`7,861` cells: `98.55%` core B, `33` `NKG7`-only [`0.42%`]); `Remission` (`6,528` cells: `99.03%` core B, `5` `NKG7`-only [`0.08%`]); `Healthy_Control` (`2,664` cells: `99.77%` core B, `1` `NKG7`-only [`0.04%`]).
- **Verdict:** **`CONFIRMED B-lineage`** (marker-confirmed on raw counts: `0.00%` T-cell or myeloid contamination; `98.88%` core 7-marker B-lineage and `100.00%` extended 10-marker B-lineage; worst-case impact of the `54` `NKG7+`-without-core-7 cells on target detection is `<= 0.146` percentage points across all donors).
- **Affected Downstream Tables (unchanged):** `results/tables/phase4_rr_ball_pseudobulk_counts.csv`, `results/tables/phase4_rr_ball_paired_pseudobulk_stats.csv`, `results/tables/phase5_rna_detection_donor_metrics.csv`, `results/tables/phase5_rna_detection_summary.csv`, `results/tables/phase5_coexpression_donor_metrics.csv`, `results/tables/phase5_coexpression_summary.csv`.

---

## 2. Task 2 — Self-Explanatory Phase 5 Tables

- **Additive Code Update (`src/coexpression.py`):** Added `slice_id` (`f"{basis}__gt_{float(thresh):g}"`) and `total_cells_aggregation_rule` (`"do_not_sum_across_slice_id_filter_to_one_slice_id_and_one_gene_symbol"`) to both `donor_rows` and `summary_rows` in `analyze_single_cell_rna_detection()`.
- **Regenerated Outputs (Purely Additive):** Ran `python src/coexpression.py --run-phase5-validation`. Row counts and numeric values in `phase5_rna_detection_donor_metrics.csv` (`930` data rows) and `phase5_rna_detection_summary.csv` (`330` data rows) are unchanged; every `(dataset_accession, slice_id)` filtered to `CD19` sums to exactly `28,073` (`GSE130116`) and `3,353` (`GSE182434`).
- **Sidecar Documentation:** Created [`results/tables/PHASE5_TABLES_README.md`](../../results/tables/PHASE5_TABLES_README.md) documenting the 5 `slice_id` values and exact pandas aggregation formula.
- **Unit Test Guardrail:** Created [`tests/unit/test_phase5_slice_safety.py`](../../tests/unit/test_phase5_slice_safety.py) (`3` tests) verifying `slice_id` and `total_cells_aggregation_rule` presence, exact per-slice sums (`28,073` and `3,353`), `5×` naive sum detection, and absence of `140,365 cells` / `16,765 cells` claims in active docs/reports.

---

## 3. Task 3 — Aligned Counts & File/Line Changes

| File | Line(s) | Old Value / State | New Value / State |
| :--- | :--- | :--- | :--- |
| `README.md` | 312 | `# Deterministic offline test suite (130 tests)` | `# Deterministic offline test suite (133 tests)` |
| `README.md` | 357–371 | No Data overview summary table | Added `### Data overview` table with all 8 verified values citing `docs/release/COUNT_RECONCILIATION.md` |
| `README.md` | 387 | `JARDINE_2021` / `KING_2021` row lacked Phase 6 drop note | Added zero-loss `results/phase9c_normal_bcell_atlas/` reference and Phase 6 `2,489` Jardine / `788` King exclusion note (`unknown_stage_policy="exclude"`) |
| `README.md` | 440–442 | `phase8_04_bcell_development_atlas.png` listed without Phase 6 subset note | Added explicit Phase 6 12-stage subset counts (`1,018` Jardine, `24,940` King, `20` `T2`) and `2,489` / `788` exclusion note |
| `README.md` | 450–451 | `COUNT_RECONCILIATION.md` and `COUNT_FIX_REPORT.md` not listed | Added links to `docs/release/COUNT_RECONCILIATION.md` and `docs/release/COUNT_FIX_REPORT.md` |
| `src/generate_report.py` | 1438–1439 | `ds_df` showed `GSE132509` raw `3.892e+04` without retained-count note | Added explicit note reconciling retained vs. raw counts (`GSE182434`: `3,353` / `28,416`; `GSE130116`: `28,073` / `159,703`; `GSE132509`: `33,236` / `38,922`) |
| `src/generate_report.py` | 1444 & 1452 | Section 4 & Figure 4 caption lacked Phase 9C vs. Phase 6 drop counts | Added `results/phase9c_normal_bcell_atlas/` (`3,507` Jardine, `25,728` King) and Phase 6 `2,489` Jardine / `788` King exclusion (`unknown_stage_policy="exclude"`) |
| `src/generate_report.py` | 1458 | `3 ABC donors 2,498 B-enriched cells; 1 GCB donor 825 B-enriched cells` | `3,353 malignant B cells across 4 DLBCL donors: 3,323 CD19+CD20+ (2,498 ABC, 825 GCB) plus 30 CD19-CD20- (28 ABC, 2 GCB)` |
| `src/generate_report.py` | 1474 | Lacked explicit `18,881` paired cell count | Added `totaling 18,881 cells (11,020 Diagnosis + 7,861 Relapse out of 28,073 B-lineage cells...)` |
| `results/reports/cartatlas_three_target_scientific_report.md` | Sec. 3–7 | Pre-reconciliation text | Regenerated via `python src/generate_report.py --mode three_target_v2` |
| `docs/data/DATA_PROVENANCE.md` | 62 | Lacked Phase 6 exclusion counts & `COUNT_RECONCILIATION.md` link | Added `results/phase9c_normal_bcell_atlas/` zero-loss note, `2,489` / `788` exclusion, and `COUNT_RECONCILIATION.md` link |
| `docs/release/PROJECT_SUMMARY.md` | 60, 69–70 | `JARDINE_2021` / `KING_2021` lacked Phase 6 drop note; `Ran 130 tests` | Added Phase 6 `2,489` / `788` drop note; updated test count to `Ran 133 tests` and linked reconciliation reports |

---

## 4. Test Verification Summary

- **Before Commit 1 (`b4d38a0`, `COUNT_RECONCILIATION.md` + `count_reconciliation_master.csv`):**
  `Ran 130 tests in 15.681s` — `OK`
- **Targeted Slice-Safety Tests (`tests/unit/test_phase5_slice_safety.py`):**
  `Ran 3 tests in 0.055s` — `OK`
- **Before Commit 2 (full offline suite + Phase 8 validation):**
  Executed and recorded in Commit 2 (`133` tests).

---

## 5. Open Items

1. **`data/processed/gse130116_rr_ball_bcells_reconstructed.h5ad` (`uns["source_provenance"]["retained_cell_count"]`):** Still records `159703` (parent cohort count) rather than `28073` (subset `n_obs`); left untouched per Rule 2 (do not modify `.h5ad`).
2. **Pull Request / Merge to `main`:** `fix/count-reconciliation` is ready for owner review and merge into `main`.
