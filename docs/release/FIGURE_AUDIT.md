# CARTAtlas — Figure-to-Data Consistency Audit

**Branch:** `fix/figure-audit` (branched from `fix/count-reconciliation`)  
**Audit Date:** `2026-12-16`  
**Audit CSV:** [`docs/release/figure_value_audit.csv`](figure_value_audit.csv)  
**Traceability Manifest:** [`docs/release/figure_to_data_traceability.csv`](figure_to_data_traceability.csv)

---

## 1. Per-Figure Audit Summary (All 10 Retained PNGs)

Every visible number, sample size, axis label, legend, and footnote across all `10` PNGs in `results/figures/` was verified against its source CSV and `docs/release/figure_to_data_traceability.csv` after regeneration through `src/visualize.py`.

| Figure ID | PNG File | Visual Quality | SHA-256 Match | Value Audit Status | Notes |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `phase8_01` | `results/figures/phase8_01_sequence_length_comparison.png` | Clean (no overlap/clipping) | `MATCH` | `MATCH` (`6/6`) | `CD19`/`MS4A1`/`CD22` mRNA & CDS bp exact |
| `phase8_02` | `results/figures/phase8_02_gc_percentage_comparison.png` | Clean | `MATCH` | `MATCH` (`6/6`) | mRNA & CDS GC% exact |
| `phase8_03` | `results/figures/phase8_03_nucleotide_composition_qc.png` | Clean | `MATCH` | `MATCH` (`1/1`) | `100.0%` ACGT (`0%` N) |
| `phase8_04` | `results/figures/phase8_04_bcell_development_atlas.png` | Clean (compact labels, dot-size legend, ADT scale) | `MATCH` | `MATCH` (`4/4` groups) | Added compact Panel A labels, dot-size & colour legends, `background_normalized_adt` scale, and `2,489`/`788` drop counts |
| `phase8_05` | `results/figures/phase8_05_disease_target_profiles.png` | Clean | `MATCH` | `MATCH` (`4/4` groups) | Panel C explicitly labeled `Primary Paired PyDESeq2` (`18,881` cells) |
| `phase8_07` | `results/figures/phase8_07_target_coexpression_combinations.png` | Clean | `MATCH` | `MATCH` (`32/32` rows) | `Any RNA` `0.00–0.99` matches `raw_counts > 0` |
| `phase8_08` | `results/figures/phase8_08_transcript_integrity_and_relapse_shifts.png` | Clean | `MATCH` | `MATCH` (`2/2` panels) | Renamed from `phase8_08_antigen_escape_analysis.png`; Panel B explicitly labeled `Exploratory Paired t-Test on Donor Mean log1p Expression` with `Δ/p/FDR` |
| `phase8_09` | `results/figures/phase8_09_normal_tissue_safety.png` | Clean | `MATCH` | `MATCH` (`2/2` panels) | `9` GTEx RNA tissues & `49` HPA v26.0 IHC tissues |
| `stage4_01` | `results/figures/stage4_01_complementary_primary_cohorts.png` | Clean | `MATCH` | `MATCH` (`5/5` groups) | Panel B y-axis specifies `(norm ADT)`; Panel C Method A rule documented in title & footnote |
| `stage4_02` | `results/figures/stage4_02_secondary_targets_eligible_layer.png` | Clean | `MATCH` | `MATCH` (`3/3` panels) | Added `n=4`/`n=3` (LBCL), `n=11` + scale legend (MCL), and `raw > 0` scale label |

---

## 2. Resolution of Specific Audit Points (2a–2e)

### 2a. `stage4_01` Panel C (`GSE303064` MCL) Aggregation Rule
- **Observed Code (`src/visualize.py:2200`):** `pat303 = df_303.groupby(["patient_id", "timepoint", "gene_symbol"], as_index=False)["rna_detection_fraction"].mean()`, followed by `.mean()` across patients. This is **Method A** (equal-weight mean of sample fractions within each patient, then mean across patients).
- **Exact Method A Values (displayed in `stage4_01` Panel C):**
  - Primary (`n=8` patients): `CD19 = 24.98%` (`25.0%`), `MS4A1 = 49.90%` (`49.9%`), `CD22 = 27.03%` (`27.0%`).
  - Relapse (`n=7` patients): `CD19 = 39.58%` (`39.6%`), `MS4A1 = 60.19%` (`60.2%`), `CD22 = 33.06%` (`33.1%`).
- **Exact Method B Values (pooling `rna_detected_cells` / `n_cells` within each patient, then averaging patients):**
  - Primary (`n=8`): `25.44%` / `50.13%` / `27.37%` (`25.4% / 50.1% / 27.4%`).
  - Relapse (`n=7`): `38.54%` / `58.75%` / `32.01%` (`38.5% / 58.7% / 32.0%`).
- **Verdict & Consistency Note:** Under the implemented Method A rule, the figure values are **exact (`MATCH`)**. However, Method A weights multi-sample patients (`MC3`, `MC4`, `MC201`, `MC203`, `MC204`, `MC206`) equally by sample rather than pooling cells within a patient first (which differs slightly from the cell-pooled donor-level principle used in Phase 5). Per audit rules, the rule was **not** changed; instead, Panel C's title and figure footnote now explicitly state the Method A rule and report the Method B cell-pooled numbers for transparency.
- **Proposed Future Fix:** If harmonizing to cell-pooled patient-level detection is desired in a future release, replace line 2200 in `src/visualize.py` with `pat303 = df_303.groupby(["patient_id", "timepoint", "gene_symbol"], as_index=False)[["rna_detected_cells", "n_cells"]].sum()` and compute `rna_detected_cells / n_cells`.

### 2b. Two Different `CD19` Shifts for `GSE130116` (`phase8_05` vs. `phase8_08`)
- **`phase8_05` Panel C (Primary Result):** Generated from `results/tables/phase4_rr_ball_paired_pseudobulk_stats.csv` (`src/statistics.py::run_paired_pseudobulk_deseq2`). Sums raw integer counts per `(patient_id, timepoint)` across all `n=7` matched Diagnosis + Relapse patients (`18,881` cells) and runs `PyDESeq2` paired Wald (`~ patient_id + timepoint`): **`CD19 log2FC = -0.526` (`p = 0.054`, `FDR = 0.162`)**, `MS4A1 log2FC = +0.294` (`FDR = 0.460`), `CD22 log2FC = +0.177` (`FDR = 0.460`).
- **`phase8_08` Panel B (Exploratory Complementary Shift):** Generated from `results/tables/phase4_antigen_escape_treatment_shifts.csv` (`exploratory_paired_t_log_expr`). Computes donor-level mean `log1p` normalized expression per patient (`n=7`) and runs a paired *t*-test on those donor means: **`CD19 delta = -0.106` (`p = 0.179`, `FDR = 0.299`)**, **`CD22 delta = +0.058` (`p = 0.243`, `FDR = 0.299`)**, **`MS4A1 delta = +0.113` (`p = 0.299`, `FDR = 0.299`)**.
- **Manifest Typo Fixed:** `docs/release/figure_to_data_traceability.csv` previously misquoted `CD22=-0.008` for `phase8_08` (an old pre-remediation value); updated to `CD22 delta=+0.058 (p=0.243, FDR=0.299)`.
- **Labeling Applied:** Both figures (`phase8_05` Panel C and `phase8_08` Panel B) and `src/generate_report.py` Section 9 now explicitly label `PyDESeq2` pseudobulk as the **primary** result and `exploratory_paired_t_log_expr` as **exploratory**.

### 2c. `phase8_04` Normal B-Cell Atlas (`2,489` Jardine & `788` King Dropped Cells + ADT Label)
- Added explicit note in `phase8_04` coverage policy box stating that Phase 6 (`unknown_stage_policy="exclude"`) omits **`2,489` Jardine** (`Pre-Pro-B`, `Pre-B (unsplit)`) and **`788` King** (`Pre-GC`, `Pre-PB`) cells, and pointing to `results/phase9c_normal_bcell_atlas/` as the zero-loss atlas.
- Updated `phase8_04` Panel B title and coverage box to state: **`Measured Surface CITE-seq ADT Protein Only (Jardine 2021 Fetal BM; 1 Pooled Sample, Descriptive Only; n=3 Measured Stages)`**, never mixed with RNA.

### 2d. Stale Counts Check
- Searched `src/visualize.py`, `docs/release/final_retained_figures.csv`, and `docs/release/figure_to_data_traceability.csv` for `140,365` and `16,765`: **`0` occurrences found**.
- Confirmed `phase8_05` Panel A shows `2,498` (`ABC`) and `825` (`GCB`) `CD19+CD20+` FACS-sorted cells (`3,323` of the `3,353` malignant B cells), and Panel C now explicitly notes `18,881` cells in the `n=7` paired `PyDESeq2` model.

### 2e. MCL Panel of `phase8_05`
- Verified against `results/tables/phase4_mcl_microarray_ebayes.csv` (`testing_family = "mcl_vs_all_normal_controls"`, comparing `n=24` MCL tumors vs `n=13` combined normal controls [`7` lymph node + `6` reactive tonsil]):
  - `CD19`: `log2FC = -0.8072` (`-0.807`), `FDR = 0.0616` (`0.062`) — `MATCH`
  - `MS4A1`: `log2FC = +0.5102` (`+0.510`), `FDR = 0.1171` (`0.117`) — `MATCH`
  - `CD22`: `log2FC = +0.3513` (`+0.351`), `FDR = 0.0616` (`0.062`) — `MATCH`

---

## 3. Files Changed

| File | Change Summary (Old -> New) |
| :--- | :--- |
| `src/visualize.py` | Updated `phase8_04` Panel B title & policy box (`2,489`/`788` drops + `1 Pooled Sample` ADT), `phase8_05` Panel C title (`Primary Paired PyDESeq2`, `18,881 Cells`), `phase8_08` Panel B title/xlabel/annotations (`Exploratory Paired t-Test`, `Δ/p/FDR`), and `stage4_01` Panel C title & footnote (Method A rule + Method B reference). |
| `src/generate_report.py` | Added explicit `phase8_05` Panel C (primary) vs. `phase8_08` Panel B (exploratory) distinction in Section 9.3. |
| `results/reports/cartatlas_three_target_scientific_report.md` (+ provenance JSON) | Regenerated via `python src/generate_report.py --mode three_target_v2`. |
| `results/figures/phase8_{04,05,08,09}_*.png`, `stage4_{01,02}_*.png` | Regenerated via `src/visualize.py`; `phase8_08_antigen_escape_analysis.png` renamed via `git mv` to `phase8_08_transcript_integrity_and_relapse_shifts.png` (active refs updated in `src/visualize.py`, `src/generate_report.py`, `src/validation.py`, `docs/release/{figure_to_data_traceability,final_retained_figures,figure_value_audit,final_output_inventory,FIGURE_AUDIT}.csv/.md`; historical Stage 4/5/5B/Phase 9 audit logs left untouched as point-in-time records). |
| `docs/release/figure_to_data_traceability.csv` | Updated `png_sha256` for regenerated PNGs; fixed `phase8_08` `CD22=-0.008` -> `CD22 delta=+0.058 (p=0.243, FDR=0.299)`; updated `phase8_04`, `phase8_05`, `stage4_01` notes. |
| `docs/release/final_retained_figures.csv` | Updated `dimensions_px`, `file_size_bytes`, and `sha256` to match regenerated PNGs. |
| `docs/release/figure_value_audit.csv` | Created (`34` rows, `0` `MISMATCH`). |
| `docs/release/FIGURE_AUDIT.md` | Created (this report). |
| `tests/unit/test_figure_traceability_audit.py` | Created (`3` tests verifying PNG SHA-256s, forbidden `140,365`/`16,765` absence, and `0` `MISMATCH` rows in `figure_value_audit.csv`). |

---

## 4. Test Verification & Open Items

- **Offline Test Suite (`MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests`):** Verified before committing (see summary line in final commit).
- **Open Items:**
  1. Optional future harmonization: decide whether `stage4_01` Panel C (`GSE303064`) should remain Method A (sample-mean-within-patient) or switch to Method B (cell-pooled-within-patient).
  2. Merge `fix/count-reconciliation` and `fix/figure-audit` into `main` via PR.
