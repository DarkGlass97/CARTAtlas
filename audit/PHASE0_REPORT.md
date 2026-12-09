# CARTAtlas — Phase 0 Read-Only Verification & Capability Report

**Repository:** `/Users/kayfur9705/bioinfo/projects/CARTAtlas` (`https://github.com/DarkGlass97/CARTAtlas.git`)  
**Branch:** `phase9-release-remediation` (`891d5e4bfd16f58201b33588d1a4626536b204d0`)  
**Mode:** Read-Only Verification (`audit/` outputs only)

---

## Task A — Environment and Network Capability Check

| Check | Status | Command / Exact Output |
|---|---|---|
| OS, CPU, RAM, Disk | PASS | `uname -a` -> `Darwin 192.168.1.9 25.6.0 ... arm64`; `sysctl -n hw.ncpu hw.memsize` -> `8` CPUs, `8589934592` bytes (8 GB RAM); `df -h .` -> `18Gi` free (`92%` used on `/System/Volumes/Data`) |
| Python & Packages | PARTIAL FAIL (`pytest` missing) | Python `3.11.18`: `anndata 0.12.19` (PASS), `scanpy 1.11.5` (PASS), `Bio 1.88` (PASS), `pandas 2.3.3` (PASS), `numpy 2.4.6` (PASS), `scipy 1.17.1` (PASS), `statsmodels 0.15.0` (PASS), `matplotlib 3.11.2` (PASS), `pytest` (FAIL: `ModuleNotFoundError("No module named 'pytest'")`) |
| Network (GEO, FTP, CELLxGENE, BioStudies, E-utilities, PyPI) | PASS (with `BypassSandbox: true`); PARTIAL BLOCK (inside sandbox) | Sandboxed: `eutils.ncbi.nlm.nih.gov` returned `200`; the other 5 URLs returned `403`. Unsandboxed (`BypassSandbox: true`): all 6 URLs returned HTTP `200` |
| Git Remote | PASS (read verified; push untested) | `git remote -v` -> `origin https://github.com/DarkGlass97/CARTAtlas.git (fetch/push)`; `git ls-remote origin` (unsandboxed) returned `ed37702` (`HEAD`, `main`) and `891d5e4` (`phase9-release-remediation`) |
| Workspace Capabilities | PASS | Can run shell commands, write files (`audit/`), and run Python scripts. Browser subagent is available if needed, though not used here |

---

## Task B — Local Data Inventory

Full inventory written to `audit/data_inventory.csv` (`36` files total). `~/bioinfo/projects/GenoQC/` does not exist (`old_repo exists: False`). All `7` expected SHA-256 hashes match:

| File | Size (bytes) | Expected SHA-256 Match |
|---|---|---|
| `data/processed/bcell_development_reference_combined.h5ad` | 4,511,675 | `MATCH` (`9f394ec7d0f7...`) |
| `data/processed/gse130116_rr_ball_bcells.h5ad` | 334,080,701 | `MATCH` (`27cdf3baf6cb...`) |
| `data/processed/gse130116_rr_ball_tme_tcells.h5ad` | 380,034,623 | `MATCH` (`cfe1da7795b9...`) |
| `data/processed/gse182434_lbcl_malignant_bcells.h5ad` | 84,883,418 | `MATCH` (`4764638a9a81...`) |
| `data/processed/gse182434_lbcl_tme_tcells.h5ad` | 122,705,348 | `MATCH` (`8b5d136eb83f...`) |
| `data/processed/gse184031_mcl_tme_tcells.h5ad` | 27,705,874 | `MATCH` (`d5ff51840bf3...`) |
| `data/processed/gse32018_mcl_bulk.h5ad` | 3,805,257 | `MATCH` (`8b4b0d9eec05...`) |

In addition, `29` unlisted files were inventoried in `audit/data_inventory.csv`, including the Phase 9B reconstructed H5ADs (`gse130116_rr_ball_reconstructed.h5ad`, `gse182434_lbcl_reconstructed.h5ad`, `gse182434_lbcl_malignant_bcells_reconstructed.h5ad`, `gse32018_mcl_bulk_reconstructed.h5ad`, `jardine2021_fetal_bm_citeseq_reconstructed.h5ad`, `jardine2021_fetal_bm_blineage_reconstructed.h5ad`, `king2021_tonsil_bcells_reconstructed.h5ad`), raw GEO downloads (`GSE130116_RAW.tar`, `GSE182434_raw_count_matrix.txt.gz`, `GSE184031_RAW.tar`, `GSE32018_series_matrix.txt.gz`, `GPL6480.annot.gz`), raw normal reference H5ADs (`jardine2021_fetal_bm_citeseq.h5ad`, `king2021_tonsil_bcells.h5ad`), and Phase 7 variant `.csv.gz` files.

---

## Task C — Preprocessing Code Search

1. **GEO/CELLxGENE -> `.h5ad` conversion:**
   - **Legacy H5ADs:** `NOT FOUND` (no build scripts for the original 2026-12-08 H5ADs exist in the repo or `~/bioinfo/projects/`).
   - **Reconstructed H5ADs:** `FOUND` in `src/preprocessing/scrna_adapters.py` (lines 1–1734) and `src/preprocessing/microarray_adapter.py` (lines 1–463).
2. **`obs` label assignment (`bcell_stage`, `donor_id`, `tissue_origin`, `subtype`, `treatment_status`, `condition`):**
   - **Legacy H5ADs:** `NOT FOUND`.
   - **Reconstructed H5ADs:** `FOUND` in `src/preprocessing/scrna_adapters.py` (lines 626–1734) and `src/preprocessing/microarray_adapter.py` (lines 337–463).
3. **Malignant vs. normal B vs. TME T-cell selection:**
   - **Legacy H5ADs:** `NOT FOUND` (note `src/coexpression.py:1465` and `src/statistics.py:1236` consume `gse130116_rr_ball_bcells.h5ad`).
   - **Reconstructed H5ADs:** `FOUND` (`reconstruct_gse182434_from_geo` + `derive_gse182434_malignant_subset` in `src/preprocessing/scrna_adapters.py:1025–1260`; `derive_jardine2021_blineage_subset` in `src/preprocessing/scrna_adapters.py`).
4. **Normalization & raw-count layer policy:**
   - **Legacy H5ADs:** `NOT FOUND` (recoverable from Task D: `X` is float log-normalized, raw counts in `layers["counts"]` / `.raw`).
   - **Reconstructed H5ADs:** `FOUND` in `src/preprocessing/scrna_adapters.py` (`X` = `log1p_normalized`, `layers["raw_counts"]` = integer counts) and `src/preprocessing/microarray_adapter.py` (`X` = `log2_ratio_normalized`, no `raw_counts`).

---

## Task D — Local `.h5ad` Inspection

All `21` local `.h5ad` files were inspected in backed read-only mode (`anndata.read_h5ad(path, backed="r")`) and recorded in `audit/h5ad_inventory.csv`, with GSE130116/GSE182434 per-donor breakdowns saved to `audit/gse130116_182434_breakdowns.json`:
- Every scRNA-seq H5AD has non-integer `X` (max `4.32`–`10.0`), with raw counts in `layers["counts"]` (legacy) or `layers["raw_counts"]` (reconstructed).
- `gse32018_mcl_bulk.h5ad` and `gse32018_mcl_bulk_reconstructed.h5ad` are `(37, 19528)` with no `layers` (Agilent `log2_ratio_normalized`).
- `jardine2021_fetal_bm_*_reconstructed.h5ad` contain `obsm["adt"]` and `obsm["adt_raw_counts"]` (`['CD19', 'CD20', 'CD22']`).

---

## Task E — Verification of Specific Audit Findings

| ID | Verdict | Evidence |
|---|---|---|
| E1 (Sorting bias) | `CONFIRMED` | `GSE130116_series_matrix.txt.gz` (`!Series_overall_design`): *"B-ALL patient bone marrow samples were separated into CD19+ B cell and CD19-CD45+ non-B cell fractions by flow-based sorting and then mixed at a ratio..."* (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130116`). `GSE182434-GPL20301_series_matrix.txt.gz` (`!Series_overall_design`): *"Single cell sequencing of 14 sample pairs of B cells and non-B cells..."* (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE182434`, `config/dataset_manifest.yaml` documents `CD19+/CD20+` vs `CD19-/CD20-` FACS sorting). |
| E2 (Relapse type) | `CONFIRMED` (post-chemotherapy) | `PMID: 32470390` (Witkowski et al., Cancer Cell 2020, `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=32470390&retmode=xml`): *"we demonstrate B-ALL bone marrow immune microenvironment remodeling upon disease initiation and subsequent re-emergence during conventional chemotherapy."* |
| E3 (log2 FC on log-scale) | `CONFIRMED` (historical defect; refactored in Phase 4) | `audit/toy_e3_log2fc.py` demonstrates `log2((mean_a+1e-6)/(mean_b+1e-6))` is invalid on log2 ratios (e.g., `-0.5` vs `-2.0` has true diff `+1.5`, whereas ratio formula gives `-2.0`). `src/disease_analysis.py:175` (`compute_group_differential_stats`) now delegates to `run_unpaired_two_group_contrast` with `value_scale="log2_ratio_normalized"`. |
| E4 (Dropout in GSE130116) | `CONFIRMED` | In `data/processed/gse130116_rr_ball_bcells.h5ad`, `CD19 > 0` is `9,646 / 28,073` (`34.36%`), identical in `X` (log1p-normalized) and `layers["counts"]`; no `sorting_fraction` column is stored to separate the 1:5 mixed fractions. |
| E5 (README variant counts) | `REFUTED` on current HEAD (files `FOUND`) | Current `README.md` (lines 45, 85, 107, 116) reports `32,300` AlphaMissense substitutions and `9,000` AlphaGenome AVI SNVs (`3,000` per target), matching `data/raw/reference/phase7_alphamissense_three_targets_variants.csv.gz` (`32,300` rows) and `phase7_alphagenome_avi_variant_scores.csv.gz` (`9,000` rows). |
| E6 (GSE132509) | `REFUTED` (`pending_download` on current HEAD) | `config/dataset_manifest.yaml` sets `inclusion_status: pending_download` and `version: pending_download` (not `included`). |
| E7 (Atlas donor counts) | `CONFIRMED` (`< 3` donors flagged) | In `results/tables/bcell_development_atlas_summary.csv`, `bone_marrow` (`Pro-B` `n=366`, `Immature B` `n=403`, `Mature Naive B` `n=249`) and `tonsil` `Plasma Cell` (`n=20`) all have `donor_count = 1` (`< 3` donors, flagged); `tonsil` `Mature Naive B` (`6,397`), `Activated B` (`1,143`), `Germinal Center B` (`12,584`), `Memory B` (`3,232`), `Plasmablast` (`1,584`) have `donor_count = 7`. |
| E8 (Leftover names & paths) | `CONFIRMED` (`132` matches) | `git grep -nE` for `GenoQC`, `genoqc`, `/Users/`, `kayfur9705` returned `132` matches in tracked files (saved in `audit/e8_leftover_paths.txt`), including `results/reports/*_provenance.json` and `results/tables/*_provenance.json`. |

---

## Task F — Tests

- Command: `/opt/homebrew/Caskroom/miniforge/base/envs/bioinfo/bin/python -m pytest tests -q`
- Result: **FAIL** (exit code `1`): `/opt/homebrew/Caskroom/miniforge/base/envs/bioinfo/bin/python: No module named pytest`.
- Comparison with README `"67 tests"`: `pytest` is not installed in the `bioinfo` environment; the repository's `tests/` suite uses Python's standard-library `unittest` (`README.md:70` runs `python -m unittest discover -s tests -v`).

---

## Capabilities Summary

- **Shell & Python:** Full shell and Python `3.11.18` execution in `bioinfo` (`anndata`, `scanpy`, `Bio`, `pandas`, `numpy`, `scipy`, `statsmodels`, `matplotlib` all work; `pytest` is not installed).
- **File Write:** Can create/write files in the workspace (`audit/`).
- **Internet & Databases:** Restricted inside the default sandbox (`403` for GEO, CELLxGENE, BioStudies, PyPI, GitHub; `200` for `eutils.ncbi.nlm.nih.gov`), but all 6 tested URLs and `git ls-remote origin` succeed (`200`) when executed with `BypassSandbox: true`.
- **Git Push:** Remote `origin` (`https://github.com/DarkGlass97/CARTAtlas.git`) is readable via `git ls-remote origin`; push access was not tested due to the read-only rule.

---

## Blocking Issues

1. **`pytest` not installed** in `/opt/homebrew/Caskroom/miniforge/base/envs/bioinfo/bin/python` (`No module named pytest`), blocking `pytest`-based test invocations unless `unittest` is used or `pytest` is installed.
2. **Legacy H5AD build scripts missing:** Original scripts that generated the 2026-12-08 legacy H5ADs (`gse130116_rr_ball_bcells.h5ad`, `bcell_development_reference_combined.h5ad`, etc.) are not present in the repository (mitigated for reconstructed H5ADs by `src/preprocessing/scrna_adapters.py` and `microarray_adapter.py`).
3. **132 tracked `GenoQC` / `/Users/kayfur9705/` path occurrences** in legacy provenance JSONs and reports (`audit/e8_leftover_paths.txt`).
4. **Single-donor/pooled limitations** in `results/tables/bcell_development_atlas_summary.csv` (`bone_marrow` stages and `tonsil` `Plasma Cell` have `donor_count = 1`).
