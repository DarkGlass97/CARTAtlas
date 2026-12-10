# CARTAtlas — Human CAR-T Target Reference QC, Single-Cell Discovery & Variant Impact Platform

A reproducible, **100% dry-lab** *Homo sapiens* (`tax_id: 9606`) bioinformatics platform unifying **NCBI RefSeq MANE Select sequence QC** (`src/genoqc.py`) with a **validated single-cell & multi-omics pipeline** strictly scoped to **3 primary CAR-T surface targets** (`CD19`, `MS4A1` [CD20], `CD22`) — plus a strictly isolated, evidence-gated conditional secondary layer (`TNFRSF13C` [BAFF-R], `CD79B`, `ROR1`, `CD37`) — across **3 B-cell malignancies** (`LBCL`, `MCL`, `R/R B-ALL`).

> **Mandatory Scientific & Governance Disclaimers:**
> 1. **100% Dry-Lab Research Only:** CARTAtlas is strictly for dry-lab computational research and educational use only and is **not** a clinical decision-support system.
> 2. **RNA != Surface Protein:** Single-cell RNA detection (`raw_counts > 0`) or bulk RNA abundance does **not** prove cell-surface protein density, epitope accessibility, or dual-target CAR superiority. Paired RNA and CITE-seq ADT comparisons are performed only in matched-cell cohorts (`Jardine 2021` fetal BM and `GSE153358` B-ALL).
> 3. **In Silico Variant Impact != Escape Proof:** Computational ORF truncations, `AlphaMissense` probabilities (`AlphaMissense_v1_AFDB_v4`), and `AlphaGenome AVI` scores reflect theoretically enumerated variants (`predicted_structural_or_regulatory_impact`), not patient tumour variants or experimentally proven escape (`experimentally_demonstrated_antigen_escape`).

---

## 1. Project Scope

* **Organism & Build:** *Homo sapiens* (`tax_id: 9606`), `GRCh38` / `hg38`.
* **Primary Target Scope ([`config/target_panels.yaml`](config/target_panels.yaml)):**
  * `CD19` (NCBI Gene ID `930`, UniProt `P15391`, `NM_001770.6` / `NP_001761.3`)
  * `MS4A1` / CD20 (NCBI Gene ID `931`, UniProt `P11836`, `NM_152866.3` / `NP_690605.1`)
  * `CD22` (NCBI Gene ID `933`, UniProt `P20273`, `NM_001771.4` / `NP_001762.2`)
  * Fail-fast primary validation (`src/panels.py`, `src/validation.py`) blocks non-primary or intracellular markers from entering Phase 4–8 primary target tables and reports.
* **Isolated Conditional Secondary Expression Layer ([`docs/release/stage3_target_data_eligibility.csv`](docs/release/stage3_target_data_eligibility.csv)):**
  * `TNFRSF13C` (`BAFF-R`), `CD79B`, `ROR1`, and `CD37` are evaluated **solely** for disease-target pairs passing both clinical evidence and expression-data gating (`results/tables/stage4_secondary_targets_eligible_summary.csv`, `results/figures/stage4_02_secondary_targets_eligible_layer.png`). B-ALL `CD79B`/`CD37`/`ROR1` and MCL `CD37` remain withheld.
* **Approved Malignancies ([`config/disease_panels.yaml`](config/disease_panels.yaml)):** `LBCL`/`DLBCL`, `MCL`, and `R/R B-ALL`.

---

## 2. Installation & Runtime Environment

1. **Clone Repository & Install Pinned Dependencies:**
   ```bash
   git clone https://github.com/DarkGlass97/CARTAtlas.git
   cd CARTAtlas
   conda env create -f environment.yml
   # Or install pinned packages into Python 3.11:
   pip install -r requirements.txt
   ```
2. **Tested Python Package Versions (`requirements.txt`):** `biopython==1.88`, `pandas==2.3.3`, `numpy==2.4.6`, `scipy==1.17.1`, `matplotlib==3.11.2`, `python-dotenv==1.2.4`, `pyyaml==6.0.3`, `anndata==0.12.19`, `scanpy==1.11.5`, `statsmodels==0.15.0`, `pydeseq2==0.5.4`, `requests==2.34.2`, `alphagenome==2.1.0`.
3. **R / `limma` Environment Note:** Native `Rscript` / Bioconductor `limma` is **not** installed in the local runtime; `src/statistics.py` executes an exact pure-Python Smyth (2004) empirical Bayes moderated *t*-test (`smyth_ebayes_moderated_t`) and explicitly labels results `python_smyth2004_ebayes_unbenchmarked_against_r_limma`.
4. **Optional Credentials (`.env`):** Copy `.env.example` to `.env` for `NCBI_EMAIL` / optional `NCBI_API_KEY` and optional `ALPHAGENOME_API_KEY` (`ALPHA_GENOME_API_KEY` alias also supported). Standard CI and offline tests require **zero API keys**.

---

## 3. Data Acquisition & Reproducible Preprocessing

* [`src/fetch_ncbi_data.py`](src/fetch_ncbi_data.py) — Downloads canonical NCBI RefSeq MANE Select `mRNA` and `CDS` FASTAs for `CD19`, `MS4A1`, and `CD22`.
* [`src/data_acquisition/geo_downloader.py`](src/data_acquisition/geo_downloader.py) — Downloads GEO series matrices/count archives and enforces SHA-256 verification against [`config/dataset_manifest.yaml`](config/dataset_manifest.yaml).
* [`src/data_acquisition/hpa_fetcher.py`](src/data_acquisition/hpa_fetcher.py) — Queries live **Human Protein Atlas v26.0** XML IHC endpoints (`tissue`, `cell_type`, `antibody_reliability`, `HPA_v26`) into `data/raw/reference/hpa_v26_three_targets_protein.csv`.
* [`src/data_acquisition/variant_fetcher.py`](src/data_acquisition/variant_fetcher.py) — Downloads raw EBI AlphaFold DB AlphaMissense CSVs (`32,300` rows for `CD19`/`MS4A1`/`CD22`) and optionally scores `9,000` AlphaGenome Atlas AVI SNVs.
* [`src/preprocessing/`](src/preprocessing/) (`scrna_adapters.py`, `microarray_adapter.py`, `stage4_complementary_adapters.py`) — Sparse source-parity `.h5ad` reconstruction preserving unmodified `layers["raw_counts"]` separately from normalized layers (`X`), sample/donor/timepoint/sorting-fraction metadata, CITE-seq ADT `obsm` channels (`Jardine 2021`, `GSE153358`), and 10-field `validate_data_contract()` checks ([`docs/data/PROCESSING_WORKFLOW.md`](docs/data/PROCESSING_WORKFLOW.md)). Large raw archives and `.h5ad` files are excluded from Git via `.gitignore`.

---

## 4. Quality Control (`src/genoqc.py` & `src/validation.py`)

* **Sequence QC:** Verifies 100% valid `A/T/G/C` completeness, unambiguous 5'/3' UTR & CDS coordinates embedded inside `mRNA`, `ATG` start codons, multiples-of-3 CDS frame, terminal stop codons, absence of internal stops, and `EXACT_MATCH` vs. RefSeq `NP_` translations.
* **Table, Markdown, & Provenance Validation (`src/validation.py`):** Programmatically checks CSV rectangularity, percentages in `[0, 100]` (`delta_pct` in `[-100, 100]`), fractions & p-values/FDR in `[0, 1]`, distinct `NaN` representation for `not_sampled_in_dataset` / `not_measured` / `tissue_not_sampled` / `missing_protein_evidence`, strict 3-target primary containment, Markdown table column parity, and portable relative provenance paths.

---

## 5. Statistical Methodology

* **MCL Microarray (`GSE32018`, Agilent bulk `log2` ratios, `n=24` vs. `13` controls):** Duplicate `GPL6480` probes collapsed via **median** aggregation; contrasts evaluated strictly on the `log2_ratio_normalized` scale (`mean(log2_ratio_MCL) - mean(log2_ratio_Control)`) via Smyth empirical Bayes (`python_smyth2004_ebayes_unbenchmarked_against_r_limma`) with separate lymph node (`n=7`) and reactive tonsil (`n=6`) sensitivity contrasts.
* **R/R B-ALL Paired Longitudinal (`GSE130116`, scRNA-seq):** Pseudobulk raw counts summed across all cells per `(patient_id, timepoint)` across all **`n=7` matched patients** (`ETV001–ETV005`, `PH001–PH002`), analyzed via paired `PyDESeq2` (`0.5.4`) Wald test (`~ patient_id + timepoint`) alongside donor-level RNA detection sensitivity (`raw_counts > 0`, `> 1`, `> 2` and UMI depth bins without cell-level pseudoreplication).
* **LBCL (`GSE182434`, scRNA-seq, `n=3` ABC, `n=1` GCB):** Descriptive donor-level metrics only (`GCB` `n=1` precludes subtype inference); `CD19+/CD20+` FACS enrichment bias explicitly cross-checked against unsorted nodal `DLBCL1–3` and `rLN1–3` from `ROIDER_2020_HEIDATA` (`CC BY 4.0`).
* **MCL scRNA Complement (`GSE303064`, `11` patients / `20` samples):** Equal-weight patient-level whole-sample summaries (`Primary n=8`, `Relapse n=7`, `4` matched pairs); author cell-type annotations are absent in the public GEO HDF5 bundle and are never fabricated.
* **Multiple-Testing Control:** Benjamini–Hochberg FDR (`fdr_bh`) applied strictly within predefined 3-target testing families (`CD19`, `MS4A1`, `CD22`).

---

## 6. CLI Analysis & Validation Commands

```bash
# Deterministic offline test suite (zero API keys or external downloads required; runs in CI)
MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v

# Phase 1: Primary 3-target reference sequence QC
python src/genoqc.py --panel primary

# Phase 4: Statistical engine (reconstructed GSE32018 + GSE130116 paired DESeq2 + GSE182434)
python -m src.statistics

# Phase 5: Single-cell RNA detection & co-detection sensitivity (reconstructed H5ADs)
python src/coexpression.py

# Phase 6: B-cell development & normal-tissue safety (Jardine RNA+ADT, King stratified RNA, HPA v26.0)
python -c "from src.development_atlas import generate_phase6_bcell_development_outputs; generate_phase6_bcell_development_outputs(generate_figure=False)"
python -c "from src.safety_immunology import generate_phase6_safety_outputs; generate_phase6_safety_outputs()"

# Phase 7: Canonical MANE Select QC, 82,593 audit & per-variant AlphaMissense/AVI summaries
python -c "from src.antigen_escape import generate_phase7_outputs; generate_phase7_outputs()"

# Stage 4: Complementary cohort & isolated secondary-layer analyses
python -c "from src.stage4_complementary_analysis import run_all_stage4_complementary_analyses; run_all_stage4_complementary_analyses()"

# Phase 8 + Stage 4 Figures (300 DPI PNG only), Integrated Report & Deterministic Validation
MPLCONFIGDIR=/tmp/mpl python -c "from src.visualize import generate_phase8_figures, generate_stage4_complementary_figures; generate_phase8_figures(); generate_stage4_complementary_figures()"
python src/generate_report.py --mode three_target_v2
python -c "from src.validation import run_phase8_full_validation; print(run_phase8_full_validation())"
```

---

## 7. Dataset Provenance ([`config/dataset_manifest.yaml`](config/dataset_manifest.yaml))

| Registry ID | Cohort / Source | Status | Sample / Cell Summary | Critical Provenance Notes |
| :--- | :--- | :--- | :--- | :--- |
| `GSE182434` | Steen et al. *Cancer Cell* 2021 (LBCL scRNA-seq + Tonsil T2) | `included` | `4` DLBCL (`3` ABC, `1` GCB; `3,353` malignant B) + `T2` (`20` tonsil Plasma Cells) | `CD19+/CD20+` FACS-enriched B-cell fraction (`selection_biased_cd19_cd20_enrichment`); `FL` excluded |
| `GSE32018` | Gómez-Abad et al. *Blood* 2011 (MCL bulk Agilent 4x44K) | `included` | `24` MCL vs. `13` normal controls (`7` LN + `6` tonsil) | `log2` ratio scale (median probe collapse); Smyth eBayes unbenchmarked vs R `limma` |
| `GSE130116` | Witkowski et al. *Cancer Cell* 2020 (R/R B-ALL scRNA-seq) | `included` | `n=7` matched diagnosis/relapse patient pairs + `4` healthy BM (`159,703` total; `28,073` B-lineage) | `1:5` `CD19+` / `CD19-CD45+` post-chemotherapy sorted mixture (`GSE134759` SuperSeries) |
| `GSE153358` | Witkowski et al. *Cancer Cell* 2020 (B-ALL CITE-seq) | `included` (complementary) | `4` B-ALL patients x `3` timepoints (`42,621` cells; RNA + ADT) | Paired RNA & `CD19`/`CD20`/`CD22` ADT; overlaps `GSE130116` (`ETV003`, `PH002`), not independent |
| `GSE303064` | *Cell Rep Med* 2025 (MCL scRNA-seq) | `included` (complementary) | `20` tumors / `11` patients (`125,203` cells; `4` matched P/R pairs) | Unsorted whole-sample GEO CellRanger HDF5; **no author cell labels**; raw FASTQs at SND (`doi:10.48723/kfy8-5r05`) |
| `ROIDER_2020_HEIDATA` | Roider et al. *Nat Cell Biol* 2020 (`CC BY 4.0`) | `included` (complementary) | `3` unsorted nodal DLBCL + `3` reactive LN (`16,214` cells) | Unsorted cross-check for `GSE182434` FACS bias (`FL`/`tFL` excluded); `PMID: 32541878` |
| `GSE153697` | Rabilloud et al. *Nat Commun* 2021 (Post-CAR-T B-ALL) | `reference_only` | `n=1` patient (`2,919` cells across `4` `T1`/`T2` `CD19+`/`CD19-` HTO groups) | Strictly `n=1` descriptive case study; zero population inference; `PMID: 33558546` |
| `GSE132509` | Caron et al. *Sci Rep* 2020 (Pediatric ALL + PBMMC) | `reference_only` | `26,339` diagnosis B-ALL (`4` `ETV6-RUNX1`, `2` `HHD`) + `6,897` healthy `PBMMC` | Healthy pediatric `PBMMC_1..3` kept strictly separate; `Pre-T` excluded; diagnosis-only (`PMID: 32415257`) |
| `GSE184031` | MCL scRNA-seq TME cohort | `excluded` (`tme_only_mode`) | `4` Stage IV MCL patients (`5,849` cells) | **`CD19`-depleted PBMCs**; blocked from B-cell quantification |
| `JARDINE_2021` / `KING_2021` | Normal Fetal BM (`5th LMP mo`) & Pediatric Tonsil (`3–9 yr`) | `reference_only` | `Jardine`: `8,978` total / `3,507` B-lineage (RNA + ADT); `King`: `25,728` tonsil B cells (`7` donors, RNA only) | Never pooled across compartments; `King` `Total` vs `MBC_enriched` stratified (`BCP2` Total-only) |
| `GTEX_V10` / `HPA_V26` | GTEx v10 RNA & live HPA v26.0 XML IHC | `reference_only` | `293` live cell-type/tissue `HPA_v26` records (`53` tissues) | RNA & IHC kept separate; missing protein compartments never imply safety |
| `ALPHAMISSENSE` / `ALPHAGENOME` | EBI AFDB v4 & DeepMind AlphaGenome Atlas (`sdk==2.1.0`) | `reference_only` | `32,300` AM substitutions (`82,593` legacy audit) + `9,000` AVI SNVs | Theoretically enumerated (`is_observed_human_or_tumor_variant=False`) |

---

## 8. Limitations

1. **Modality-Specific Surface Protein Coverage:** Matched CITE-seq ADT measurements exist only in `Jardine 2021` (fetal BM, `donor_id='pooled'`) and complementary B-ALL cohort `GSE153358`; `GSE182434`, `GSE130116`, `GSE303064`, `GSE132509`, `ROIDER_2020_HEIDATA`, and `King 2021` are RNA-only (`not_measured_in_dataset` preserved without imputation).
2. **Unsampled Developmental Stages & Small Strata:** `CELLXGENE_BONEMARROWMAP` is explicitly excluded; active references (`Jardine 2021` + `King 2021` + `GSE182434` T2) leave `Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, and `Transitional B` unsampled (`not_sampled_in_dataset`), and single/pooled donor strata (`Jardine_2021`, `King_2021` ages 5 & 9, `GSE182434` GCB & T2, `GSE153697` `n=1`) are descriptive only.
3. **Sorting, Annotation & Platform Heterogeneity:** `GSE182434` reflects `CD19+/CD20+` FACS enrichment; `GSE130116`/`GSE153358` mix `CD19+` and `CD19-CD45+` (`1:5`); `GSE303064` lacks author cell-type annotations (unsorted whole-sample detection only; FASTQs controlled on SND); `GSE32018` microarray ratios cannot share numeric scales with scRNA-seq (`Rscript`/`limma` absent).
4. **Theoretical In Silico Variant Scope:** AlphaMissense (`32,300`) and AlphaGenome AVI (`9,000` SNVs) are theoretical saturation models, not sequenced clinical relapse mutations.

---

## 9. Output Catalog

* **Primary Validated 3-Target Report:** [`results/reports/cartatlas_three_target_scientific_report.md`](results/reports/cartatlas_three_target_scientific_report.md) & `_provenance.json`
* **Release & Provenance Docs:** [`docs/release/STAGE_5B_STORAGE_AND_FIGURE_CORRECTION_REPORT.md`](docs/release/STAGE_5B_STORAGE_AND_FIGURE_CORRECTION_REPORT.md), [`docs/release/STAGE_5_REPOSITORY_CLEANUP_REPORT.md`](docs/release/STAGE_5_REPOSITORY_CLEANUP_REPORT.md), [`docs/release/STAGE_4_FINAL_ACCEPTANCE_REVIEW.md`](docs/release/STAGE_4_FINAL_ACCEPTANCE_REVIEW.md), [`docs/LICENSING_AND_DATA_TERMS.md`](docs/LICENSING_AND_DATA_TERMS.md), [`docs/data/DATA_PROVENANCE.md`](docs/data/DATA_PROVENANCE.md)
* **Validated Figures (`10` 300 DPI `.png` files; `0` `.pdf` files):** `results/figures/phase8_01_`–`phase8_05_`, `phase8_07_`–`phase8_09_` (`8` primary figures) + `stage4_01_complementary_primary_cohorts.png` and `stage4_02_secondary_targets_eligible_layer.png` (`2` Stage 4 complementary/secondary figures), tracked in [`docs/release/final_retained_figures.csv`](docs/release/final_retained_figures.csv) and [`docs/release/figure_to_data_traceability.csv`](docs/release/figure_to_data_traceability.csv).
* **Validated Tables (`.csv`):** `data/processed/genoqc_sequence_metrics.csv`, `results/tables/genoqc_summary_statistics.csv`, `results/tables/phase4_*.csv`–`phase7_*.csv`, `results/tables/stage4_*.csv`, and `results/phase9c_normal_bcell_atlas/*.csv` (`*_provenance.json` logs use portable relative paths).
* **Legacy Deletion Provenance:** Cryptographic SHA-256 checksums and audit logs for the `25` deleted pre-Phase-4 outputs (`status=DELETED_STAGE_5B`) are preserved in [`archive/ARCHIVE_MANIFEST.md`](archive/ARCHIVE_MANIFEST.md) and [`archive/archive_manifest.csv`](archive/archive_manifest.csv).

---

## 10. Licensing & Scientific References

* **Data & Code Licensing:** Source code is licensed under the MIT License ([`LICENSE`](LICENSE)). See [`docs/LICENSING_AND_DATA_TERMS.md`](docs/LICENSING_AND_DATA_TERMS.md) for third-party dataset terms (`CC BY 4.0`, `CC BY-SA 3.0`, GTEx Open Access, SND controlled FASTQ terms, DeepMind AlphaGenome Research-Only ToS).
* **Key References:**
  1. Morales, J. et al. (2022). *Nature*, 604, 310–315 (MANE Select).
  2. Steen, C. B. et al. (2021). *Cancer Cell*, 39(10), 1422–1437 (`GSE182434`).
  3. Gomez-Abad, C. et al. (2011). *Blood*, 118(12), e69–e78 (`GSE32018`).
  4. Witkowski, M. T. et al. (2020). *Cancer Cell*, 37(6), 867–882 (`GSE130116`, `GSE153358`).
  5. Jardine, L. et al. (2021). *Nature*, 598, 327–331; King, H. W. et al. (2021). *Sci. Immunol.*, 6(56).
  6. Caron, M. et al. (2020). *Sci. Rep.*, 10, 8115 (`GSE132509`); Rabilloud, T. et al. (2021). *Nat. Commun.*, 12, 1328 (`GSE153697`); Roider, T. et al. (2020). *Nat. Cell Biol.*, 22, 896–906 (`ROIDER_2020_HEIDATA`).
  7. Smyth, G. K. (2004). *Stat. Appl. Genet. Mol. Biol.*, 3(1) (Empirical Bayes `limma`); Love, M. I. et al. (2014). *Genome Biol.* (DESeq2 / PyDESeq2).
  8. GTEx Consortium (`v10`); Human Protein Atlas (`v26.0`, Uhlén et al. 2015).
  9. Cheng, J. et al. (2023). *Science*, 381 (AlphaMissense); Avsec, Ž. et al. (2026). *Nature*, 649, 1206–1218 (AlphaGenome).
