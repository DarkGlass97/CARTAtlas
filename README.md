# CARTAtlas — Human CAR-T Target Reference QC, Single-Cell Discovery & Variant Impact Platform

A reproducible, **100% dry-lab** *Homo sapiens* (`tax_id: 9606`) bioinformatics platform unifying **NCBI RefSeq MANE Select sequence QC** (`src/genoqc.py`) with a **revised three-target single-cell & multi-omics pipeline** strictly scoped to **3 approved CAR-T surface targets** (`CD19`, `MS4A1` [CD20], `CD22`) across **3 approved B-cell malignancies** (`LBCL`, `MCL`, `R/R B-ALL`).

> **Mandatory Scientific & Governance Disclaimers:**
> 1. **100% Dry-Lab Research Only:** CARTAtlas is strictly for dry-lab computational research and educational use only and is **not** a clinical decision-support system.
> 2. **RNA != Surface Protein:** Single-cell RNA detection (`counts > 0`) or bulk RNA abundance does **not** prove cell-surface protein density, epitope accessibility, or dual-target CAR superiority.
> 3. **In Silico Variant Impact != Escape Proof:** Computational ORF truncations, `AlphaMissense` probabilities (`AlphaMissense_v1_AFDB_v4`), and `AlphaGenome AVI` scores reflect theoretically enumerated variants (`predicted_structural_or_regulatory_impact`), not patient tumour variants or experimentally proven escape (`experimentally_demonstrated_antigen_escape`).

---

## 1. Project Scope

* **Organism & Build:** *Homo sapiens* (`tax_id: 9606`), `GRCh38` / `hg38`.
* **Approved Target Scope ([`config/target_panels.yaml`](config/target_panels.yaml)):**
  * `CD19` (NCBI Gene ID `930`, UniProt `P15391`, `NM_001770.6` / `NP_001761.3`)
  * `MS4A1` / CD20 (NCBI Gene ID `931`, UniProt `P11836`, `NM_152866.3` / `NP_690605.1`)
  * `CD22` (NCBI Gene ID `933`, UniProt `P20273`, `NM_001771.4` / `NP_001762.2`)
  * All former alternative target panels (`CD79B`, `CD37`, `TNFRSF13C`, `CD72`, `ROR1`, `CD40`, `CD38`, `CD24`) and intracellular markers (`PAX5`, `EBF1`, `TCF3`, `IKZF1`, etc.) are blocked by fail-fast validation (`src/panels.py`, `src/validation.py`).
* **Approved Malignancies ([`config/disease_panels.yaml`](config/disease_panels.yaml)):** `LBCL` (`ABC`, `GCB`), `MCL` (`classical_nodal`, `leukemic_non_nodal`), and `R/R B-ALL` (B-cell precursor ALL).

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
3. **R / `limma` Environment Note:** Native `Rscript` / Bioconductor `limma` is **not required** for execution; when `Rscript` is absent, `src/statistics.py` runs an exact pure-Python Smyth (2004) empirical Bayes moderated *t*-test implementation (`smyth_ebayes_moderated_t`) and records `r_limma_environment: not_installed_python_smyth_ebayes_used` in provenance logs.
4. **Optional Credentials (`.env`):** Copy `.env.example` to `.env` for `NCBI_EMAIL` / optional `NCBI_API_KEY` and optional `ALPHAGENOME_API_KEY` (`ALPHA_GENOME_API_KEY` alias also supported). Standard CI and offline tests require **zero API keys**.

---

## 3. Data Acquisition

* [`src/fetch_ncbi_data.py`](src/fetch_ncbi_data.py) — Downloads canonical NCBI RefSeq MANE Select `mRNA` and `CDS` FASTAs for `CD19`, `MS4A1`, and `CD22`.
* [`src/data_acquisition/geo_downloader.py`](src/data_acquisition/geo_downloader.py) — Downloads GEO series matrices/count archives and enforces SHA-256 verification against [`config/dataset_manifest.yaml`](config/dataset_manifest.yaml).
* [`src/data_acquisition/hpa_fetcher.py`](src/data_acquisition/hpa_fetcher.py) — Queries live **Human Protein Atlas v26.0** XML IHC endpoints (`tissue`, `cell_type`, `antibody_reliability`, `HPA_v26`) into `data/raw/reference/hpa_v26_three_targets_protein.csv`.
* [`src/data_acquisition/variant_fetcher.py`](src/data_acquisition/variant_fetcher.py) — Downloads raw EBI AlphaFold DB AlphaMissense CSVs (`32,300` rows for `CD19`/`MS4A1`/`CD22`) and optionally scores `9,000` AlphaGenome Atlas AVI SNVs (`unavailable_pending_api_key` if no key is set).
* [`src/preprocessing/`](src/preprocessing/) (`scrna_adapters.py`, `microarray_adapter.py`) — Accession-specific `.h5ad` preparation storing unmodified raw counts separately from normalized layers while preserving sample, donor, timepoint, and sorting-fraction metadata (`docs/data/PROCESSING_WORKFLOW.md`).

---

## 4. Quality Control (`src/genoqc.py` & `src/validation.py`)

* **Sequence QC:** Verifies 100% valid `A/T/G/C` completeness, unambiguous 5'/3' UTR & CDS coordinates embedded inside `mRNA`, `ATG` start codons, multiples-of-3 CDS frame, terminal stop codons, absence of internal stops, and `EXACT_MATCH` vs. RefSeq `NP_` translations.
* **Table, Markdown, & Provenance Validation (`src/validation.py`):** Programmatically checks CSV rectangularity, percentages in `[0, 100]` (`delta_pct` in `[-100, 100]`), fractions & p-values/FDR in `[0, 1]`, distinct `NaN` representation for `not_sampled_in_dataset` / `not_measured` / `tissue_not_sampled` / `missing_protein_evidence`, strict 3-target containment, Markdown table column parity, and portable relative provenance paths.

---

## 5. Statistical Methodology

* **MCL (`GSE32018`, Agilent bulk microarray, `n=24` vs. `13` controls):** Original values are normalized `log2` ratios (`log2_ratio_normalized`); contrasts are evaluated cleanly as `mean(log2_ratio_MCL) - mean(log2_ratio_Control)` using Smyth empirical Bayes moderation (`d0=2.45`, `s0^2=0.0715` across `19,528` genes), without zero-clipping or cross-platform pooling against scRNA-seq, plus separate sensitivity contrasts against lymph node (`n=7`) and reactive tonsil (`n=6`).
* **R/R B-ALL (`GSE130116`, scRNA-seq longitudinal pairs):** Pseudobulk raw counts summed across all cells per `(patient_id, timepoint)` across all **`n=7` verified matched patients** (`ETV001–ETV005`, `PH001–PH002`), analyzed via paired `PyDESeq2` (`0.5.4`) Wald test (`~ patient_id + timepoint`) alongside donor-level RNA detection sensitivity (`counts > 0`, `> 1`, `> 2` and UMI depth bins).
* **LBCL (`GSE182434`, scRNA-seq, `n=3` ABC, `n=1` GCB):** Descriptive donor-level metrics only (`GCB` `n=1` precludes subtype inferential testing); explicit `selection_biased_cd19_cd20_enrichment` propagation due to FACS `CD19+/CD20+` enrichment.
* **Multiple-Testing Control:** Benjamini–Hochberg FDR (`fdr_bh`) applied strictly within predefined 3-target testing families (`CD19`, `MS4A1`, `CD22`).

---

## 6. CLI Analysis & Validation Commands

```bash
# Deterministic offline test suite (zero API keys or external downloads required; runs in CI)
MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v

# Phase 1: Reference sequence QC
python src/genoqc.py --panel primary

# Phase 4: Statistical engine (MCL Bayes + R/R B-ALL paired DESeq2 + LBCL descriptive)
python -m src.statistics

# Phase 5: Single-cell RNA detection & co-detection sensitivity
python src/coexpression.py

# Phase 6: B-cell development & normal-tissue safety (GTEx v10 + HPA v26.0)
python -c "from src.development_atlas import generate_phase6_bcell_development_outputs; generate_phase6_bcell_development_outputs()"
python -c "from src.safety_immunology import generate_phase6_safety_outputs; generate_phase6_safety_outputs()"

# Phase 7: Canonical MANE Select QC, 82,593 audit & per-variant AlphaMissense/AVI summaries
python -c "from src.antigen_escape import generate_phase7_outputs; generate_phase7_outputs()"

# Phase 8: Regenerate validated 3-target figures, generate 12-section report, and validate all outputs
MPLCONFIGDIR=/tmp/mpl python -c "from src.visualize import generate_phase8_figures; generate_phase8_figures()"
python src/generate_report.py --mode three_target_v2
python -c "from src.validation import run_phase8_full_validation; print(run_phase8_full_validation())"
```

---

## 7. Dataset Provenance ([`config/dataset_manifest.yaml`](config/dataset_manifest.yaml))

| Registry ID | Cohort / Source | Status | Sample / Cell Summary | Critical Provenance Notes |
| :--- | :--- | :--- | :--- | :--- |
| `GSE182434` | Steen et al. *Cancer Cell* 2021 (LBCL scRNA-seq + Tonsil T2) | `included` | `4` DLBCL (`3` ABC, `1` GCB; `3,353` B cells) + `T2` (`20` tonsil Plasma Cells) | `CD19+/CD20+` FACS-enriched B-cell fraction (`selection_biased_cd19_cd20_enrichment`); `FL` excluded |
| `GSE32018` | Gomez-Abad et al. *Blood* 2011 (MCL bulk Agilent 4x44K) | `included` | `24` MCL vs. `13` normal controls (`7` LN + `6` tonsil) | `log2` ratio scale; corrected Smyth eBayes contrasts + LN/Tonsil sensitivity |
| `GSE130116` | Witkowski et al. *Cancer Cell* 2020 (R/R B-ALL scRNA-seq) | `included` | `n=7` matched diagnosis/relapse patient pairs + `4` healthy BM | `1:5` `CD19+` / `CD19-CD45+` sorted mixture (`GSE130116`) |
| `GSE184031` | MCL scRNA-seq TME cohort | `excluded` (`tme_only_mode`) | `4` Stage IV MCL patients (`1,496` TME T cells) | **Depleted of `CD19+` cells (`<0.5%` B cells)**; blocked from B-cell quantification |
| `GSE132509` | Caron et al. *Sci Rep* 2020 (Pediatric ALL + PBMMC) | `pending_download` | `8` pediatric diagnosis ALL + `3` healthy PBMMCs | Not included in active pipelines; PBMMC controls kept separate from ALL |
| `JARDINE_2021` / `KING_2021` | Normal Fetal BM (`5th LMP mo`) & Pediatric Tonsil (`3, 5, 6, 9 yr`) | `reference_only` | `8,978` fetal BM (`pooled`) + `25,728` tonsil B cells (`0` ADT channels) | Never pooled across compartments; single/pooled donors flagged descriptive-only |
| `GTEX_V10` / `HPA_V26` | GTEx v10 RNA & live HPA v26.0 XML IHC | `reference_only` | `293` live cell-type/tissue `HPA_v26` records (`CD19`/`MS4A1`/`CD22`) | RNA & IHC kept separate; missing protein compartments (`whole_blood`, etc.) never imply safety |
| `ALPHAMISSENSE` / `ALPHAGENOME` | EBI AFDB v4 & DeepMind AlphaGenome Atlas (`sdk==2.1.0`) | `reference_only` | `32,300` AM substitutions (`82,593` legacy audit) + `9,000` AVI SNVs | Theoretically enumerated (`is_observed_human_or_tumor_variant=False`) |

---

## 8. Limitations

1. **No Measured Surface Protein in Developmental/Tumour scRNA Cohorts:** Local `.h5ad` cohorts contain `0` CITE-seq ADT protein channels; RNA detection does not prove cell-surface antigen density or epitope presentation.
2. **Sample Sizes & Developmental Coverage:** Four canonical B-cell stages (`Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, `Transitional B`) are unsampled (`not_sampled_in_dataset`), and single/pooled donor strata (`Jardine_2021`, `King_2021` ages 5 & 9, `GSE182434` GCB & T2) cannot yield population-level estimates.
3. **Sorting & Cross-Platform Heterogeneity:** `GSE182434` B-cell fractions reflect `CD19+/CD20+` FACS selection; `GSE32018` microarray ratios are incompatible with scRNA-seq units; `R/R B-ALL` paired DESeq2 has limited power (`n=7` patient pairs).
4. **Theoretical In Silico Variant Scope:** AlphaMissense (`32,300`) and AlphaGenome AVI (`9,000` promoter/ectodomain-junction SNVs) are theoretical saturation models, not sequenced clinical relapse mutations.

---

## 9. Output Catalog

* **Primary Validated 3-Target Report:** [`results/reports/cartatlas_three_target_scientific_report.md`](results/reports/cartatlas_three_target_scientific_report.md) & `_provenance.json`
* **Governance & Audit Docs:** [`docs/REVISION_SUMMARY.md`](docs/REVISION_SUMMARY.md), [`docs/FINAL_VALIDATION_REPORT.md`](docs/FINAL_VALIDATION_REPORT.md), [`docs/LICENSING_AND_DATA_TERMS.md`](docs/LICENSING_AND_DATA_TERMS.md), [`docs/data/DATA_PROVENANCE.md`](docs/data/DATA_PROVENANCE.md)
* **Validated Figures (`300 DPI`):** `results/figures/phase8_01_` through `phase8_09_` (8 multi-panel figures)
* **Validated Phase 4–7 Tables:** `results/tables/phase4_*.csv`, `phase5_*.csv`, `phase6_*.csv`, `phase7_*.csv` + portable `*_provenance.json`
* **Archived Legacy Outputs:** Pre-revision 11-target / pre-Phase 4 files in `results/tables/` and `04_`–`09_` PNGs are preserved historically on disk and strictly excluded from Phase 8 reporting.

---

## 10. Licensing & Scientific References

* **Data & Code Licensing:** See [`docs/LICENSING_AND_DATA_TERMS.md`](docs/LICENSING_AND_DATA_TERMS.md). Third-party datasets retain upstream terms (`CC BY 4.0`, `CC BY-SA 3.0`, GTEx Open Access, DeepMind AlphaGenome Research-Only ToS); root code `LICENSE` awaits repository owner confirmation.
* **Key References:**
  1. Morales, J. et al. (2022). *Nature*, 604, 310–315 (MANE Select).
  2. Steen, C. B. et al. (2021). *Cancer Cell*, 39(10), 1422–1437 (`GSE182434`).
  3. Gomez-Abad, C. et al. (2011). *Blood*, 118(12), e69–e78 (`GSE32018`).
  4. Witkowski, M. T. et al. (2020). *Cancer Cell*, 37(6), 867–882 (`GSE130116`).
  5. Jardine, L. et al. (2021). *Nature*, 598, 327–331; King, H. W. et al. (2021). *Sci. Immunol.*, 6(56).
  6. Smyth, G. K. (2004). *Stat. Appl. Genet. Mol. Biol.*, 3(1) (Empirical Bayes `limma`); Love, M. I. et al. (2014). *Genome Biol.* (DESeq2 / PyDESeq2).
  7. GTEx Consortium (`v10`); Human Protein Atlas (`v26.0`, Uhlén et al. 2015).
  8. Cheng, J. et al. (2023). *Science*, 381 (AlphaMissense); Avsec, Ž. et al. (2026). *Nature*, 649, 1206–1218 (AlphaGenome).
