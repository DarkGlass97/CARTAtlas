# CARTAtlas — Human CAR-T Target Reference QC, Single-Cell Discovery & Variant Impact Platform

A modular, reproducible, **100% dry-lab** *Homo sapiens* (`tax_id: 9606`) bioinformatics platform unifying **NCBI RefSeq MANE Select sequence QC** (`src/genoqc.py`) with a **multi-phase single-cell & multi-omics CAR-T target discovery pipeline** across **11 plasma-membrane surface targets**, **3 approved B-cell malignancies** (`LBCL`, `MCL`, `R/R B-ALL`), a **12-stage normal human B-cell developmental atlas**, **normal-tissue off-tumor safety auditing**, and **DeepMind AlphaMissense / AlphaGenome Atlas (AVI)** variant-impact profiling.

> **Mandatory Scientific & Governance Disclaimers:**
> 1. **100% Dry-Lab Research Only:** CARTAtlas is strictly for dry-lab computational research and educational use only and is **not** a clinical decision-support system.
> 2. **RNA ≠ Surface Protein:** Transcript abundance or single-cell RNA co-expression does **not** prove cell-surface protein density, CAR binding accessibility, or therapeutic superiority.
> 3. **In Silico Variant Impact ≠ Escape Proof:** Computational ORF truncations, `AlphaMissense` pathogenicity scores, and `AlphaGenome AVI` scores are hypothesis-generating predictions (`predicted_in_silico_variant_impact`) and do **not** prove clinical CAR-T epitope loss (`experimentally_demonstrated_escape`).

---

## 1. Biological Scope & Evaluated Target Panels

* **Organism Scope:** Strictly *Homo sapiens* (NCBI Taxonomy ID: `9606`; genome build `GRCh38` / `hg38`).
* **Approved Disease Entities ([`config/disease_panels.yaml`](config/disease_panels.yaml)):**
  * **LBCL:** Large B-Cell Lymphoma (`GCB` and `ABC` cell-of-origin subtypes).
  * **MCL:** Mantle Cell Lymphoma (`classical_nodal` and `leukemic_non_nodal` subtypes).
  * **R/R B-ALL:** Relapsed/Refractory B-Cell Precursor Acute Lymphoblastic Leukemia (explicitly typed as B-cell precursor ALL, never lymphoma).
* **11 Validated CAR-T Surface Targets ([`config/target_panels.yaml`](config/target_panels.yaml)):**
  * **Primary Reference Targets (`3`):** `CD19` (`930`, `P15391`), `MS4A1` / CD20 (`931`, `P11836`), `CD22` (`933`, `P20273`).
  * **Alternative Surface Candidates (`8`):** `CD79B` (`974`, `P40259`), `CD37` (`951`, `P11049`), `TNFRSF13C` / BAFF-R (`115650`, `Q96RJ3`), `CD72` (`971`, `P21854`), `ROR1` (`4919`, `Q01973`), `CD40` (`958`, `P25942`), `CD38` (`952`, `P28907`), and `CD24` (`100133941`, `P25063` — **strictly restricted to `R/R B-ALL`** and flagged for broad granulocyte/epithelial expression).
  * **Intracellular & Diagnostic Biology Markers Excluded from CAR-T Target Selection (`is_cart_surface_target: false`):** `PAX5`, `EBF1`, `TCF3`, `IKZF1`, `DNTT`, `RAG1`, `RAG2`, `VPREB1`, `IGLL1`, `MME`, `BCL6`, `IRF4`, `PRDM1`, `XBP1`, `SDC1`, `BCL2`, `MYC`, `CCND1`, `SOX11`, `CD5`.

---

## 2. Integrated Data Sources & Verified Cohorts ([`config/dataset_manifest.yaml`](config/dataset_manifest.yaml))

| Layer | Source / Accession | Organism / Build | Integrated Coverage & Provenance Gate |
| :--- | :--- | :--- | :--- |
| **RefSeq Reference Sequences** | NCBI Entrez `nuccore` (`NM_`, `NP_`) | *H. sapiens* (`9606`) | Verified **MANE Select** mRNA & CDS records (`100.0%` valid `A/T/G/C`, `EXACT_MATCH` vs. `NP_`) for all **11 surface targets** (`2026-12-08`). |
| **Normal Human B-Cell Atlas** | Jardine et al. *Nature* 2021 (Fetal BM) + King et al. *Sci. Immunol.* 2021 (Tonsil) + `GSE182434` (Tonsil `Plasma Cell`) | *H. sapiens* scRNA-seq | `29,255` normalized B-lineage cells across **8 / 12** canonical stages (`25,978` mapped; `3,277` coarse/boundary cells audited and excluded). `Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, and `Transitional B` explicitly preserved as `not_sampled_in_dataset`. |
| **LBCL Cohort** | `GSE182434` (Steen et al., *Cancer Cell* 2021) | *H. sapiens* 10x scRNA-seq | Primary DLBCL cohort (`3` ABC, `1` GCB; `3,353` malignant B cells, `10,004` TME T cells; `FL` patients excluded from LBCL). |
| **MCL Malignant & Control Bulk** | `GSE32018` (Gomez-Abad et al., *Blood* 2011) | *H. sapiens* Agilent 4x44K | `24` MCL tumors vs. `13` normal controls (`7` lymph node + `6` reactive tonsil; Welch t-test + BH FDR, never DESeq2). |
| **MCL TME Only (`CD19`-depleted)** | `GSE184031` | *H. sapiens* 10x scRNA-seq | **Blocked from malignant B-cell quantification** by `src/provenance.py`; used strictly in `tme_only_mode` (`4` Stage IV MCL patients, `1,496` TME T cells). |
| **R/R B-ALL Paired Relapse Cohort** | `GSE130116` (Witkowski et al., *Cancer Cell* 2020) | *H. sapiens* 10x scRNA-seq | Paired diagnosis / remission / relapse bone marrow (`5` `ETV6-RUNX1`, `2` `Ph+`, plus `4` healthy BM donors; `28,073` B-lineage + `53,697` TME T cells). `GSE132509` also registered (`pending_download`). |
| **Normal Tissue Safety** | `GTEx v10` + `HPA v24` (Consensus / Immune / Single-Cell / IHC) + `DICE DB` | *H. sapiens* RNA & IHC | `153 / 154` target-tissue RNA measurements across 14 critical compartments (`9` GTEx TPM, HPA `bone_marrow`/`lymph_node`/`neutrophil` nTPM, HPA `vascular_endothelium` nCPM, DICE stimulated T-cell TPM; `CD24 × activated_t_cells` genuinely unmapped because `ENSG00000272398` is absent from DICE GENCODE v19) + HPA normal-tissue IHC (`ROR1` explicitly `missing_protein_evidence`). |
| **Variant Structural Pathogenicity** | **AlphaMissense** (EBI AlphaFold DB API) | *H. sapiens* `GRCh38` | Targeted per-UniProt substitution tables (`1.56 MB` total across all 11 targets; `77,593` scored missense substitutions including extracellular domain hotspots). |
| **Splicing & Regulatory Impact** | **Google DeepMind AlphaGenome SDK (`v2.1.0`) / Atlas AVI** | *H. sapiens* `GRCh38` | Live authenticated `dna_client` verification on `CD19` (`v1:CL:0000236` human B cell) + **33,000** live-scored SNVs (`3,000` SNVs/target across 500 bp TSS/promoter + 500 bp canonical splice-junction windows). |

---

## 3. Repository Structure

```text
CARTAtlas/
├── .env.example                    # Template for NCBI Entrez & optional ALPHAGENOME_API_KEY
├── .gitignore                      # Excludes .env, caches, raw GEO/bcell_reference archives, *.h5ad
├── .licenses/                      # Third-party database license attribution notices
├── README.md                       # Platform architecture, cohorts, CLI & verification guide
├── environment.yml                 # Reproducible Conda environment specification (macOS/bioinfo)
├── requirements.txt                # Pinned/minimum Python package dependencies
├── config/
│   ├── target_panels.yaml          # 11 plasma-membrane CAR-T targets & excluded intracellular markers
│   ├── bcell_atlas_markers.yaml    # 12-stage branched human B-cell developmental DAG & markers
│   ├── disease_panels.yaml         # Approved scope (LBCL, MCL, R/R B-ALL) & target restrictions
│   └── dataset_manifest.yaml       # 14-field GEO cohort & reference-atlas provenance registry
├── data/
│   ├── raw/
│   │   ├── *_mrna_raw.fasta / *_cds_raw.fasta   # Verified MANE Select RefSeq FASTAs (11 targets)
│   │   ├── ncbi_metadata.csv       # NCBI Entrez acquisition audit table (2026-12-08)
│   │   └── reference/              # gtex, hpa_normal_tissue_protein, normal_tissue_rna_gtex_hpa,
│   │                               # alphamissense_surface_targets, alphagenome_avi_surface_targets
│   └── processed/
│       ├── genoqc_sequence_metrics.csv              # Primary 3-target mRNA/CDS QC metrics
│       └── genoqc_all_surface_sequence_metrics.csv  # All 11 surface target mRNA/CDS QC metrics
├── results/
│   ├── figures/                    # Publication-grade 300 DPI PNG charts (01_ through 09_)
│   ├── reports/
│   │   ├── qc_report.md            # Backward-compatible RefSeq sequence QC report
│   │   ├── genoqc_cart_research_report.md           # 8-section integrated multi-phase report
│   │   └── genoqc_cart_research_report_provenance.json
│   └── tables/                     # Phase 1-8 CSV/JSON result tables & *_provenance.json logs
├── src/
│   ├── __init__.py
│   ├── panels.py                   # Declarative config loader, B-cell DAG & accession validators
│   ├── provenance.py               # 14-field manifest enforcement, dataset gates & SHA-256 provenance
│   ├── fetch_ncbi_data.py          # Config-driven NCBI RefSeq acquisition (--panel primary|all_surface)
│   ├── genoqc.py                   # Nucleotide composition, UTR & ORF integrity QC engine
│   ├── development_atlas.py        # Phase 2: 12-stage donor-aware B-cell reference profiler
│   ├── disease_analysis.py         # Phase 3: LBCL, MCL, and R/R B-ALL stratified analyzers
│   ├── target_discovery.py         # Phase 4: Non-composite 10-dimension target evidence matrix
│   ├── coexpression.py             # Phase 5: Single-cell pairwise/multi-target co-expression
│   ├── antigen_escape.py           # Phase 6: ORF/isoform QC, relapse shifts & AlphaMissense/AVI layer
│   ├── safety_immunology.py        # Phase 7: Normal tissue off-tumor safety, TME & CAR-T context
│   ├── visualize.py                # 300 DPI Matplotlib visualizers (Figures 01_ through 09_)
│   └── generate_report.py          # Phase 8: Legacy (--mode sequence_qc) & integrated (--mode integrated)
└── tests/
    ├── __init__.py
    ├── test_genoqc.py              # Baseline sequence QC & RefSeq validation tests (14 tests)
    └── unit/                       # Offline deterministic phase unit tests (53 tests; 67 total)
        ├── __init__.py
        ├── test_panels.py
        ├── test_provenance.py
        ├── test_development_atlas.py
        ├── test_disease_analysis.py
        ├── test_target_discovery.py
        ├── test_coexpression.py
        ├── test_antigen_escape.py
        ├── test_safety_immunology.py
        └── test_integrated_report.py
```

---

## 4. Installation, Credentials & Environment Setup

1. **Clone & Create Environment:**
   ```bash
   git clone https://github.com/DarkGlass97/CARTAtlas.git
   cd CARTAtlas
   conda env create -f environment.yml
   # Or run directly inside an existing `bioinfo` environment containing requirements.txt packages
   ```
2. **Configure `.env` Credentials ([`.env.example`](.env.example)):**
   ```bash
   cp .env.example .env
   ```
   ```env
   NCBI_EMAIL=your_email@example.com
   NCBI_API_KEY=your_optional_ncbi_api_key
   # Optional: AlphaGenome Atlas API key for live in silico AVI scoring
   # Both ALPHAGENOME_API_KEY and ALPHA_GENOME_API_KEY are supported.
   ALPHAGENOME_API_KEY=
   ```
   *Note:* Never commit `.env` (it is ignored by [`.gitignore`](.gitignore)). When `ALPHAGENOME_API_KEY` / `ALPHA_GENOME_API_KEY` is absent, offline pipelines mark unscored AVI intervals `"unavailable_pending_api_key"` without inventing scores.

---

## 5. End-to-End 8-Phase CLI Workflow & Offline Test Verification

```bash
# Verify all 67 deterministic offline unit tests (no network required)
conda run -n bioinfo python -m unittest discover -s tests -v

# Phase 1: Acquire & validate RefSeq MANE Select sequences (primary=3 or all_surface=11)
conda run -n bioinfo python src/fetch_ncbi_data.py --panel all_surface
conda run -n bioinfo python src/genoqc.py --panel all_surface
conda run -n bioinfo python src/visualize.py --panel all_surface

# Phase 2: Normal human 12-stage B-cell development atlas
conda run -n bioinfo python src/development_atlas.py --h5ad data/processed/bcell_development_reference_combined.h5ad --unknown-stage-policy exclude --generate-figure

# Phase 3: Disease-stratified analyses (run per cohort; never pooled across diseases/platforms)
conda run -n bioinfo python src/disease_analysis.py --disease LBCL --h5ad data/processed/gse182434_lbcl_malignant_bcells.h5ad --dataset-accession GSE182434 --generate-figure

# Phase 4: Non-composite 10-dimension target discovery matrix
conda run -n bioinfo python src/target_discovery.py \
  --disease-summary-csv results/tables/disease_expression_summary.csv \
  --disease-donor-csv results/tables/disease_donor_metrics.csv \
  --disease-diff-csv results/tables/disease_differential_stats.csv \
  --atlas-summary-csv results/tables/bcell_development_atlas_summary.csv \
  --safety-profile-csv results/tables/safety_normal_tissue_profile.csv \
  --generate-figure

# Phase 5: Single-cell target co-expression combinations
conda run -n bioinfo python src/coexpression.py --disease LBCL --h5ad data/processed/gse182434_lbcl_malignant_bcells.h5ad --dataset-accession GSE182434 --combinations CD19+CD22 CD19+CD79B CD19+CD37 --generate-figure

# Phase 6: Transcript integrity, paired relapse shifts, AlphaMissense & AlphaGenome AVI
conda run -n bioinfo python src/antigen_escape.py \
  --transcript-qc-csv results/tables/antigen_escape_transcript_qc.csv \
  --disease "R/R B-ALL" \
  --h5ad data/processed/gse130116_rr_ball_bcells.h5ad \
  --dataset-accession GSE130116 \
  --alphamissense-csv data/raw/reference/alphamissense_surface_targets.csv \
  --alphagenome-avi-csv data/raw/reference/alphagenome_avi_surface_targets.csv \
  --generate-figure

# Phase 7: GTEx/HPA/DICE normal tissue safety & TME / CAR-T context
conda run -n bioinfo python src/safety_immunology.py --disease MCL --gtex-csv data/raw/reference/normal_tissue_rna_gtex_hpa.csv --hpa-csv data/raw/reference/hpa_normal_tissue_protein.csv --h5ad data/processed/gse184031_mcl_tme_tcells.h5ad --dataset-accession GSE184031 --tme-only --generate-figure

# Phase 8: Reports (legacy sequence QC or strict integrated 8-section synthesis)
conda run -n bioinfo python src/generate_report.py --mode sequence_qc
conda run -n bioinfo python src/generate_report.py --mode integrated --strict
```

---

## 6. Verified Output Catalog (11-Target Sequence QC, Multi-Phase Tables & Figures `01_`–`09_`)

### RefSeq MANE Select Sequence QC Summary (All 11 Surface Targets, `100.0%` Valid `A/T/G/C`)
Source: [`data/processed/genoqc_all_surface_sequence_metrics.csv`](data/processed/genoqc_all_surface_sequence_metrics.csv) and [`results/tables/genoqc_all_surface_summary_statistics.csv`](results/tables/genoqc_all_surface_summary_statistics.csv):

| Gene | Antigen | mRNA Accession | mRNA (bp) | mRNA GC% | CDS (bp) | Protein (`NP_`) | Protein Length | ORF Status |
| :--- | :--- | :--- | ---: | ---: | ---: | :--- | ---: | :--- |
| `CD19` | CD19 *(Ref)* | `NM_001770.6` | 1,918 | 59.54% | 1,671 | `NP_001761.3` | 556 aa | Valid ORF (`EXACT_MATCH`) |
| `MS4A1` | CD20 *(Ref)* | `NM_152866.3` | 3,556 | 37.80% | 894 | `NP_690605.1` | 297 aa | Valid ORF (`EXACT_MATCH`) |
| `CD22` | CD22 *(Ref)* | `NM_001771.4` | 3,274 | 55.13% | 2,544 | `NP_001762.2` | 847 aa | Valid ORF (`EXACT_MATCH`) |
| `CD79B` | CD79B | `NM_000626.4` | 1,246 | 59.79% | 690 | `NP_000617.1` | 229 aa | Valid ORF (`EXACT_MATCH`) |
| `CD37` | CD37 | `NM_001774.3` | 1,259 | 58.54% | 846 | `NP_001765.1` | 281 aa | Valid ORF (`EXACT_MATCH`) |
| `TNFRSF13C` | BAFF-R | `NM_052945.4` | 3,923 | 56.11% | 555 | `NP_443177.1` | 184 aa | Valid ORF (`EXACT_MATCH`) |
| `CD72` | CD72 | `NM_001782.3` | 1,531 | 54.21% | 1,080 | `NP_001773.1` | 359 aa | Valid ORF (`EXACT_MATCH`) |
| `ROR1` | ROR1 | `NM_005012.4` | 5,858 | 44.18% | 2,814 | `NP_005003.2` | 937 aa | Valid ORF (`EXACT_MATCH`) |
| `CD40` | CD40 | `NM_001250.6` | 1,682 | 50.71% | 834 | `NP_001241.1` | 277 aa | Valid ORF (`EXACT_MATCH`) |
| `CD38` | CD38 | `NM_001775.4` | 5,620 | 42.28% | 903 | `NP_001766.2` | 300 aa | Valid ORF (`EXACT_MATCH`) |
| `CD24` | CD24 *(B-ALL only)* | `NM_001359084.1` | 2,156 | 41.09% | 243 | `NP_001346013.1` | 80 aa | Valid ORF (`EXACT_MATCH`) |

### Publication Figures (`300 DPI` PNG) & Integrated Report
* **RefSeq Sequence QC (11 Targets):** [`01_sequence_length_comparison.png`](results/figures/01_sequence_length_comparison.png), [`02_gc_percentage_comparison.png`](results/figures/02_gc_percentage_comparison.png), [`03_nucleotide_composition_qc.png`](results/figures/03_nucleotide_composition_qc.png)
* **Phases 2–7 Multi-Cohort Visualizations:**
  * [`04_bcell_development_atlas.png`](results/figures/04_bcell_development_atlas.png) — 12-stage normal B-cell development dotplot (`8/12` sampled; `Pre-BI`/`Large Pre-BII`/`Small Pre-BII`/`Transitional B` marked `N/S`)
  * [`05_disease_target_profiles.png`](results/figures/05_disease_target_profiles.png) — Stratified `LBCL` / `MCL` / `R/R B-ALL` surface targets vs. intracellular biology markers
  * [`06_target_discovery_matrix.png`](results/figures/06_target_discovery_matrix.png) — Non-composite 10-dimension CAR-T target evidence matrix
  * [`07_target_coexpression_combinations.png`](results/figures/07_target_coexpression_combinations.png) — Donor-level single-cell co-expression & single-antigen-loss residual coverage
  * [`08_antigen_escape_analysis.png`](results/figures/08_antigen_escape_analysis.png) — Isoform ORF integrity & `GSE130116` paired diagnosis vs. relapse shifts
  * [`09_safety_and_tme_context.png`](results/figures/09_safety_and_tme_context.png) — GTEx/HPA/DICE normal-tissue safety (`153/154` RNA cells + IHC) & donor-stratified TME signatures
* **Integrated Multi-Phase Scientific Report:** [`results/reports/genoqc_cart_research_report.md`](results/reports/genoqc_cart_research_report.md)
* **Backward-Compatible RefSeq Report:** [`results/reports/qc_report.md`](results/reports/qc_report.md)

---

## 7. Key References
1. **NCBI RefSeq & MANE:** Morales, J. et al. (2022). A joint NCBI and EMBL-EBI transcript set for clinical genomics and reporting. *Nature*, 604(7905), 310–315.
2. **LBCL & Tonsil scRNA-seq (`GSE182434`):** Steen, C. B. et al. (2021). The landscape of tumor cell states and ecosystems in diffuse large B cell lymphoma. *Cancer Cell*, 39(10), 1422–1437.
3. **MCL Bulk (`GSE32018`):** Gomez-Abad, C. et al. (2011). A diagnostic microRNA signature for mantle cell lymphoma. *Blood*, 118(12), e69–e78.
4. **R/R B-ALL Paired Relapse (`GSE130116`):** Witkowski, M. T. et al. (2020). Extensive remodeling of the immune microenvironment in B cell acute lymphoblastic leukemia. *Cancer Cell*, 37(6), 867–882.
5. **Normal Human B-Cell Atlases:** Jardine, L. et al. (2021), *Nature*; King, H. W. et al. (2021), *Sci. Immunol.*
6. **Normal Tissue & Immune References:** GTEx Consortium (v10); Human Protein Atlas (v24); Schmiedel, B. J. et al. (2018), DICE Database (*Cell*).
7. **DeepMind Variant Effect Models:** Cheng, J. et al. (2023), Accurate proteome-wide missense variant effect prediction with AlphaMissense (*Science*); Avsec, Ž. et al. (2025/2026), AlphaGenome & Atlas AVI.
