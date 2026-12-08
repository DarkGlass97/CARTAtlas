# GenoQC — Gene and Transcript Sequence Quality Control for CAR-T Targets

A modular, reproducible Python bioinformatics pipeline for programmatic acquisition, biological validation, and nucleotide quality control (QC) of canonical human Chimeric Antigen Receptor T-cell (CAR-T) therapy target reference sequences (**CD19**, **CD20 / `MS4A1`**, and **CD22**).

---

## 1. Overview & CAR-T Biological Background

**GenoQC** automates the retrieval of curated **MANE Select** reference transcripts from NCBI RefSeq and performs deterministic nucleotide quality control and open reading frame (ORF) validation on both full-length mRNA transcripts and extracted Coding Sequences (CDS) in *Homo sapiens* (NCBI Taxonomy ID: `9606`).

> **Scope Note:** This pipeline analyzes curated NCBI RefSeq reference sequences, not patient-derived or experimentally sequenced samples.

CAR-T cell immunotherapy engineers patient T-lymphocytes to recognize cell-surface antigens expressed on B-cell malignancies:

* **CD19 (`CD19`, Gene ID: `930`):** A single-pass Type I transmembrane glycoprotein expressed across the B-cell lineage, functioning as a B-cell receptor (BCR) co-receptor.
* **CD20 (`MS4A1`, Gene ID: `931`):** A four-pass transmembrane surface protein involved in B-cell activation and calcium signaling; its official HGNC human gene symbol is **`MS4A1`**.
* **CD22 (`CD22`, Gene ID: `933`):** A single-pass Type I transmembrane sialic acid-binding immunoglobulin-like lectin (Siglec) that regulates BCR signaling.

---

## 2. Research Objectives & Technologies Used

### Research Objectives
1. Programmatically query NCBI Entrez (`nuccore`) to retrieve RefSeq (`NM_`) mRNA records for human `CD19`, `MS4A1`, and `CD22` (excluding predicted `XM_` models).
2. Validate each record against *Homo sapiens* (TaxID: `9606`) and its expected NCBI Gene ID (`930`, `931`, `933`), and enforce strict **MANE Select** uniqueness (fail-fast without silent fallback).
3. Extract annotated `CDS` features, validate ORF integrity (`ATG` start, length divisible by 3, valid terminal stop codon, zero internal in-frame stop codons), and verify 100% amino acid identity against annotated NCBI RefSeq proteins (`NP_`).
4. Extract 5' UTR and 3' UTR lengths when GenBank CDS orientation and coordinates are unambiguous.
5. Compute nucleotide composition and QC metrics, generate 300 DPI figures, and build a scientific Markdown QC report only after all mandatory validations pass.

### Technologies Used
* **Language:** Python 3.11
* **Bioinformatics & Data:** Biopython (`Bio.Entrez`, `Bio.SeqIO`, `Bio.Seq`), Pandas, NumPy
* **Visualization:** Matplotlib
* **Configuration & Testing:** `python-dotenv`, `unittest`
* **Environment Management:** Conda / Miniforge (`environment.yml`)

---

## 3. Data Sources

All reference sequences were retrieved from **NCBI RefSeq** via Entrez E-utilities (`nuccore`, GenBank format) on **`2026-12-08`**:

| Target Antigen | Official Gene Symbol | NCBI Gene ID | Organism | TaxID | RefSeq mRNA Accession | CDS Accession | RefSeq Protein Accession | Transcript Status | Retrieved `NM_` Records | Download Date |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | ---: | :--- |
| **CD19** | `CD19` | 930 | *Homo sapiens* | 9606 | `NM_001770.6` | `NM_001770.6_CDS` | `NP_001761.3` | MANE Select | 3 | 2026-12-08 |
| **CD20** | `MS4A1` | 931 | *Homo sapiens* | 9606 | `NM_152866.3` | `NM_152866.3_CDS` | `NP_690605.1` | MANE Select | 3 | 2026-12-08 |
| **CD22** | `CD22` | 933 | *Homo sapiens* | 9606 | `NM_001771.4` | `NM_001771.4_CDS` | `NP_001762.2` | MANE Select | 5 | 2026-12-08 |

---

## 4. Methodology & Project Directory Structure

### QC & Validation Methodology
* **Unambiguous GC% & AT%:** $\text{GC\%} = \frac{G + C}{A + T + G + C} \times 100$ and $\text{AT\%} = \frac{A + T}{A + T + G + C} \times 100$ (excludes `N` and IUPAC ambiguous symbols from the denominator).
* **N%:** $\frac{N}{\text{Total Length}} \times 100$ (`N` bases only).
* **IUPAC Ambiguous%:** $\frac{\text{Other IUPAC Ambiguous Bases}}{\text{Total Length}} \times 100$.
* **Total Ambiguous%:** $\frac{N + \text{Other IUPAC Ambiguous Bases}}{\text{Total Length}} \times 100$.
* **Valid Nucleotide%:** $\frac{A + T + G + C}{\text{Total Length}} \times 100$ (measures reference sequence completeness, distinct from experimental sequencing quality).
* **CDS & Protein Validation:** Checks `ATG` initiation codon, length divisible by 3, valid terminal stop codon (`TAA`, `TAG`, `TGA`), absence of internal in-frame stop codons, and exact amino acid match against the GenBank `NP_` protein translation.
* **UTR Extraction:** Extracts 5' UTR and 3' UTR lengths from exact forward-strand GenBank CDS coordinates (`loc.start`, `loc.end`) without inventing boundaries when coordinates or orientation are ambiguous.
* **Secondary Descriptive Metrics (`N50` / `L50`):** Computed per sequence group for methodological completeness; not used as standalone quality indicators for small targeted transcript panels.

### Project Directory Structure
```text
GenoQC/
├── .env.example                    # Template for NCBI Entrez credentials
├── .gitignore                      # Git ignore rules (.env, cache, IDE files, large omics data)
├── config/
│   ├── target_panels.yaml          # Reference targets, surface candidates & non-target markers
│   ├── bcell_atlas_markers.yaml    # 12-stage branched human B-cell developmental DAG & markers
│   ├── disease_panels.yaml         # Approved disease scope (LBCL, MCL, R/R B-ALL)
│   └── dataset_manifest.yaml       # External GEO dataset registry & inclusion/exclusion gates
├── environment.yml                 # Reproducible Conda environment (macOS)
├── requirements.txt                # Python package dependencies (incl. PyYAML, pytest)
├── README.md                       # Project documentation
├── data/
│   ├── raw/                        # Raw NCBI FASTA files and metadata CSV
│   └── processed/                  # Computed per-sequence QC metrics CSV
├── results/
│   ├── figures/                    # Publication-grade 300 DPI PNG charts
│   ├── reports/                    # Legacy sequence QC & integrated multi-phase Markdown reports
│   └── tables/                     # Group-level summary statistics & Phase 2-7 CSV/JSON outputs
├── src/
│   ├── __init__.py
│   ├── panels.py                   # Declarative config loader & biological/identifier validator
│   ├── provenance.py               # 14-field manifest validator & JSON/CSV provenance logger
│   ├── development_atlas.py        # Phase 2: 12-stage normal B-cell developmental profiler
│   ├── disease_analysis.py         # Phase 3: LBCL, MCL, and R/R B-ALL disease analyzers
│   ├── target_discovery.py         # Phase 4: Non-composite 10-dimension target evaluation
│   ├── coexpression.py             # Phase 5: Single-cell target co-expression combinations
│   ├── antigen_escape.py           # Phase 6: Transcript integrity & relapse escape shifts
│   ├── safety_immunology.py        # Phase 7: Normal tissue safety & TME/CAR-T context
│   ├── fetch_ncbi_data.py          # NCBI Entrez acquisition, GeneID/MANE/CDS/UTR validation
│   ├── genoqc.py                   # Sequence QC metrics, ORF validation & summary statistics
│   ├── visualize.py                # 300 DPI Matplotlib figure generation (Figures 1-9)
│   └── generate_report.py          # Phase 8: Legacy QC & integrated 8-section scientific reports
└── tests/
    ├── __init__.py
    ├── test_genoqc.py              # Deterministic baseline unit tests (14 tests)
    └── unit/
        ├── __init__.py
        ├── test_panels.py          # Offline tests for config panels, DAG, & accession validators
        ├── test_provenance.py      # Offline tests for dataset manifest & provenance logging
        ├── test_development_atlas.py # Offline tests for 12-stage B-cell atlas & Figure 4
        ├── test_disease_analysis.py  # Offline tests for LBCL/MCL/R/R B-ALL & Figure 5
        ├── test_target_discovery.py  # Offline tests for 10-dimension evidence matrix & Figure 6
        ├── test_coexpression.py      # Offline tests for single-cell co-expression & Figure 7
        ├── test_antigen_escape.py    # Offline tests for isoform QC, escape shifts & Figure 8
        ├── test_safety_immunology.py # Offline tests for normal-tissue safety, TME & Figure 9
        └── test_integrated_report.py # Offline tests for backward-compatible & integrated reports
```

---

## 5. Installation, Environment Setup, and How to Run

### 1. Clone the Repository
```bash
git clone https://github.com/DarkGlass97/GenoQC.git
cd GenoQC
```

### 2. Create and Activate the Conda Environment
```bash
conda env create -f environment.yml
conda activate genoqc
```

### 3. Configure NCBI Entrez & Optional AlphaGenome Credentials
Copy `.env.example` to `.env` and enter your email address (plus optional NCBI and AlphaGenome API keys):
```bash
cp .env.example .env
```
Example `.env`:
```env
NCBI_EMAIL=your_email@example.com
NCBI_API_KEY=your_optional_ncbi_api_key
# Optional: AlphaGenome Atlas API key for live in silico AVI scoring
ALPHAGENOME_API_KEY=
```
Note: If `ALPHAGENOME_API_KEY` is unconfigured, GenoQC gracefully records AlphaGenome AVI numeric fields as `"unavailable_pending_api_key"` rather than inventing scores, while keeping gene-filtered AlphaMissense reference summaries active.

### 4. Run the Pipeline
Execute each module sequentially from the project root:
```bash
# Step 1: Fetch and validate canonical MANE Select mRNA, CDS, UTR, and NP_ protein data
python src/fetch_ncbi_data.py

# Step 2: Run sequence quality control, ORF validation, and summary statistics
python src/genoqc.py

# Step 3: Generate 300 DPI comparison figures
python src/visualize.py

# Step 4: Generate the validated scientific Markdown QC report
python src/generate_report.py
```

### 5. Run Unit Tests
All unit tests are deterministic, offline, and do not require live NCBI access:
```bash
python -m unittest discover -s tests -v
```

---

## Phase 1: Declarative Configuration, Panel Validation & Provenance

Phase 1 extends GenoQC with a declarative, fail-fast configuration and provenance layer strictly scoped to *Homo sapiens* (`tax_id: 9606`) and 100% dry-lab computational research:

* **`config/` Declarative YAML Specifications:**
  * [`config/target_panels.yaml`](config/target_panels.yaml): Separates canonical `primary_reference_targets` (`CD19`, `MS4A1`/`CD20`, `CD22`) and `alternative_surface_candidates` (`CD79B`, `CD37`, `TNFRSF13C`/`BAFF-R`, `CD72`, `ROR1`, `CD40`, `CD38`, plus `R/R B-ALL`-restricted `CD24`) from `non_target_markers` explicitly flagged `is_cart_surface_target: false` (e.g., `PAX5`, `CCND1`, `SOX11`, `CD5`).
  * [`config/bcell_atlas_markers.yaml`](config/bcell_atlas_markers.yaml): Models 12 normal human B-cell developmental stages (`Pro-B` through `Plasma Cell`) as a branched directed acyclic graph (DAG) with canonical positive and low/absent markers.
  * [`config/disease_panels.yaml`](config/disease_panels.yaml): Enforces the 3-disease research scope (`LBCL`, `MCL`, `R/R B-ALL`), subtype annotations, and disease-relevant surface targets.
  * [`config/dataset_manifest.yaml`](config/dataset_manifest.yaml): Registers external GEO cohorts (`GSE182434`, `GSE32018`, `GSE184031`, `GSE130116`, `GSE132509`) with a mandatory 14-field metadata schema and explicit inclusion/exclusion gates (blocking CD19-depleted `GSE184031` from malignant B-cell quantification).
* **[`src/panels.py`](src/panels.py):** Loads and validates `target_panels.yaml`, `bcell_atlas_markers.yaml`, and `disease_panels.yaml`; enforces *Homo sapiens* (`tax_id: 9606`), NCBI Gene ID, UniProtKB, and RefSeq/Ensembl accession formats; validates the 12-stage B-cell DAG topology; and provides `get_primary_reference_targets()`, `get_alternative_surface_candidates()`, `validate_cart_target_candidate()`, `validate_bcell_atlas_graph()`, and `get_disease_panel()`.
* **[`src/provenance.py`](src/provenance.py):** Validates the 14-field `dataset_manifest.yaml` schema, blocks excluded datasets from prohibited analytical roles via `validate_dataset_for_role()`, and writes reproducible JSON/CSV provenance records (`record_analysis_provenance()`) with SHA-256 checksums and the mandatory disclaimer `"RNA expression does not prove surface protein density or CAR recognition"`.
* **Panel-Driven [`src/fetch_ncbi_data.py`](src/fetch_ncbi_data.py):** Defaults to `get_primary_reference_targets()` and curated `NM_`/`NP_` validation while adding optional `--panel primary|alternative|all_surface`, `--disease`, and `--allow-predicted` (`XM_`/`XP_`) CLI flags.
* **Offline Unit Tests ([`tests/unit/test_panels.py`](tests/unit/test_panels.py), [`tests/unit/test_provenance.py`](tests/unit/test_provenance.py)):** Verify config loading, non-target rejection, `CD24` disease restriction, 3-disease enforcement, 12-stage DAG cycle detection, manifest schema/exclusion gates, and provenance logging without network access.

---

## Phase 2: Normal Human B-Cell Development Reference Atlas

Phase 2 implements the branched 12-stage normal human B-cell developmental reference profiler (`Pro-B` through `Plasma Cell`) across `bone_marrow`, `peripheral_blood`, and `secondary_lymphoid` compartments:

* **[`src/development_atlas.py`](src/development_atlas.py):**
  * **Strict Annotation Enforcement:** Validates explicit published stage labels (`stage_col`), donor IDs (`donor_col`), and tissue origins (`tissue_col`) against [`config/bcell_atlas_markers.yaml`](config/bcell_atlas_markers.yaml). Unrecognized or missing stage labels fail fast by default (or are explicitly excluded and logged when `unknown_stage_policy="exclude"`), and unsampled stages are recorded as `"not_sampled_in_dataset"` rather than zero expression.
  * **Donor-Aware & Tissue-Stratified Quantification:** Computes per-donor, per-tissue, per-stage `rna_mean_expression` and `rna_pct_expressing`, then aggregates equally across donors (`donor_count`, `cell_count`, donor mean/median) across primary reference targets, alternative surface candidates, and canonical developmental markers.
  * **Strict RNA vs. Surface Protein Separation:** Keeps RNA metrics separate from `surface_protein_abundance` (supporting optional CITE-seq/ADT tables or curated annotations, and reporting `"unavailable_in_dataset"` when absent without RNA-based imputation).
  * **Outputs & Provenance:** Saves [`results/tables/bcell_development_atlas_summary.csv`](results/tables/bcell_development_atlas_summary.csv), [`results/tables/bcell_development_donor_metrics.csv`](results/tables/bcell_development_donor_metrics.csv), and provenance JSON via `src/provenance.py`.
  * **CLI Usage (`.h5ad`):**
    ```bash
    conda run -n bioinfo python src/development_atlas.py \
      --h5ad path/to/bcell_atlas.h5ad \
      --stage-col bcell_stage \
      --donor-col donor_id \
      --tissue-col tissue_origin \
      --generate-figure
    ```
* **Visualization ([`src/visualize.py`](src/visualize.py)):** Adds `plot_bcell_development_atlas()` rendering [`results/figures/04_bcell_development_atlas.png`](results/figures/04_bcell_development_atlas.png) (300 DPI dotplot grouped by anatomical compartment and target tier, marking unsampled stages `"N/S"`).
* **Offline Unit Tests ([`tests/unit/test_development_atlas.py`](tests/unit/test_development_atlas.py)):** Uses deterministic `AnnData` and DataFrame fixtures to verify 12-stage validation, unsampled-stage/missing-gene reporting, equal donor weighting, tissue stratification, RNA vs. surface protein separation, and end-to-end CSV/provenance/PNG generation.

---

## Phase 3: Disease Biology Modules (LBCL, MCL, R/R B-ALL)

Phase 3 adds modular, disease-stratified target analyzers strictly scoped to `LBCL`, `MCL`, and `R/R B-ALL` (explicitly preserving `R/R B-ALL` as `"B-cell precursor acute lymphoblastic leukemia"`, never a lymphoma):

* **[`src/disease_analysis.py`](src/disease_analysis.py):**
  * **Guardrails & Manifest Enforcement:** Rejects out-of-scope malignancies, validates cohorts via `src/provenance.py` (blocking CD19-depleted `GSE184031` from malignant B-cell quantification unless `--tme-only` is specified), prevents cross-cohort/cross-platform pooling, and keeps CAR-T surface candidates strictly separated from intracellular/diagnostic markers (`CCND1`, `SOX11`, `CD5`, `BCL6`, `PAX5`, etc.).
  * **Submodules:**
    * `analyze_lbcl(...)`: Preserves `GCB`, `ABC`, and `unclassified` subtypes plus pre- vs. post-treatment strata with donor-level `GCB` vs. `ABC` BH-FDR differential stats.
    * `analyze_mcl(...)`: Supports scRNA-seq and bulk cohorts (`GSE32018`), evaluating `ROR1`, BCR-associated surface candidates, and malignant vs. normal B-cell BH-FDR stats.
    * `analyze_rr_ball(...)`: Stratifies by `pre_treatment` (`diagnosis`) vs. `relapse` vs. `healthy_control`, tracks early `Pro-B`/`Pre-B` signatures, `CD24` safety-flagged candidacy, and coordinated `CD19`/`PAX5`/`EBF1` downregulation.
  * **Outputs & Provenance:** Saves [`results/tables/disease_expression_summary.csv`](results/tables/disease_expression_summary.csv), [`results/tables/disease_donor_metrics.csv`](results/tables/disease_donor_metrics.csv), optional `disease_differential_stats.csv`, and provenance JSON via `src/provenance.py`.
  * **CLI Usage:**
    ```bash
    conda run -n bioinfo python src/disease_analysis.py \
      --disease LBCL \
      --h5ad path/to/lbcl.h5ad \
      --dataset-accession GSE182434 \
      --generate-figure
    ```
* **Visualization ([`src/visualize.py`](src/visualize.py)):** Adds `plot_disease_target_profiles()` rendering [`results/figures/05_disease_target_profiles.png`](results/figures/05_disease_target_profiles.png) with separate stacked panels for CAR-T surface targets vs. intracellular/diagnostic biology markers.
* **Offline Unit Tests ([`tests/unit/test_disease_analysis.py`](tests/unit/test_disease_analysis.py)):** Verifies out-of-scope rejection, `R/R B-ALL` disease-category labeling, `GSE184031` blocking, subtype/treatment stratification, intracellular marker separation, BH-FDR stats, donor-aware aggregation, and end-to-end table/figure generation.

---

## Phase 4: Evidence-Based Alternative CAR-T Target Discovery

Phase 4 evaluates primary reference antigens (`CD19`, `MS4A1`, `CD22`) alongside alternative surface candidates (`CD79B`, `CD37`, `TNFRSF13C`, `CD72`, `ROR1`, `CD40`, `CD38`, plus `R/R B-ALL`-restricted `CD24`) independently for `LBCL`, `MCL`, and `R/R B-ALL`:

* **[`src/target_discovery.py`](src/target_discovery.py):**
  * **Strict Guardrails:** Enforces `validate_cart_target_candidate(...)` from `src/panels.py` (rejecting intracellular/diagnostic markers such as `CCND1`, `SOX11`, `PAX5`, `CD5`), prohibits any single composite/weighted score (`composite_scoring_disabled: true`), and embeds `rna_proves_surface_density: false` and `clinical_recommendation: false`.
  * **10 Independent Evidence Dimensions:** Assembles `dim01_disease_rna_expression`, `dim02_normal_bcell_development`, `dim03_single_cell_distribution`, `dim04_tumor_heterogeneity`, `dim05_protein_level_evidence` (explicitly `"missing_protein_evidence"` when absent—never imputed from RNA), `dim06_normal_tissue_expression`, `dim07_disease_subtype_relevance`, `dim08_existing_cart_evidence`, `dim09_antigen_escape_considerations`, and `dim10_safety_limitations`.
  * **Outputs & Provenance:** Writes [`results/tables/target_discovery_evidence_matrix.csv`](results/tables/target_discovery_evidence_matrix.csv), [`results/tables/target_discovery_evidence_matrix.json`](results/tables/target_discovery_evidence_matrix.json), and provenance JSON via `src/provenance.py`.
  * **CLI Usage:**
    ```bash
    conda run -n bioinfo python src/target_discovery.py --generate-figure
    ```
* **Visualization ([`src/visualize.py`](src/visualize.py)):** Adds `plot_target_evidence_matrix()` rendering [`results/figures/06_target_discovery_matrix.png`](results/figures/06_target_discovery_matrix.png) across independent evidence dimensions per disease without collapsing into a composite score.
* **Offline Unit Tests ([`tests/unit/test_target_discovery.py`](tests/unit/test_target_discovery.py)):** Verifies all 10 dimensions, absence of composite scores, intracellular marker rejection, `CD24` restriction to `R/R B-ALL`, explicit `"missing_protein_evidence"` reporting, and end-to-end CSV/JSON/provenance/PNG export.

---

## Phase 5: Single-Cell Target Co-Expression & Combination Analysis

Phase 5 quantifies single-cell pairwise and multi-target RNA co-expression combinations (`A+B+` / `All+`, `A+B-`, `A-B+`, `A-B-` escape reservoir, union coverage, and simulated single-antigen loss) across `LBCL`, `MCL`, and `R/R B-ALL`:

* **[`src/coexpression.py`](src/coexpression.py):**
  * **Strict Single-Cell & Target Guardrails:** Fails fast on bulk RNA-seq or donor-aggregated tables, validates every target via `validate_cart_target_candidate(...)` (blocking `CCND1`, `SOX11`, `PAX5`, `CD5`, and enforcing `CD24` restriction to `R/R B-ALL`), and blocks excluded datasets (`GSE184031`) via `src/provenance.py`.
  * **Donor-Aware Metrics & Sensitivity Thresholds:** Aggregates counts/percentages at the donor level (mean, median, IQR across donors) across subtype and treatment strata (`GCB` vs. `ABC`; `pre_treatment` vs. `relapse`) and embeds explicit caveats (`single_cell_rna_coexpression_does_not_prove_surface_protein_coexpression`, `dual_target_superiority_not_assumed_from_rna_alone`, `serial_vs_tandem_vs_bicistronic_car_efficacy_requires_preclinical_clinical_validation`).
  * **Outputs & Provenance:** Saves [`results/tables/coexpression_donor_metrics.csv`](results/tables/coexpression_donor_metrics.csv), [`results/tables/coexpression_summary.csv`](results/tables/coexpression_summary.csv), and provenance JSON via `src/provenance.py`.
  * **CLI Usage:**
    ```bash
    conda run -n bioinfo python src/coexpression.py \
      --disease LBCL \
      --h5ad path/to/lbcl_sc.h5ad \
      --dataset-accession GSE182434 \
      --combinations CD19+CD22 CD19+CD79B \
      --generate-figure
    ```
* **Visualization ([`src/visualize.py`](src/visualize.py)):** Adds `plot_target_coexpression()` rendering [`results/figures/07_target_coexpression_combinations.png`](results/figures/07_target_coexpression_combinations.png).
* **Offline Unit Tests ([`tests/unit/test_coexpression.py`](tests/unit/test_coexpression.py)):** Verifies bulk/aggregated rejection, intracellular/restricted target blocking, exact pairwise & 3-target arithmetic with unequal donor cell counts, subtype/relapse stratification, and end-to-end table/figure generation.

---

## Phase 6: Antigen Escape, Isoform & Transcript Integrity Analysis

Phase 6 integrates [`src/genoqc.py`](src/genoqc.py) sequence QC with isoform ORF integrity checks and donor-aware `pre_treatment` vs. `relapse` escape profiling for `CD19`, `MS4A1`, `CD22`, and alternative CAR-T candidates:

* **[`src/antigen_escape.py`](src/antigen_escape.py):**
  * **Transcript & CDS Integrity:** Strictly validates RefSeq/Ensembl accessions (`NM_`, `XM_`, `NR_`, `ENST`, `NP_`, `XP_`, `ENSP`), reuses `analyze_single_sequence()` from `src/genoqc.py`, detects premature stop codons (PTC), frameshifts, and `delta_aa` truncations, and classifies every variant strictly as `"experimentally_demonstrated_escape"` (requiring citation), `"predicted_structural_or_orf_impact"`, or `"transcript_isoform_observed_unverified"`.
  * **Relapse Shifts & Lineage Plasticity:** Quantifies donor-aware `pre_treatment` vs. `relapse` changes across primary targets, alternative candidates, and B-cell identity regulators (`PAX5`, `EBF1`, `TCF3`, `IKZF1`), flagging coordinated downregulation as `"suspected_lineage_plasticity_signature"` requiring orthogonal confirmation.
  * **AlphaMissense & AlphaGenome Atlas / AVI Reference Layer (`summarize_variant_impact_references`):** Integrates compact gene-filtered reference summaries from [`data/raw/reference/alphamissense_surface_targets.csv`](data/raw/reference/alphamissense_surface_targets.csv) (missense pathogenicity fractions, median/90th-percentile scores, extracellular domain hotspots) and [`data/raw/reference/alphagenome_avi_surface_targets.csv`](data/raw/reference/alphagenome_avi_surface_targets.csv) (GRCh38 genomic intervals and splice/regulatory AVI focus, gracefully recording `"unavailable_pending_api_key"` when `ALPHAGENOME_API_KEY` is absent). All metrics are tagged strictly as `"predicted_in_silico_variant_impact"` (completely separate from `"experimentally_demonstrated_escape"`) with caveat `in_silico_missense_or_avi_prediction_does_not_prove_car_epitope_loss`.
  * **Outputs & Provenance:** Saves [`results/tables/antigen_escape_transcript_qc.csv`](results/tables/antigen_escape_transcript_qc.csv), [`results/tables/antigen_escape_treatment_shifts.csv`](results/tables/antigen_escape_treatment_shifts.csv), [`results/tables/antigen_escape_variant_impact_summary.csv`](results/tables/antigen_escape_variant_impact_summary.csv), and provenance JSON via `src/provenance.py` with explicit caveats (`rna_isoform_detection_does_not_prove_surface_epitope_loss`, `predicted_orf_truncation_requires_protein_level_evidence`, `in_silico_missense_or_avi_prediction_does_not_prove_car_epitope_loss`).
  * **CLI Usage:**
    ```bash
    conda run -n bioinfo python src/antigen_escape.py \
      --transcript-qc-csv results/tables/antigen_escape_transcript_qc.csv \
      --disease "R/R B-ALL" \
      --h5ad path/to/ball.h5ad \
      --dataset-accession GSE130116 \
      --alphamissense-csv data/raw/reference/alphamissense_surface_targets.csv \
      --alphagenome-avi-csv data/raw/reference/alphagenome_avi_surface_targets.csv \
      --generate-figure
    ```
* **Visualization ([`src/visualize.py`](src/visualize.py)):** Adds `plot_antigen_escape_profiles()` rendering two-panel [`results/figures/08_antigen_escape_analysis.png`](results/figures/08_antigen_escape_analysis.png) (Panel A: CDS length/ORF integrity & evidence tier; Panel B: `pre_treatment` vs. `relapse` expression shifts).
* **Offline Unit Tests ([`tests/unit/test_antigen_escape.py`](tests/unit/test_antigen_escape.py)):** Verifies `src/genoqc.py` reuse, PTC/frameshift/truncation detection, identifier/citation guardrails, coordinated `CD19`/`PAX5`/`EBF1` downregulation detection, and end-to-end CSV/provenance/PNG export.

---

## Phase 7: Normal Tissue Safety & Immunological / CAR-T Context

Phase 7 implements normal-tissue on-target/off-tumor safety profiling and TME/CAR-T engineering context across primary reference targets (`CD19`, `MS4A1`, `CD22`) and alternative surface candidates (`CD79B`, `CD37`, `TNFRSF13C`, `CD72`, `ROR1`, `CD40`, `CD38`, plus `R/R B-ALL`-restricted `CD24`):

* **[`src/safety_immunology.py`](src/safety_immunology.py):**
  * **Normal Tissue & Immune-Lineage Profiling:** Integrates standardized GTEx bulk tissue RNA tables, HPA IHC/protein reliability tables, and UniProt extracellular topology while strictly separating B-lineage depletion liabilities from non-B-cell off-tumor liabilities (`CD24` granulocytes/epithelia, `CD38` activated T/NK/myeloid/plasma cells, `CD40` endothelium/APCs, `ROR1` selected adult/fetal tissues). Explicitly reports `"missing_protein_evidence"` and `"tissue_not_sampled"` and embeds `rna_absence_does_not_prove_protein_absence`, `low_normal_tissue_rna_does_not_guarantee_safety`, and `research_and_educational_use_only_not_for_clinical_decision_support`.
  * **TME Immune-State Profiling (`analyze_tme_context`):** Evaluates donor-aware activation/cytotoxicity, exhaustion/checkpoints, memory/persistence, and immunosuppressive TME signatures (supporting `tme_only_mode=True` for CD19-depleted cohorts such as `GSE184031`).
  * **CAR-T Engineering Context (`build_cart_engineering_context`):** Separates `"computational_observation"`, `"preclinical_evidence"`, `"clinical_evidence"`, and `"mechanistic_hypothesis"` across dual-target, multi-target, logic-gated, and armored CAR-T concepts without simulating unvalidated efficacy or producing clinical recommendations.
  * **Outputs & Provenance:** Saves [`results/tables/safety_normal_tissue_profile.csv`](results/tables/safety_normal_tissue_profile.csv), [`results/tables/immunology_tme_cart_context.csv`](results/tables/immunology_tme_cart_context.csv), and provenance JSON via `src/provenance.py`.
  * **CLI Usage:**
    ```bash
    conda run -n bioinfo python src/safety_immunology.py \
      --disease MCL \
      --gtex-csv path/to/gtex.csv \
      --hpa-csv path/to/hpa.csv \
      --h5ad path/to/mcl_tme.h5ad \
      --dataset-accession GSE184031 \
      --tme-only \
      --generate-figure
    ```
* **Visualization ([`src/visualize.py`](src/visualize.py)):** Adds `plot_safety_and_tme_context()` rendering two-panel [`results/figures/09_safety_and_tme_context.png`](results/figures/09_safety_and_tme_context.png) (Panel A: normal tissue heatmap masking unsampled tissues/missing protein; Panel B: donor-stratified TME immune signatures).
* **Offline Unit Tests ([`tests/unit/test_safety_immunology.py`](tests/unit/test_safety_immunology.py)):** Verifies intracellular marker rejection, `CD24` restriction, missing protein/unsampled tissue reporting, `GSE184031` `tme_only_mode`, evidence-tier separation, and end-to-end CSV/provenance/PNG export.

---

## Phase 8: Integrated Reproducible Scientific Reporting

Phase 8 extends [`src/generate_report.py`](src/generate_report.py) while keeping legacy sequence QC reporting (`results/reports/qc_report.md`) 100% backward-compatible:

* **Integrated Report Generator (`generate_integrated_research_report`, `--mode integrated`):**
  * Aggregates verified Phase 1–7 tables, JSON matrices, provenance logs, and Figures 4–9 into [`results/reports/genoqc_cart_research_report.md`](results/reports/genoqc_cart_research_report.md) across 8 standardized sections (Scope/Governance/Manifest Audit, Normal B-Cell Development Atlas, Disease Profiles, 10-Dimension Target Discovery, Single-Cell Co-Expression, Antigen Escape & Transcript Integrity, Normal Tissue Safety/TME/Engineering Context, and Consolidated Evidence Gaps & Reproducibility Appendix).
  * **Strict vs. Exploratory Mode:** Fails fast (`FileNotFoundError`) when `strict=True` and required phase tables are absent; when `--non-strict` (`strict=False`) is passed, explicitly labels missing sections `"artifact_not_yet_generated"` without fabricating metrics.
* **Offline Unit Tests ([`tests/unit/test_integrated_report.py`](tests/unit/test_integrated_report.py)):** Verifies legacy `qc_report.md` compatibility, strict/non-strict missing-artifact handling, and end-to-end 8-section Markdown + provenance generation from synthetic Phase 1–7 outputs.

---

## End-to-End 8-Phase Architecture, CLI Reference & Reproducibility Guide

| Phase | Module / Config | Primary Purpose | Key Outputs |
| :--- | :--- | :--- | :--- |
| **1** | [`config/*.yaml`](config/), [`src/panels.py`](src/panels.py), [`src/provenance.py`](src/provenance.py), [`src/fetch_ncbi_data.py`](src/fetch_ncbi_data.py) | Declarative *Homo sapiens* (`9606`) panels, 12-stage DAG, 14-field dataset manifest, RefSeq acquisition | `data/raw/*`, `data/raw/ncbi_metadata.csv` |
| **2** | [`src/development_atlas.py`](src/development_atlas.py) | 12-stage donor-aware, tissue-stratified normal B-cell development profiler | `bcell_development_atlas_summary.csv`, `04_bcell_development_atlas.png` |
| **3** | [`src/disease_analysis.py`](src/disease_analysis.py) | Stratified `LBCL`, `MCL`, and `R/R B-ALL` (B-cell precursor ALL) analyzers | `disease_expression_summary.csv`, `05_disease_target_profiles.png` |
| **4** | [`src/target_discovery.py`](src/target_discovery.py) | 10-dimension non-composite CAR-T surface target evaluation matrix | `target_discovery_evidence_matrix.csv`/`.json`, `06_target_discovery_matrix.png` |
| **5** | [`src/coexpression.py`](src/coexpression.py) | Donor-aware single-cell pairwise & multi-target co-expression analysis | `coexpression_summary.csv`, `07_target_coexpression_combinations.png` |
| **6** | [`src/antigen_escape.py`](src/antigen_escape.py) | Transcript ORF integrity (`genoqc.py`), AlphaMissense/AlphaGenome AVI variant impact, & relapse shifts | `antigen_escape_transcript_qc.csv`, `antigen_escape_treatment_shifts.csv`, `antigen_escape_variant_impact_summary.csv`, `08_antigen_escape_analysis.png` |
| **7** | [`src/safety_immunology.py`](src/safety_immunology.py) | GTEx/HPA/UniProt normal tissue safety, TME signatures & CAR-T engineering context | `safety_normal_tissue_profile.csv`, `immunology_tme_cart_context.csv`, `09_safety_and_tme_context.png` |
| **8** | [`src/generate_report.py`](src/generate_report.py) | Legacy sequence QC (`--mode sequence_qc`) & integrated 8-section report (`--mode integrated`) | `results/reports/qc_report.md`, `results/reports/genoqc_cart_research_report.md` |

```bash
# Verify all 63 deterministic offline unit tests across Phases 1-8
conda run -n bioinfo python -m unittest discover -s tests -v

# Generate legacy sequence QC report (default)
conda run -n bioinfo python src/generate_report.py --mode sequence_qc

# Generate integrated 8-section CAR-T research report (strict mode, or add --non-strict)
conda run -n bioinfo python src/generate_report.py --mode integrated
```

---

## 6. Results

### Per-Sequence Quality Control Metrics
| Target | Gene Symbol | Accession | Type | Length (bp) | GC (%) | AT (%) | N (%) | Valid (%) | 5' UTR / 3' UTR (bp) | Protein (`NP_`) Match |
| :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| **CD19** | `CD19` | `NM_001770.6` | mRNA | 1,918 | 59.54% | 40.46% | 0.00% | 100.00% | 30 / 217 | `NP_001761.3` (`EXACT_MATCH`) |
| **CD20** | `MS4A1` | `NM_152866.3` | mRNA | 3,556 | 37.80% | 62.20% | 0.00% | 100.00% | 378 / 2,284 | `NP_690605.1` (`EXACT_MATCH`) |
| **CD22** | `CD22` | `NM_001771.4` | mRNA | 3,274 | 55.13% | 44.87% | 0.00% | 100.00% | 66 / 664 | `NP_001762.2` (`EXACT_MATCH`) |
| **CD19** | `CD19` | `NM_001770.6_CDS` | CDS | 1,671 | 60.98% | 39.02% | 0.00% | 100.00% | — | `NP_001761.3` (556 aa, valid ORF) |
| **CD20** | `MS4A1` | `NM_152866.3_CDS` | CDS | 894 | 42.06% | 57.94% | 0.00% | 100.00% | — | `NP_690605.1` (297 aa, valid ORF) |
| **CD22** | `CD22` | `NM_001771.4_CDS` | CDS | 2,544 | 54.52% | 45.48% | 0.00% | 100.00% | — | `NP_001762.2` (847 aa, valid ORF) |

### Group-Level Summary Statistics
| Sequence Type | Total Sequences | Total Bases (bp) | Min Length (bp) | Max Length (bp) | Mean Length (bp) | Median Length (bp) | Mean GC (%) | Mean AT (%) | Mean N (%) | Mean Valid (%) | Secondary N50 (bp) | Secondary L50 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **mRNA** | 3 | 8,748 | 1,918 | 3,556 | 2,916.00 | 3,274.00 | 50.82% | 49.18% | 0.00% | 100.00% | 3,274 | 2 |
| **CDS** | 3 | 5,109 | 894 | 2,544 | 1,703.00 | 1,671.00 | 52.52% | 47.48% | 0.00% | 100.00% | 1,671 | 2 |

---

## 7. Outputs & Figures

1. **Detailed Sequence QC CSV:** [`data/processed/genoqc_sequence_metrics.csv`](data/processed/genoqc_sequence_metrics.csv)
2. **Summary Statistics CSV:** [`results/tables/genoqc_summary_statistics.csv`](results/tables/genoqc_summary_statistics.csv)
3. **Scientific QC Report:** [`results/reports/qc_report.md`](results/reports/qc_report.md)
4. **Figures (300 DPI):**
   * [`results/figures/01_sequence_length_comparison.png`](results/figures/01_sequence_length_comparison.png)
   * [`results/figures/02_gc_percentage_comparison.png`](results/figures/02_gc_percentage_comparison.png)
   * [`results/figures/03_nucleotide_composition_qc.png`](results/figures/03_nucleotide_composition_qc.png)

---

## 8. Scientific Observations & Known Limitations

* **Reference Completeness vs. Experimental Quality:** All six RefSeq reference sequences have 100.00% valid `A, T, G, C` nucleotides and 0.00% ambiguous bases (`N` or IUPAC), reflecting reference sequence completeness rather than experimental sequencing quality.
* **ORF & Protein Consistency:** All three CDS records pass computational ORF checks (`ATG` start, divisible by 3, valid terminal stop, zero internal stops) and match their annotated NCBI RefSeq `NP_` proteins (`556 aa`, `297 aa`, and `847 aa`).
* **Transcript Architecture:** `MS4A1` has the longest mRNA (`3,556 bp`) and shortest CDS (`894 bp`), with `2,662 bp` (74.9%) in 5' (`378 bp`) and 3' (`2,284 bp`) UTRs. `CD19` (`1,918 bp` mRNA, `1,671 bp` CDS) has `247 bp` of UTRs, and `CD22` (`3,274 bp` mRNA, `2,544 bp` CDS) has `730 bp` of UTRs. Functional implications of UTR length or GC% differences (`59.54%`/`55.13%` vs. `37.80%` mRNA) require dedicated motif or experimental analysis.
* **Limitations:**
  * Evaluates only the single **MANE Select** transcript per gene; retrieved `NM_` record counts (`3`, `3`, `5`) reflect database entries and do not establish alternative protein coding or clinical antigen escape.
  * Computational validation does not replace experimental characterization of protein expression, glycosylation, or CAR-T epitope accessibility.

---

## 9. References

1. **NCBI Gene & RefSeq:** National Center for Biotechnology Information (NCBI). *Homo sapiens* `CD19` (Gene ID: 930), `MS4A1` (Gene ID: 931), and `CD22` (Gene ID: 933). https://www.ncbi.nlm.nih.gov/
2. **MANE Collaboration:** Morales, J. et al. (2022). A joint NCBI and EMBL-EBI transcript set for clinical genomics and reporting. *Nature*, 604(7905), 310–315.
3. **Biopython:** Cock, P. J. A. et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423.
