# CARTAtlas — CAR-T Target Discovery & Evidence Atlas

A reproducible, **100% dry-lab** *Homo sapiens* (`tax_id: 9606`) bioinformatics platform for the comparative, evidence-guided investigation of **primary CAR-T reference targets** and **conditional secondary CAR-T candidates** across large B-cell lymphoma (LBCL), mantle cell lymphoma (MCL), and relapsed/refractory B-cell acute lymphoblastic leukemia (R/R B-ALL).

CARTAtlas integrates canonical sequence quality control, bulk and single-cell expression analysis, normal B-cell developmental biology, available protein-level evidence, normal-tissue expression, clinical evidence, antigen-escape considerations, and in-silico variant-impact assessment. Its purpose is to provide a traceable evidence framework for comparing target candidates while preserving disease-specific eligibility, evidence gaps, and differences in clinical maturity.

**Primary reference targets:** `CD19`, `MS4A1` (CD20), and `CD22`.

**Conditional secondary CAR-T candidates:** `TNFRSF13C` (BAFF-R), `CD79B`, `ROR1`, and `CD37`.

Primary and conditional secondary candidates are part of the same discovery framework, but they are maintained as distinct evidence tiers. They are not assumed to have equivalent clinical validation, data availability, or evidence coverage.

> **Mandatory Scientific & Governance Disclaimers:**
>
> 1. **100% Dry-Lab Research Only:** CARTAtlas is strictly for dry-lab computational research and educational use only. It is **not** a clinical decision-support system and does not provide treatment recommendations.
> 2. **RNA != Surface Protein:** Single-cell RNA detection (`raw_counts > 0`) or bulk RNA abundance does **not** prove cell-surface protein density, epitope accessibility, or dual-target CAR superiority. Paired RNA and CITE-seq ADT comparisons are performed only in matched-cell cohorts (`Jardine 2021` fetal BM and `GSE153358` B-ALL).
> 3. **In Silico Variant Impact != Escape Proof:** Computational ORF truncations, `AlphaMissense` probabilities (`AlphaMissense_v1_AFDB_v4`), and `AlphaGenome AVI` scores reflect theoretically enumerated variants (`predicted_structural_or_regulatory_impact`), not patient tumour variants or experimentally proven escape (`experimentally_demonstrated_antigen_escape`).
> 4. **Evidence Eligibility != Clinical Validation:** Passing a clinical-evidence or dataset-eligibility gate means that a candidate may undergo further computational evaluation. It does not establish clinical efficacy, surface accessibility, safety, or equivalence to an approved primary CAR-T target.
> 5. **Missing Evidence Remains Missing:** Unavailable protein measurements, unsampled developmental stages, insufficient clinical evidence, and unresolved data-eligibility questions are explicitly retained as evidence gaps. Missing measurements are never interpreted as negative results or proof of safety.

---

## 1. Project Scope & Target Architecture

### 1.1 Organism, genome build, and disease scope

- **Organism:** *Homo sapiens* (`tax_id: 9606`).
- **Genome build:** `GRCh38` / `hg38`.
- **Disease scope** ([`config/disease_panels.yaml`](config/disease_panels.yaml)):
  - `LBCL` / `DLBCL`
  - `MCL`
  - `R/R B-ALL`

### 1.2 Target tiers

| Tier | Targets | Role in CARTAtlas | Current implementation |
| :--- | :--- | :--- | :--- |
| **Primary reference targets** | `CD19`, `MS4A1` / CD20, `CD22` | Canonical CAR-T reference antigens used for sequence QC and the core disease, developmental, and target-evidence analyses. | Strictly registered in [`config/target_panels.yaml`](config/target_panels.yaml). Canonical sequence validation and the 10-dimension `target_discovery` framework currently accept this three-target panel. |
| **Conditional secondary candidates** | `TNFRSF13C` / BAFF-R, `CD79B`, `ROR1`, `CD37` | Additional CAR-T target candidates investigated where disease-specific clinical evidence and public expression-data adequacy justify further review. | Screened through Stage 2 clinical evidence and Stage 3 disease-by-target eligibility. Eligible disease-target pairs receive separate Stage 4 expression analyses. They are not yet integrated into the same complete 10-dimension `target_discovery` matrix as the primary targets. |
| **B-cell developmental/context markers** | Markers defined in [`config/bcell_atlas_markers.yaml`](config/bcell_atlas_markers.yaml) | Describe normal B-cell maturation states and provide biological context for interpreting target distribution and potential on-target liabilities. | Used as biological annotation and context markers. They are not automatically classified as CAR-T target candidates. |

### 1.3 Primary reference target panel

The primary target panel is defined in [`config/target_panels.yaml`](config/target_panels.yaml):

- `CD19` — NCBI Gene ID `930`, UniProt `P15391`, RefSeq `NM_001770.6` / `NP_001761.3`.
- `MS4A1` / CD20 — NCBI Gene ID `931`, UniProt `P11836`, RefSeq `NM_152866.3` / `NP_690605.1`.
- `CD22` — NCBI Gene ID `933`, UniProt `P20273`, RefSeq `NM_001771.4` / `NP_001762.2`.

Fail-fast primary validation in `src/panels.py` and `src/validation.py` maintains strict containment of the three primary targets in canonical sequence-QC and primary target outputs. Non-primary or intracellular markers cannot silently enter the primary target panel.

### 1.4 Conditional secondary-candidate layer

The conditional secondary candidates are:

- `TNFRSF13C` / BAFF-R
- `CD79B`
- `ROR1`
- `CD37`

Their evaluation is disease-specific and evidence-gated. The presence of a candidate in the secondary panel does not mean that it is eligible for every disease.

The current workflow is:

1. **Stage 2 — Clinical evidence screening:** ClinicalTrials.gov records and literature evidence are screened and documented in [`docs/release/stage2_clinical_evidence_table.csv`](docs/release/stage2_clinical_evidence_table.csv).
2. **Stage 3 — Disease-specific eligibility:** Clinical evidence and expression-data adequacy are assessed for each disease-target pair in [`docs/release/stage3_target_data_eligibility.csv`](docs/release/stage3_target_data_eligibility.csv).
3. **Stage 4 — Gated expression analysis:** Expression summaries are generated only for pairs admitted to `ELIGIBLE_FOR_EXPRESSION_REVIEW`. Failed or pending pairs remain documented in the eligibility table and are not silently promoted.

Examples of current eligibility restrictions include:

- R/R B-ALL `CD79B` and `CD37` do not pass the clinical-evidence gate.
- R/R B-ALL `ROR1` does not pass the expression-adequacy gate because RNA detection is very low in the evaluated cohorts.
- MCL `CD37` remains pending clinical subgroup verification.
- LBCL `ROR1` passes the eligibility process with an explicit low-expression caveat.

The Stage 3 eligibility table is the source of truth for individual disease-target decisions. These decisions can change as clinical evidence and suitable public datasets become available.

**Important implementation boundary:** The current secondary layer is a gated clinical-evidence and expression-analysis workflow. It is not yet a fully integrated, 10-dimension evidence evaluation equivalent to the primary-target framework.

### 1.5 Two complementary target-analysis tracks

**Primary reference track**

- Canonical NCBI RefSeq MANE Select sequence QC.
- Disease-specific bulk and single-cell expression.
- Donor-level RNA detection and expression distribution.
- Tumour heterogeneity and co-detection analyses.
- Normal B-cell developmental reference.
- Available CITE-seq ADT and protein-level evidence.
- Normal-tissue expression and safety context.
- Antigen-escape considerations and in-silico variant-impact analyses.
- Non-composite, 10-dimension target-evidence framework.

**Conditional secondary-candidate track**

- Clinical evidence and trial-status screening.
- Disease-specific clinical/data eligibility assessment.
- Gated expression summaries for eligible disease-target pairs.
- Explicit reporting of withheld, pending, insufficient, and low-expression cases.

The two tracks contribute to the same CAR-T target discovery question, while preserving their different implementation status and evidence depth.

### 1.6 Ten evidence dimensions

The primary `src/target_discovery.py` framework defines ten independent evidence dimensions:

1. Disease-specific RNA expression.
2. Normal B-cell developmental expression.
3. Single-cell distribution.
4. Tumour heterogeneity.
5. Protein-level evidence.
6. Normal-tissue expression.
7. Disease-subtype relevance.
8. Existing CAR-T evidence.
9. Antigen-escape considerations.
10. Safety limitations.

No composite target score, weighted score, or clinical-priority ranking is calculated.

The current validator and default target enumeration in `src/target_discovery.py` restrict this complete framework to `CD19`, `MS4A1`, and `CD22`. Conditional secondary candidates are not yet routed through the same complete evidence matrix.

---

## 2. Installation & Runtime Environment

### 2.1 Clone repository and install dependencies

```bash
git clone https://github.com/DarkGlass97/CARTAtlas.git
cd CARTAtlas

# Create the Conda environment
conda env create -f environment.yml

# Alternatively, install pinned dependencies into Python 3.11
pip install -r requirements.txt
```

### 2.2 Tested Python package versions

The pinned environment in `requirements.txt` includes:

`biopython==1.88`, `pandas==2.3.3`, `numpy==2.4.6`, `scipy==1.17.1`, `matplotlib==3.11.2`, `python-dotenv==1.2.4`, `pyyaml==6.0.3`, `anndata==0.12.19`, `scanpy==1.11.5`, `statsmodels==0.15.0`, `pydeseq2==0.5.4`, `requests==2.34.2`, and `alphagenome==2.1.0`.

### 2.3 R / `limma` environment note

Native `Rscript` / Bioconductor `limma` is **not** installed in the local runtime. `src/statistics.py` executes a pure-Python implementation of Smyth (2004) empirical Bayes moderated *t*-testing (`smyth_ebayes_moderated_t`) and explicitly labels results:

`python_smyth2004_ebayes_unbenchmarked_against_r_limma`

The implementation has not been benchmarked against native R/Bioconductor `limma`.

### 2.4 Optional credentials

Copy `.env.example` to `.env` for:

- `NCBI_EMAIL`
- Optional `NCBI_API_KEY`
- Optional `ALPHAGENOME_API_KEY` (`ALPHA_GENOME_API_KEY` alias is also supported)

Standard CI and offline tests require **zero API keys**.

---

## 3. Data Acquisition & Reproducible Preprocessing

### 3.1 Reference sequence acquisition

- [`src/fetch_ncbi_data.py`](src/fetch_ncbi_data.py) — Downloads canonical NCBI RefSeq MANE Select `mRNA` and `CDS` FASTAs for the three primary targets: `CD19`, `MS4A1`, and `CD22`.

### 3.2 Public cohort acquisition

- [`src/data_acquisition/geo_downloader.py`](src/data_acquisition/geo_downloader.py) — Downloads GEO series matrices/count archives and enforces SHA-256 verification against [`config/dataset_manifest.yaml`](config/dataset_manifest.yaml).

### 3.3 Normal-tissue and protein reference data

- [`src/data_acquisition/hpa_fetcher.py`](src/data_acquisition/hpa_fetcher.py) — Queries Human Protein Atlas v26.0 XML IHC endpoints (`tissue`, `cell_type`, `antibody_reliability`, `HPA_v26`) into `data/raw/reference/hpa_v26_three_targets_protein.csv`.

### 3.4 In-silico variant reference data

- [`src/data_acquisition/variant_fetcher.py`](src/data_acquisition/variant_fetcher.py) — Downloads raw EBI AlphaFold DB AlphaMissense CSVs (`32,300` rows for `CD19`, `MS4A1`, and `CD22`) and optionally scores `9,000` AlphaGenome Atlas AVI SNVs.

These sequence and variant reference workflows currently concern the three primary targets; they should not be interpreted as equivalent sequence/variant audits of all conditional secondary candidates.

### 3.5 Reproducible preprocessing and data contracts

- [`src/preprocessing/`](src/preprocessing/) — Contains `scrna_adapters.py`, `microarray_adapter.py`, and `stage4_complementary_adapters.py`.

The preprocessing pipeline reconstructs sparse source-parity `.h5ad` objects while preserving:

- Unmodified `layers["raw_counts"]` separately from normalized expression (`X`).
- Sample, donor, patient, timepoint, and sorting-fraction metadata where available.
- CITE-seq ADT channels in `obsm` for the relevant matched-cell datasets (`Jardine 2021` and `GSE153358`).
- Explicit dataset metadata and 10-field `validate_data_contract()` checks.

See [`docs/data/PROCESSING_WORKFLOW.md`](docs/data/PROCESSING_WORKFLOW.md) for the processing and data-contract details.

Large raw archives and `.h5ad` files are excluded from Git via `.gitignore`.

---

## 4. Quality Control

### 4.1 Sequence QC

Implemented in `src/genoqc.py` and `src/validation.py` for the three primary reference targets.

Sequence validation checks:

- Valid `A/T/G/C` sequence completeness.
- Unambiguous 5'/3' UTR and CDS coordinates embedded within the corresponding `mRNA`.
- `ATG` start codons.
- CDS length divisible by three.
- Terminal stop codons.
- Absence of internal stop codons.
- Exact translated-protein match (`EXACT_MATCH`) against RefSeq `NP_` reference sequences.

**Scope boundary:** Canonical RefSeq MANE Select sequence QC is currently implemented for `CD19`, `MS4A1`, and `CD22`. The conditional secondary layer is not a seven-target sequence-QC panel.

### 4.2 Table, Markdown, and provenance validation

`src/validation.py` programmatically checks:

- CSV rectangularity.
- Percentages in `[0, 100]`.
- `delta_pct` in `[-100, 100]`.
- Fractions, p-values, and FDR values in `[0, 1]`.
- Distinct `NaN` representation for `not_sampled_in_dataset`, `not_measured`, `tissue_not_sampled`, and `missing_protein_evidence`.
- Strict three-target primary containment.
- Markdown table column parity.
- Portable relative provenance paths.

The validation framework is intended to prevent missing measurements and unsupported inferences from being represented as measured biological results.

---

## 5. Statistical Methodology

### 5.1 MCL microarray — `GSE32018`

Agilent bulk microarray data, with `n=24` MCL samples and `n=13` normal controls.

- Duplicate `GPL6480` probes are collapsed using **median** aggregation.
- Contrasts are evaluated strictly on the `log2_ratio_normalized` scale:

  `mean(log2_ratio_MCL) - mean(log2_ratio_Control)`

- Statistical testing uses the pure-Python Smyth empirical Bayes implementation:

  `python_smyth2004_ebayes_unbenchmarked_against_r_limma`

- Separate lymph-node (`n=7`) and reactive-tonsil (`n=6`) sensitivity contrasts are retained.

The Python implementation is explicitly not benchmarked against native R `limma`.

### 5.2 R/R B-ALL paired longitudinal analysis — `GSE130116`

Single-cell RNA-seq from matched diagnosis/relapse patients.

- Raw counts are summed across all cells per `(patient_id, timepoint)`.
- The paired analysis includes all `n=7` matched patients (`ETV001–ETV005`, `PH001–PH002`).
- The model is analyzed using paired PyDESeq2 (`0.5.4`) Wald testing:

  `~ patient_id + timepoint`

- Donor-level RNA detection sensitivity includes `raw_counts > 0`, `> 1`, `> 4`, and UMI-depth bins.
- Cell-level pseudoreplication is avoided.

The `1:5` `CD19+` / `CD19-CD45+` post-chemotherapy sorting mixture remains an important interpretation caveat.

### 5.3 LBCL — `GSE182434`

Single-cell RNA-seq with `n=3` ABC and `n=1` GCB DLBCL donors.

- Descriptive donor-level metrics are reported.
- GCB `n=1` precludes robust subtype inference.
- `CD19+/CD20+` FACS-enrichment bias is explicitly considered.
- Results are cross-checked against unsorted nodal `DLBCL1–3` and `rLN1–3` from `ROIDER_2020_HEIDATA` (`CC BY 4.0`).

### 5.4 MCL single-cell complement — `GSE303064`

- `11` patients and `20` samples.
- `125,203` cells.
- `4` matched primary/relapse pairs.
- Equal-weight patient-level whole-sample summaries are used (`Primary n=8`, `Relapse n=7`).

Author cell-type annotations are absent in the public GEO HDF5 bundle and are never fabricated. Analyses using this cohort must retain the unsorted whole-sample limitation; whole-sample RNA detection is not equivalent to malignant B-cell-specific expression.

### 5.5 Conditional secondary-candidate expression analysis

The separate Stage 4 secondary-target workflow reads the Stage 3 disease-specific eligibility table and evaluates only pairs admitted to `ELIGIBLE_FOR_EXPRESSION_REVIEW`.

- LBCL: eligible candidates are evaluated using the relevant malignant B-cell and complementary unsorted cohorts, with sorting limitations retained.
- MCL: bulk microarray evidence from `GSE32018` is combined with the available `GSE303064` whole-sample single-cell complement. The absence of author cell-type labels is retained as a caveat.
- R/R B-ALL: only eligible secondary candidates are evaluated; diagnosis/relapse and cohort-specific limitations are preserved.

The output is a gated expression summary, not a complete 10-dimension evidence matrix. The clinical/data eligibility decisions remain visible in the Stage 3 table.

### 5.6 Multiple-testing control

Benjamini–Hochberg FDR (`fdr_bh`) is applied strictly within predefined three-target testing families:

`CD19`, `MS4A1`, and `CD22`.

These primary-target testing families should not be interpreted as seven-target multiple-testing families.

---

## 6. CLI Analysis & Validation Commands

```bash
# Deterministic offline test suite (136+ tests)
# Zero API keys or external downloads required; runs in CI
MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v

# Phase 1: Primary 3-target reference sequence QC
python src/genoqc.py --panel primary

# Phase 4: Statistical engine
# Reconstructed GSE32018 + GSE130116 paired DESeq2 + GSE182434
python -m src.statistics

# Phase 5: Single-cell RNA detection and co-detection sensitivity
# Uses reconstructed H5AD files (--run-phase5-validation required)
python src/coexpression.py --run-phase5-validation

# Phase 6: B-cell development and normal-tissue safety
# Jardine RNA+ADT, King stratified RNA, HPA v26.0
python -c "from src.development_atlas import generate_phase6_bcell_development_outputs; generate_phase6_bcell_development_outputs(generate_figure=False)"
python -c "from src.safety_immunology import generate_phase6_safety_outputs; generate_phase6_safety_outputs()"

# Phase 7: Canonical MANE Select QC, 82,593 audit,
# and per-variant AlphaMissense/AVI summaries
python -c "from src.antigen_escape import generate_phase7_outputs; generate_phase7_outputs()"

# Stage 4: Complementary cohort and gated secondary-layer analyses
python -c "from src.stage4_complementary_analysis import run_all_stage4_complementary_analyses; run_all_stage4_complementary_analyses()"

# Optional: Inspect the primary 10-dimension target-discovery CLI
python src/target_discovery.py --help

# Phase 8 + Stage 4 figures (300 DPI PNG only),
# integrated report, and deterministic validation
MPLCONFIGDIR=/tmp/mpl python -c "from src.visualize import generate_phase8_figures, generate_stage4_complementary_figures; generate_phase8_figures(); generate_stage4_complementary_figures()"

python src/generate_report.py --mode three_target_v2

python -c "from src.validation import run_phase8_full_validation; print(run_phase8_full_validation())"
```

The `target_discovery.py` command exposes the primary-target evidence-matrix interface. Its current validator restricts the complete 10-dimension matrix to the three primary targets.

---

## 7. Dataset Provenance

### Data overview

Verified summary counts reconciled in [`docs/release/COUNT_RECONCILIATION.md`](docs/release/COUNT_RECONCILIATION.md):

| Item | Verified value | Source |
| :--- | :--- | :--- |
| Independent primary single cells | `31,426` (`28,073` B-ALL B-lineage + `3,353` DLBCL malignant B) | [`docs/release/COUNT_RECONCILIATION.md`](docs/release/COUNT_RECONCILIATION.md) |
| Independent primary donors/samples | `52` (`4` LBCL, `11` B-ALL and bone marrow, `37` MCL bulk) | [`docs/release/COUNT_RECONCILIATION.md`](docs/release/COUNT_RECONCILIATION.md) |
| All active single-cell tables, including overlap | `280,874` | [`docs/release/COUNT_RECONCILIATION.md`](docs/release/COUNT_RECONCILIATION.md) |
| Shared `GSE153358` and `GSE130116` cells | `25,042` (`ETV003`, `PH002`) | [`docs/release/COUNT_RECONCILIATION.md`](docs/release/COUNT_RECONCILIATION.md) |
| Phase 4 paired analysis | `18,881` cells, `7` matched patients | [`docs/release/COUNT_RECONCILIATION.md`](docs/release/COUNT_RECONCILIATION.md) |
| Normal atlas | `Jardine` `3,507`, `King` `25,728`; use `results/phase9c_normal_bcell_atlas/` as the zero-loss reference | [`docs/release/COUNT_RECONCILIATION.md`](docs/release/COUNT_RECONCILIATION.md) |
| Phase 6 dropped cells | `Jardine` `2,489`, `King` `788` (`unknown_stage_policy="exclude"`; retained: `1,018` Jardine, `24,940` King) | [`docs/release/COUNT_RECONCILIATION.md`](docs/release/COUNT_RECONCILIATION.md) |
| Sequences & variants | `3` MANE Select mRNA/CDS pairs; `32,300` AlphaMissense and `9,000` AlphaGenome theoretical variants | [`docs/release/COUNT_RECONCILIATION.md`](docs/release/COUNT_RECONCILIATION.md) |

The dataset manifest is maintained in [`config/dataset_manifest.yaml`](config/dataset_manifest.yaml).

The manifest records cohort provenance and intended use. Disease-specific secondary-target eligibility is maintained separately in [`docs/release/stage3_target_data_eligibility.csv`](docs/release/stage3_target_data_eligibility.csv), which records clinical evidence, expression-data availability, caveats, and the combined Stage 3 decision for each disease-target pair.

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
| `GSE184031` | MCL scRNA-seq TME cohort | `excluded` (`tme_only_mode`) | `4` Stage IV MCL patients (`5,849` cells) | **`CD19`-depleted PBMCs**; blocked from B-cell target quantification |
| `JARDINE_2021` / `KING_2021` | Normal Fetal BM (`5th LMP mo`) & Pediatric Tonsil (`3–9 yr`) | `reference_only` | `Jardine`: `8,978` total / `3,507` B-lineage (RNA + ADT); `King`: `25,728` tonsil B cells (`7` donors, RNA only) | Zero-loss atlas in `results/phase9c_normal_bcell_atlas/`; Phase 6 canonical projection omits `2,489` Jardine and `788` King cells (`unknown_stage_policy="exclude"`); `King` `Total` vs `MBC_enriched` stratified |
| `GTEX_V10` / `HPA_V26` | GTEx v10 RNA & live HPA v26.0 XML IHC | `reference_only` | `293` live cell-type/tissue `HPA_v26` records (`53` tissues) | RNA & IHC kept separate; missing protein compartments never imply safety |
| `ALPHAMISSENSE` / `ALPHAGENOME` | EBI AFDB v4 & DeepMind AlphaGenome Atlas (`sdk==2.1.0`) | `reference_only` | `32,300` AM substitutions (`82,593` legacy audit) + `9,000` AVI SNVs | Theoretically enumerated (`is_observed_human_or_tumor_variant=False`) |

---

## 8. Limitations

1. **Modality-Specific Surface Protein Coverage:** Matched CITE-seq ADT measurements exist only in `Jardine 2021` (fetal BM, `donor_id='pooled'`) and complementary B-ALL cohort `GSE153358`. `GSE182434`, `GSE130116`, `GSE303064`, `GSE132509`, `ROIDER_2020_HEIDATA`, and `King 2021` are RNA-only (`not_measured_in_dataset` preserved without imputation).

2. **Unsampled Developmental Stages & Small Strata:** `CELLXGENE_BONEMARROWMAP` is explicitly excluded. Active references (`Jardine 2021` + `King 2021` + `GSE182434` T2) leave `Pre-BI`, `Large Pre-BII`, `Small Pre-BII`, and `Transitional B` unsampled (`not_sampled_in_dataset`). Single/pooled donor strata (`Jardine_2021`, `King_2021` ages 5 & 9, `GSE182434` GCB & T2, `GSE153697` `n=1`) are descriptive only.

3. **Sorting, Annotation & Platform Heterogeneity:** `GSE182434` reflects `CD19+/CD20+` FACS enrichment; `GSE130116`/`GSE153358` mix `CD19+` and `CD19-CD45+` (`1:5`); `GSE303064` lacks author cell-type annotations (unsorted whole-sample detection only; FASTQs controlled on SND); `GSE32018` microarray ratios cannot share numeric scales with scRNA-seq. Native `Rscript`/`limma` is absent.

4. **Theoretical In-Silico Variant Scope:** AlphaMissense (`32,300`) and AlphaGenome AVI (`9,000` SNVs) are theoretical saturation models, not sequenced clinical relapse mutations.

5. **Different Evidence Depth Across Target Tiers:** The current 10-dimension `target_discovery` evaluator and strict target validator cover `CD19`, `MS4A1`, and `CD22`. Conditional secondary candidates are screened through clinical evidence and disease-specific dataset eligibility, then receive gated Stage 4 expression summaries. They do not yet have an equivalent, fully integrated 10-dimension evidence record across normal B-cell development, protein-level support, normal-tissue safety, antigen escape, and clinical evidence. Comparisons between target tiers must preserve this difference in evidence coverage.

6. **Secondary Expression Data Are Not Uniform Across Diseases:** The availability of suitable cohorts, cell-type annotations, and clinical evidence differs between LBCL, MCL, and R/R B-ALL. In particular, unsorted whole-sample MCL data cannot establish malignant B-cell-specific expression without reliable author annotations or independently validated cell classification. Stage 3 eligibility and Stage 4 caveats must therefore accompany secondary-candidate comparisons.

7. **No Clinical Prioritization:** CARTAtlas does not calculate a composite target score or rank candidates as clinically superior. Evidence dimensions are reported separately because missing modalities, differing cohort designs, and distinct clinical maturity cannot be reduced to a defensible universal score.

---

## 9. Output Catalog

### 9.1 Primary reference-target outputs

- **Primary 3-Target Scientific Report:** [`results/reports/cartatlas_three_target_scientific_report.md`](results/reports/cartatlas_three_target_scientific_report.md) and its `_provenance.json`.
- **Sequence QC:** `data/processed/genoqc_sequence_metrics.csv` and `results/tables/genoqc_summary_statistics.csv`.
- **Primary disease, co-expression, developmental, safety, and variant-impact tables:** `results/tables/phase4_*.csv` through `phase7_*.csv`.
- **Primary 10-Dimension Evidence Matrix (on-demand CLI output):** Running `src/target_discovery.py` can generate on-demand (not pre-bundled in the release `results/` directory):
  - `results/tables/target_discovery_evidence_matrix.csv`
  - `results/tables/target_discovery_evidence_matrix.json`
  - `results/tables/target_discovery_provenance.json`
  - Optional figure: `results/figures/06_target_discovery_matrix.png`

  This matrix currently evaluates the three primary reference targets only. It should not be interpreted as a completed seven-target evidence matrix.

### 9.2 Conditional secondary-candidate outputs

- **Stage 2 Clinical Evidence:** [`docs/release/stage2_clinical_evidence_table.csv`](docs/release/stage2_clinical_evidence_table.csv).
- **Stage 3 Disease-Specific Eligibility:** [`docs/release/stage3_target_data_eligibility.csv`](docs/release/stage3_target_data_eligibility.csv).
- **Stage 4 Eligible-Pair Expression Summary:** `results/tables/stage4_secondary_targets_eligible_summary.csv`.
- **Stage 4 Secondary-Candidate Figure:** `results/figures/stage4_02_secondary_targets_eligible_layer.png`.

These outputs represent the conditional, disease-specific evidence and expression layer. They are separate from the primary 10-dimension evidence matrix.

### 9.3 Complementary cohorts and figures

- **Complementary Cohort Outputs:** `results/tables/stage4_*.csv`.
- **Complementary Provenance:** `results/tables/stage4_complementary_provenance.json`.
- **Validated Figures:** 10 retained 300 DPI `.png` files and 0 `.pdf` files:
  - `phase8_01_`–`phase8_03_` (sequence QC)
  - `phase8_04_bcell_development_atlas.png` (renders Phase 6 canonical 12-stage subset: `1,018` Jardine, `24,940` King, `20` Tonsil `T2`; drops `2,489` Jardine and `788` King cells under `unknown_stage_policy="exclude"`; zero-loss atlas in `results/phase9c_normal_bcell_atlas/`)
  - `phase8_05_disease_target_profiles.png`, `phase8_07_target_coexpression_combinations.png`, `phase8_08_transcript_integrity_and_relapse_shifts.png`, `phase8_09_normal_tissue_safety.png`
  - `stage4_01_complementary_primary_cohorts.png`
  - `stage4_02_secondary_targets_eligible_layer.png`

  Figure retention is tracked in [`docs/release/final_retained_figures.csv`](docs/release/final_retained_figures.csv) and [`docs/release/figure_to_data_traceability.csv`](docs/release/figure_to_data_traceability.csv).

### 9.4 Release and provenance documentation

- [`docs/release/RELEASE_READINESS.md`](docs/release/RELEASE_READINESS.md)
- [`docs/release/FIGURE_AUDIT.md`](docs/release/FIGURE_AUDIT.md)
- [`docs/release/COUNT_RECONCILIATION.md`](docs/release/COUNT_RECONCILIATION.md)
- [`docs/release/COUNT_FIX_REPORT.md`](docs/release/COUNT_FIX_REPORT.md)
- [`docs/release/PROJECT_SUMMARY.md`](docs/release/PROJECT_SUMMARY.md)
- [`docs/release/STAGE_5C_FINAL_STORAGE_AUDIT.md`](docs/release/STAGE_5C_FINAL_STORAGE_AUDIT.md)
- [`docs/release/STAGE_5B_STORAGE_AND_FIGURE_CORRECTION_REPORT.md`](docs/release/STAGE_5B_STORAGE_AND_FIGURE_CORRECTION_REPORT.md)
- [`docs/release/STAGE_5_REPOSITORY_CLEANUP_REPORT.md`](docs/release/STAGE_5_REPOSITORY_CLEANUP_REPORT.md)
- [`docs/release/STAGE_4_FINAL_ACCEPTANCE_REVIEW.md`](docs/release/STAGE_4_FINAL_ACCEPTANCE_REVIEW.md)
- [`docs/LICENSING_AND_DATA_TERMS.md`](docs/LICENSING_AND_DATA_TERMS.md)
- [`docs/data/DATA_PROVENANCE.md`](docs/data/DATA_PROVENANCE.md)

### 9.5 Legacy deletion provenance

Cryptographic SHA-256 checksums and audit logs for the `25` deleted pre-Phase-4 outputs (`status=DELETED_STAGE_5B`) are preserved in [`archive/ARCHIVE_MANIFEST.md`](archive/ARCHIVE_MANIFEST.md) and [`archive/archive_manifest.csv`](archive/archive_manifest.csv).

---

## 10. Repository Directory Map

- `config/` — Target, disease, and dataset manifests (`target_panels.yaml`, `disease_panels.yaml`, `dataset_manifest.yaml`, `bcell_atlas_markers.yaml`, `normal_bcell_atlas_manifest.yaml`).
- `src/` — Analysis, preprocessing, QC, statistics, visualization, report generation, and validation modules.
- `tests/unit/` — Deterministic offline unit and integration tests (zero API keys or large external files required).
- `data/raw/` & `data/processed/` — Reference sequences, curated reference tables, and gitignored reconstructed `.h5ad` files.
- `results/tables/`, `results/figures/`, `results/reports/`, `results/phase9c_normal_bcell_atlas/` — Validated CSVs, provenance JSONs, `10` PNGs, zero-loss normal atlas, and scientific report.
- `docs/` — Provenance, processing workflow, QC specs, licensing/data terms, historical audits, and Stage 1–6 release reports.

---

## 11. Licensing, Citation & Scientific References

### 11.1 Data and code licensing

Source code is licensed under the MIT License ([`LICENSE`](LICENSE)).

See [`docs/LICENSING_AND_DATA_TERMS.md`](docs/LICENSING_AND_DATA_TERMS.md) for third-party dataset terms, including `CC BY 4.0`, `CC BY-SA 3.0`, GTEx Open Access, SND controlled FASTQ terms, and DeepMind AlphaGenome Research-Only Terms of Service.

### 11.2 How to cite

Please cite this repository using [`CITATION.cff`](CITATION.cff) (`DarkGlass97`, `CARTAtlas v1.0.0`, MIT License).

### 11.3 Key scientific references

1. Morales, J. et al. (2022). *Nature*, 604, 310–315 (MANE Select).
2. Steen, C. B. et al. (2021). *Cancer Cell*, 39(10), 1422–1437 (`GSE182434`).
3. Gomez-Abad, C. et al. (2011). *Blood*, 118(12), e69–e78 (`GSE32018`).
4. Witkowski, M. T. et al. (2020). *Cancer Cell*, 37(6), 867–882 (`GSE130116`, `GSE153358`).
5. Jardine, L. et al. (2021). *Nature*, 598, 327–331; King, H. W. et al. (2021). *Science Immunology*, 6(56).
6. Caron, M. et al. (2020). *Scientific Reports*, 10, 8115 (`GSE132509`); Rabilloud, T. et al. (2021). *Nature Communications*, 12, 1328 (`GSE153697`); Roider, T. et al. (2020). *Nature Cell Biology*, 22, 896–906 (`ROIDER_2020_HEIDATA`).
7. Smyth, G. K. (2004). *Statistical Applications in Genetics and Molecular Biology*, 3(1) (Empirical Bayes `limma`); Love, M. I. et al. (2014). *Genome Biology* (DESeq2 / PyDESeq2).
8. GTEx Consortium (`v10`); Human Protein Atlas (`v26.0`, Uhlén et al. 2015).
9. Cheng, J. et al. (2023). *Science*, 381 (AlphaMissense); Avsec, Ž. et al. (2026). *Nature*, 649, 1206–1218 (AlphaGenome).