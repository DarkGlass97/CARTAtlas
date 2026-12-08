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
├── .gitignore                      # Git ignore rules (.env, cache, IDE files)
├── environment.yml                 # Reproducible Conda environment (macOS)
├── README.md                       # Project documentation
├── data/
│   ├── raw/                        # Raw NCBI FASTA files and metadata CSV
│   └── processed/                  # Computed per-sequence QC metrics CSV
├── results/
│   ├── figures/                    # Publication-grade 300 DPI PNG charts
│   ├── reports/                    # Automated scientific Markdown QC report
│   └── tables/                     # Group-level summary statistics CSV
├── src/
│   ├── __init__.py
│   ├── fetch_ncbi_data.py          # NCBI Entrez acquisition, GeneID/MANE/CDS/UTR validation
│   ├── genoqc.py                   # Sequence QC metrics, ORF validation & summary statistics
│   ├── visualize.py                # 300 DPI Matplotlib figure generation
│   └── generate_report.py          # Scientific Markdown QC report builder
└── tests/
    └── test_genoqc.py              # Deterministic unit tests (14 tests)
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

### 3. Configure NCBI Entrez Credentials
Copy `.env.example` to `.env` and enter your email address (and optional NCBI API key):
```bash
cp .env.example .env
```
Example `.env`:
```env
NCBI_EMAIL=your_email@example.com
NCBI_API_KEY=your_optional_ncbi_api_key
```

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
All 14 unit tests are deterministic and do not require live NCBI access:
```bash
python -m unittest discover -s tests -v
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
