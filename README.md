# GenoQC — Gene and Transcript Sequence Quality Control for CAR-T Targets

A modular, reproducible Python bioinformatics pipeline for programmatic acquisition, validation, and nucleotide quality control (QC) of canonical human Chimeric Antigen Receptor T-cell (CAR-T) therapy target sequences (**CD19**, **CD20 / `MS4A1`**, and **CD22**).

---

## 1. Overview & CAR-T Biological Background

**GenoQC** automates the retrieval of curated **MANE Select** reference transcripts from NCBI RefSeq and performs deterministic nucleotide quality control on both full-length mRNA transcripts and extracted Coding Sequences (CDS) in *Homo sapiens* (NCBI Taxonomy ID: `9606`).

CAR-T cell immunotherapy engineers patient T-lymphocytes to recognize cell-surface antigens expressed on B-cell malignancies:

* **CD19 (`CD19`, Gene ID: `930`):** A single-pass Type I transmembrane glycoprotein expressed from early pro-B cells through mature B cells. It acts as a B-cell receptor (BCR) co-receptor and is the primary target of FDA-approved anti-CD19 CAR-T therapies. Alternative splicing and epitope loss can lead to CD19-negative relapse (*antigen escape*).
* **CD20 (`MS4A1`, Gene ID: `931`):** A four-pass (tetraspanin-like) transmembrane protein involved in B-cell activation and intracellular calcium ($Ca^{2+}$) signaling. Its official HGNC human gene symbol is **`MS4A1`**. It serves as a key alternative or dual-targeting antigen in CD19-relapsed disease.
* **CD22 (`CD22`, Gene ID: `933`):** A single-pass Type I transmembrane sialic acid-binding immunoglobulin-like lectin (Siglec) that negatively regulates BCR signaling. Its large extracellular domain offers distinct epitope positioning for monospecific and bispecific (CD19/CD22) CAR-T constructs.

---

## 2. Research Objectives & Technologies Used

### Research Objectives
1. Programmatically query NCBI Entrez (`nuccore`) to retrieve curated RefSeq (`NM_`) canonical **MANE Select** transcripts for human `CD19`, `MS4A1`, and `CD22` (excluding predicted `XM_` models).
2. Separate full-length mRNA transcripts (including 5' and 3' UTRs) from protein-coding sequences (CDS) using GenBank feature annotations.
3. Compute exact base counts (`A`, `T`, `G`, `C`, `U`, `N`, IUPAC ambiguous bases), unambiguous GC content (`GC%`), ambiguous base ratio (`N%`), valid nucleotide percentage, and CDS reading-frame checks (`ATG` start codon and length divisibility by 3).
4. Generate publication-grade visualizations (300 DPI) and a structured scientific Markdown QC report.

### Technologies Used
* **Language:** Python 3.11
* **Bioinformatics & Data:** Biopython (`Bio.Entrez`, `Bio.SeqIO`), Pandas, NumPy
* **Visualization:** Matplotlib
* **Configuration & Testing:** `python-dotenv`, `unittest`
* **Environment Management:** Conda / Miniforge (`environment.yml`)

---

## 3. Data Sources

All reference sequences were retrieved from **NCBI RefSeq** via the Entrez Programming Utilities (E-utilities API) on **`2026-12-07`**:

| Target Antigen | Official Gene Symbol | NCBI Gene ID | Organism | TaxID | RefSeq mRNA Accession | CDS Accession | Transcript Status | Total Curated `NM_` Isoforms | Download Date |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **CD19** | `CD19` | 930 | *Homo sapiens* | 9606 | `NM_001770.6` | `NM_001770.6_CDS` | MANE Select | 3 | 2026-12-07 |
| **CD20** | `MS4A1` | 931 | *Homo sapiens* | 9606 | `NM_152866.3` | `NM_152866.3_CDS` | MANE Select | 3 | 2026-12-07 |
| **CD22** | `CD22` | 933 | *Homo sapiens* | 9606 | `NM_001771.4` | `NM_001771.4_CDS` | MANE Select | 5 | 2026-12-07 |

---

## 4. Methodology & Project Directory Structure

### QC Methodology
* **Unambiguous GC%:** $\text{GC\%} = \frac{G + C}{A + T + G + C} \times 100$ (excludes `N` and IUPAC ambiguous symbols from the denominator).
* **Ambiguous Base (`N%`):** $\text{N\%} = \frac{N}{\text{Total Length}} \times 100$.
* **Valid Nucleotide%:** $\text{Valid Nucleotide\%} = \frac{A + T + G + C}{\text{Total Length}} \times 100$.
* **CDS Integrity Checks:** Verifies whether each CDS starts with `ATG` and has a nucleotide length divisible by `3`.
* **Secondary Descriptive Metrics (`N50` / `L50`):** Computed per sequence group for methodological completeness; not used as standalone quality indicators for small targeted transcript panels.

### Project Directory Structure
```text
GenoQC/
├── .env.example                    # Template for NCBI Entrez credentials
├── .gitignore                      # Git ignore rules (.env, cache, IDE files)
├── environment.yml                 # Conda environment specification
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
│   ├── fetch_ncbi_data.py          # NCBI Entrez acquisition & CDS extraction
│   ├── genoqc.py                   # Sequence QC metrics & summary statistics
│   ├── visualize.py                # 300 DPI Matplotlib figure generation
│   └── generate_report.py          # 14-section Markdown QC report builder
└── tests/
    └── test_genoqc.py              # Unit tests for QC and N50/L50 logic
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
conda activate bioinfo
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
# Step 1: Fetch canonical MANE Select mRNA & CDS sequences from NCBI RefSeq
python src/fetch_ncbi_data.py

# Step 2: Run sequence quality control and compute summary statistics
python src/genoqc.py

# Step 3: Generate 300 DPI comparison figures
python src/visualize.py

# Step 4: Generate the full scientific Markdown QC report
python src/generate_report.py
```

### 5. Run Unit Tests
```bash
python -m unittest discover -s tests -v
```

---

## 6. Results

### Per-Sequence Quality Control Metrics
| Target | Gene Symbol | Accession | Type | Length (bp) | A | T | G | C | N | GC (%) | N (%) | Valid Nucleotide (%) | CDS Multiple of 3 | Starts with `ATG` |
| :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| **CD19** | `CD19` | `NM_001770.6` | mRNA | 1,918 | 396 | 380 | 569 | 573 | 0 | 59.54% | 0.00% | 100.00% | — | — |
| **CD20** | `MS4A1` | `NM_152866.3` | mRNA | 3,556 | 1,142 | 1,070 | 624 | 720 | 0 | 37.80% | 0.00% | 100.00% | — | — |
| **CD22** | `CD22` | `NM_001771.4` | mRNA | 3,274 | 809 | 660 | 861 | 944 | 0 | 55.13% | 0.00% | 100.00% | — | — |
| **CD19** | `CD19` | `NM_001770.6_CDS` | CDS | 1,671 | 340 | 312 | 509 | 510 | 0 | 60.98% | 0.00% | 100.00% | `True` | `True` |
| **CD20** | `MS4A1` | `NM_152866.3_CDS` | CDS | 894 | 286 | 232 | 179 | 197 | 0 | 42.06% | 0.00% | 100.00% | `True` | `True` |
| **CD22** | `CD22` | `NM_001771.4_CDS` | CDS | 2,544 | 640 | 517 | 690 | 697 | 0 | 54.52% | 0.00% | 100.00% | `True` | `True` |

### Group-Level Summary Statistics
| Sequence Type | Total Sequences | Total Bases (bp) | Min Length (bp) | Max Length (bp) | Mean Length (bp) | Median Length (bp) | Mean GC (%) | Mean N (%) | Mean Valid (%) | Secondary N50 (bp) | Secondary L50 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **mRNA** | 3 | 8,748 | 1,918 | 3,556 | 2,916.00 | 3,274.00 | 50.82% | 0.00% | 100.00% | 3,274 | 2 |
| **CDS** | 3 | 5,109 | 894 | 2,544 | 1,703.00 | 1,671.00 | 52.52% | 0.00% | 100.00% | 1,671 | 2 |

---

## 7. Figures

1. **Sequence Length Comparison (mRNA vs. CDS):** [`results/figures/01_sequence_length_comparison.png`](results/figures/01_sequence_length_comparison.png)
2. **GC Content (%) Comparison:** [`results/figures/02_gc_percentage_comparison.png`](results/figures/02_gc_percentage_comparison.png)
3. **Nucleotide Base Composition & Sequence Quality:** [`results/figures/03_nucleotide_composition_qc.png`](results/figures/03_nucleotide_composition_qc.png)

---

## 8. Scientific Interpretation

* **Reference-Grade Sequence Integrity:** All six analyzed sequences achieved **100.00% valid nucleotides (`A, T, G, C`)** and **0.00% ambiguous bases (`N` or IUPAC)**, with zero invalid characters. Every CDS starts with `ATG` and has an exact codon-aligned length divisible by 3 (`1,671 bp`, `894 bp`, and `2,544 bp`).
* **UTR Architecture Divergence (`MS4A1` vs. `CD19`/`CD22`):** Although `MS4A1` (CD20) has the longest full-length mRNA (`3,556 bp`), it has the shortest coding sequence (`894 bp`). Roughly **74.9% (`2,662 bp`)** of the `MS4A1` mRNA consists of untranslated regions (UTRs), pointing to substantial post-transcriptional regulatory capacity. In contrast, `CD19` (`1,918 bp` mRNA vs. `1,671 bp` CDS) has compact UTRs (`247 bp` combined).
* **Protein Topology Reflected in CDS Length:** `CD22` has the longest CDS (`2,544 bp`), reflecting its large multi-domain extracellular Siglec architecture, whereas the four-pass transmembrane `MS4A1` protein is encoded by a compact `894 bp` CDS.
* **GC Content Stratification:** `CD19` (`59.54%` mRNA, `60.98%` CDS) and `CD22` (`55.13%` mRNA, `54.52%` CDS) are GC-rich, whereas `MS4A1` is notably AT-rich (`37.80%` mRNA, `42.06%` CDS), consistent with hydrophobic transmembrane segment codon usage and AT-rich regulatory 3' UTR elements.

---

## 9. Limitations & Future Improvements

### Limitations
* **Canonical Isoform Scope:** Only the single **MANE Select** transcript per gene is evaluated here; alternative `NM_` isoforms (e.g., exon-skipping variants associated with CAR-T antigen escape) are cataloged in metadata (`3` for `CD19`, `3` for `MS4A1`, `5` for `CD22`) but not yet compared at the nucleotide level.
* **Nucleotide-Only Evaluation:** Base-level QC does not capture post-translational modifications (such as N-linked glycosylation), protein folding, or surface epitope accessibility.
* **Small Panel Size:** `N50` and `L50` are included only as secondary descriptive metrics and have limited interpretability on a three-gene target panel.

### Future Improvements
* Extend the pipeline to align and compare all curated `NM_` isoforms per target gene to identify exon-skipping and epitope-loss regions.
* Integrate protein-level sequence translation, transmembrane domain annotation, and extracellular epitope mapping.
* Add CLI arguments (`argparse`) and automated Snakemake/Nextflow workflow support.

---

## 10. References

1. **NCBI Gene & RefSeq Database:** National Center for Biotechnology Information (NCBI). *Homo sapiens* `CD19` (Gene ID: 930, `NM_001770.6`), `MS4A1` (Gene ID: 931, `NM_152866.3`), and `CD22` (Gene ID: 933, `NM_001771.4`). https://www.ncbi.nlm.nih.gov/
2. **MANE Collaboration:** Morales, J. et al. (2022). A joint NCBI and EMBL-EBI transcript set for clinical genomics and reporting. *Nature*, 604(7905), 310–315.
3. **Biopython:** Cock, P. J. A. et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423.
4. **CAR-T Target Biology:** Majzner, R. G., & Mackall, C. L. (2018). Tumor antigen escape from CAR T-cell therapy. *Cancer Discovery*, 8(10), 1219–1226.
