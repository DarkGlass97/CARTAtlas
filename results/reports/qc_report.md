# CARTAtlas — Gene and Transcript Sequence Quality Control Report

**Project:** CARTAtlas  
**Repository:** https://github.com/DarkGlass97/CARTAtlas  
**Organism:** *Homo sapiens* (NCBI Taxonomy ID: 9606)  
**Target Scope:** CD19 (`CD19`), CD20 (`MS4A1`), CD22 (`CD22`)  
**Data Retrieved:** 2026-12-08  
**Report Generated:** 2026-12-08  

---

## 1. Project Overview
**CARTAtlas** (via its `src/genoqc.py` sequence QC engine) is a modular Python bioinformatics pipeline developed to acquire, validate, and evaluate nucleotide sequence composition and open reading frame (ORF) integrity for three *Homo sapiens* Chimeric Antigen Receptor T-cell (CAR-T) therapy targets (`CD19`, `MS4A1`/CD20, and `CD22`). This analysis evaluates **curated NCBI RefSeq reference sequences**, not patient-derived or experimentally sequenced samples.

## 2. CAR-T Biological Background
CAR-T cell immunotherapy engineers patient T-lymphocytes to recognize specific cell-surface antigens expressed on B-cell malignancies:
* **CD19 (`CD19`, Gene ID: 930):** A single-pass Type I transmembrane glycoprotein expressed across the B-cell lineage, functioning as a B-cell receptor (BCR) co-receptor.
* **CD20 (`MS4A1`, Gene ID: 931):** A four-pass transmembrane surface protein involved in B-cell activation and calcium signaling; its official HGNC human gene symbol is **`MS4A1`**.
* **CD22 (`CD22`, Gene ID: 933):** A single-pass Type I transmembrane sialic acid-binding immunoglobulin-like lectin (Siglec) that regulates BCR signaling.

## 3. Target Gene Information & Data Sources
All reference sequences were retrieved from the **National Center for Biotechnology Information (NCBI) RefSeq** database (`nuccore`, GenBank format) via Entrez E-utilities on **2026-12-08**. Each record was verified against *Homo sapiens* (TaxID: `9606`), its expected NCBI Gene ID, and **MANE Select** annotation.

| target_antigen | gene_symbol | ncbi_gene_id | accession_version | sequence_type | transcript_status | protein_accession_version | protein_comparison_status | total_refseq_nm_records | download_date |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | CD19 | 930 | NM_001770.6 | mRNA | MANE Select | NP_001761.3 | EXACT_MATCH | 3 | 2026-12-08 |
| CD19 | CD19 | 930 | NM_001770.6_CDS | CDS | MANE Select | NP_001761.3 | EXACT_MATCH | 3 | 2026-12-08 |
| CD20 | MS4A1 | 931 | NM_152866.3 | mRNA | MANE Select | NP_690605.1 | EXACT_MATCH | 3 | 2026-12-08 |
| CD20 | MS4A1 | 931 | NM_152866.3_CDS | CDS | MANE Select | NP_690605.1 | EXACT_MATCH | 3 | 2026-12-08 |
| CD22 | CD22 | 933 | NM_001771.4 | mRNA | MANE Select | NP_001762.2 | EXACT_MATCH | 5 | 2026-12-08 |
| CD22 | CD22 | 933 | NM_001771.4_CDS | CDS | MANE Select | NP_001762.2 | EXACT_MATCH | 5 | 2026-12-08 |

## 4. Acquisition, Biological Validation, and QC Methodology
* **Strict Transcript Selection:** Predicted models (`XM_`) were excluded. For each target, GenBank annotations were checked for TaxID `9606` and the expected NCBI Gene ID (`930`, `931`, `933`). Exactly one **MANE Select** transcript was required per target; missing or multiple MANE Select candidates cause immediate pipeline failure without silent fallback.
* **CDS & Protein Validation:** Coding sequences were extracted using Biopython `feature.extract(record.seq)` from annotated GenBank `CDS` features. Each CDS was computationally validated for: (1) `ATG` start codon, (2) length divisible by 3, (3) valid terminal stop codon (`TAA`, `TAG`, or `TGA`), (4) absence of internal in-frame stop codons, and (5) exact amino acid identity between Standard Genetic Code (`table=1`) translation and the annotated RefSeq protein (`NP_`) sequence.
* **UTR Boundary Extraction:** 5' UTR and 3' UTR lengths were derived from exact forward-strand GenBank CDS coordinates (`loc.start`, `loc.end`) when orientation and contiguity were unambiguous.
* **Nucleotide QC Formulas (without DNA/RNA interconversion):**
  * $\text{GC\%} = \frac{G + C}{A + T + G + C} \times 100$ *(excludes `N` and IUPAC ambiguous symbols from denominator)*
  * $\text{AT\%} = \frac{A + T}{A + T + G + C} \times 100$
  * $\text{N\%} = \frac{N}{\text{Total Length}} \times 100$ *(`N` bases only)*
  * $\text{IUPAC Ambiguous\%} = \frac{\text{Other IUPAC Ambiguous Bases}}{\text{Total Length}} \times 100$
  * $\text{Total Ambiguous\%} = \frac{N + \text{Other IUPAC Ambiguous Bases}}{\text{Total Length}} \times 100$
  * $\text{Valid Nucleotide\%} = \frac{A + T + G + C}{\text{Total Length}} \times 100$ *(reference sequence completeness, distinct from experimental sequencing base-call quality)*

## 5. Statistical & Validation Results

### 5.1 Per-Sequence Nucleotide Composition & QC Metrics
| target_antigen | gene_symbol | accession_version | sequence_type | sequence_length_bp | A_count | T_count | G_count | C_count | N_count | other_ambiguous_count | GC_percentage | AT_percentage | N_percentage | iupac_ambiguous_percentage | total_ambiguous_percentage | valid_nucleotide_percentage |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | CD19 | NM_001770.6 | mRNA | 1918 | 396 | 380 | 569 | 573 | 0 | 0 | 59.54 | 40.46 | 0.0 | 0.0 | 0.0 | 100.0 |
| CD20 | MS4A1 | NM_152866.3 | mRNA | 3556 | 1142 | 1070 | 624 | 720 | 0 | 0 | 37.8 | 62.2 | 0.0 | 0.0 | 0.0 | 100.0 |
| CD22 | CD22 | NM_001771.4 | mRNA | 3274 | 809 | 660 | 861 | 944 | 0 | 0 | 55.13 | 44.87 | 0.0 | 0.0 | 0.0 | 100.0 |
| CD19 | CD19 | NM_001770.6_CDS | CDS | 1671 | 340 | 312 | 509 | 510 | 0 | 0 | 60.98 | 39.02 | 0.0 | 0.0 | 0.0 | 100.0 |
| CD20 | MS4A1 | NM_152866.3_CDS | CDS | 894 | 286 | 232 | 179 | 197 | 0 | 0 | 42.06 | 57.94 | 0.0 | 0.0 | 0.0 | 100.0 |
| CD22 | CD22 | NM_001771.4_CDS | CDS | 2544 | 640 | 517 | 690 | 697 | 0 | 0 | 54.52 | 45.48 | 0.0 | 0.0 | 0.0 | 100.0 |

### 5.2 CDS ORF & RefSeq Protein Translation Validation
| target_antigen | gene_symbol | accession_version | sequence_length_bp | cds_starts_with_atg | cds_multiple_of_3 | cds_has_terminal_stop | cds_has_internal_stop | cds_valid_orf | translated_protein_length_aa | protein_accession_version | protein_comparison_status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CD19 | CD19 | NM_001770.6_CDS | 1671 | True | True | True | False | True | 556.0 | NP_001761.3 | EXACT_MATCH |
| CD20 | MS4A1 | NM_152866.3_CDS | 894 | True | True | True | False | True | 297.0 | NP_690605.1 | EXACT_MATCH |
| CD22 | CD22 | NM_001771.4_CDS | 2544 | True | True | True | False | True | 847.0 | NP_001762.2 | EXACT_MATCH |

### 5.3 UTR Annotation Summary (mRNA)
| target_antigen | gene_symbol | accession_version | sequence_length_bp | utr5_length_bp | utr3_length_bp | utr_status |
| --- | --- | --- | --- | --- | --- | --- |
| CD19 | CD19 | NM_001770.6 | 1918 | 30 | 217 | EXACT_ANNOTATED |
| CD20 | MS4A1 | NM_152866.3 | 3556 | 378 | 2284 | EXACT_ANNOTATED |
| CD22 | CD22 | NM_001771.4 | 3274 | 66 | 664 | EXACT_ANNOTATED |

### 5.4 Group-Level Summary Statistics (mRNA vs. CDS)
| sequence_type | total_sequences | total_nucleotides_bp | min_length_bp | max_length_bp | mean_length_bp | median_length_bp | mean_GC_percentage | mean_AT_percentage | mean_N_percentage | mean_valid_nucleotide_percentage | secondary_N50_bp | secondary_L50_count |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mRNA | 3 | 8748 | 1918 | 3556 | 2916 | 3274 | 50.82 | 49.18 | 0.0 | 100.0 | 3274 | 2 |
| CDS | 3 | 5109 | 894 | 2544 | 1703 | 1671 | 52.52 | 47.48 | 0.0 | 100.0 | 1671 | 2 |

## 6. Visualization
Publication-grade figures (300 DPI) were generated from validated metrics using `src/visualize.py`. Grouped and stacked bar charts are used because the dataset consists of $n = 3$ reference targets per sequence type.

### Figure 1: Sequence Length Comparison (mRNA vs. CDS)
![Sequence Length Comparison](../figures/01_sequence_length_comparison.png)

### Figure 2: GC Content (%) Comparison
![GC Percentage Comparison](../figures/02_gc_percentage_comparison.png)

### Figure 3: Nucleotide Base Composition
![Nucleotide Composition QC](../figures/03_nucleotide_composition_qc.png)

## 7. Scientific Observations & Interpretation
* **Reference Sequence Completeness vs. Experimental Quality:** All six RefSeq reference sequences (`CD19`, `MS4A1`, and `CD22` mRNA and CDS) contain **100.00% valid `A, T, G, C` nucleotides** and **0.00% ambiguous (`N` or IUPAC) bases**. This reflects reference sequence completeness in NCBI RefSeq rather than experimental sequencing quality (such as Phred scores or read coverage).
* **Computational ORF & Protein Verification:** All three extracted CDS records pass computational ORF checks (`ATG` start, divisible by 3, valid terminal stop codon, zero internal stop codons) and match their annotated NCBI RefSeq `NP_` protein translations with 100% amino acid identity.
* **mRNA vs. CDS Length Architecture:** `MS4A1` has the longest MANE Select mRNA (`3556 bp`) but the shortest CDS (`894 bp`), meaning `2662 bp` (74.9%) of the transcript lies in annotated 5' and 3' UTRs. By contrast, `CD19` (`1918 bp` mRNA, `1671 bp` CDS) has `247 bp` of combined UTR sequence, and `CD22` has the longest CDS (`2544 bp` out of `3274 bp` mRNA). The functional significance of UTR length differences (such as potential post-transcriptional regulation) cannot be inferred from sequence length alone and would require motif or experimental validation.
* **GC Content Differences:** `CD19` (`59.54%` mRNA, `60.98%` CDS) and `CD22` (`55.13%` mRNA, `54.52%` CDS) exhibit higher GC content than `MS4A1` (`37.80%` mRNA, `42.06%` CDS). These compositional differences are observed across the reference transcripts; determining their biological drivers or effects requires dedicated sequence and functional analysis.

## 8. Limitations & Pipeline Status
1. **Reference-Only Scope:** Results describe curated *Homo sapiens* NCBI RefSeq MANE Select records, not patient-derived sequencing reads or tumor transcriptomes.
2. **Single Canonical Transcript per Gene:** Only the single **MANE Select** transcript per target is analyzed. Retrieved RefSeq `NM_` record counts (`3` for `CD19`, `3` for `MS4A1`, `5` for `CD22`) reflect database entries returned by Entrez and do not by themselves establish alternative protein coding or clinical antigen escape.
3. **Computational vs. Experimental Validation:** All checks in this pipeline are computational. Protein expression, folding, glycosylation, and CAR-T epitope accessibility require experimental assays.
4. **Secondary Metrics (`N50` / `L50`):** Included only as secondary summary descriptors; they do not measure transcript quality in a three-gene reference panel.
5. **Pipeline Status:** Fail-fast validation is enforced at retrieval, QC calculation, plotting, and report generation stages. Run `python -m unittest discover -s tests -v` to verify unit tests locally.

## 9. References
1. **NCBI Gene & RefSeq:** National Center for Biotechnology Information (NCBI). *Homo sapiens* `CD19` (Gene ID: 930), `MS4A1` (Gene ID: 931), and `CD22` (Gene ID: 933). https://www.ncbi.nlm.nih.gov/
2. **MANE Collaboration:** Morales, J. et al. (2022). A joint NCBI and EMBL-EBI transcript set for clinical genomics and reporting. *Nature*, 604(7905), 310–315.
3. **Biopython:** Cock, P. J. A. et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423.
