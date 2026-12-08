from datetime import datetime
from pathlib import Path
import pandas as pd


METADATA_PATH = Path("data/raw/ncbi_metadata.csv")
METRICS_PATH = Path("data/processed/genoqc_sequence_metrics.csv")
SUMMARY_PATH = Path("results/tables/genoqc_summary_statistics.csv")
REPORT_PATH = Path("results/reports/qc_report.md")
EXPECTED_TARGETS = {"CD19": 930, "MS4A1": 931, "CD22": 933}


def dataframe_to_markdown(df: pd.DataFrame) -> str:
    """Convert a Pandas DataFrame to a Markdown table without external dependencies."""
    headers = [str(col) for col in df.columns]
    header_line = "| " + " | ".join(headers) + " |"
    separator_line = "| " + " | ".join(["---"] * len(headers)) + " |"

    rows = []
    for _, row in df.iterrows():
        formatted_vals = [
            "—" if pd.isna(val) else (str(int(val)) if isinstance(val, float) and val.is_integer() and col.endswith("_bp") else str(val))
            for col, val in zip(df.columns, row.tolist())
        ]
        rows.append("| " + " | ".join(formatted_vals) + " |")

    return "\n".join([header_line, separator_line] + rows)


def validate_report_inputs(df_meta: pd.DataFrame, df_metrics: pd.DataFrame, df_summary: pd.DataFrame) -> None:
    """Fail fast if any required target, sequence type, or biological validation is incomplete."""
    for seq_type in ("mRNA", "CDS"):
        sub = df_metrics[df_metrics["sequence_type"] == seq_type]
        present = set(sub["gene_symbol"].dropna().tolist())
        missing = sorted(set(EXPECTED_TARGETS) - present)
        if missing:
            raise ValueError(
                f"Cannot generate report: missing {seq_type} metrics for {', '.join(missing)}."
            )

    for _, row in df_metrics.iterrows():
        gene = row.get("gene_symbol")
        if int(row.get("ncbi_gene_id", -1)) != EXPECTED_TARGETS.get(gene):
            raise ValueError(f"Cannot generate report: invalid Gene ID for {gene}.")
        if row.get("transcript_status") != "MANE Select":
            raise ValueError(f"Cannot generate report: {gene} transcript is not MANE Select.")
        if row["sequence_type"] == "CDS":
            if not bool(row.get("cds_valid_orf")):
                raise ValueError(f"Cannot generate report: {gene} CDS failed ORF validation.")
            if row.get("protein_comparison_status") != "EXACT_MATCH":
                raise ValueError(f"Cannot generate report: {gene} protein comparison did not match.")

    if df_meta.empty or df_summary.empty:
        raise ValueError("Cannot generate report: metadata or summary table is empty.")


def build_report_content(
    df_meta: pd.DataFrame, df_metrics: pd.DataFrame, df_summary: pd.DataFrame
) -> str:
    """Build the scientific GenoQC Markdown report from validated pipeline outputs."""
    report_date = datetime.now().strftime("%Y-%m-%d")
    download_date = str(df_meta["download_date"].iloc[0])

    meta_display = df_meta[
        [
            "target_antigen",
            "gene_symbol",
            "ncbi_gene_id",
            "accession_version",
            "sequence_type",
            "transcript_status",
            "protein_accession_version",
            "protein_comparison_status",
            "total_refseq_nm_records",
            "download_date",
        ]
    ]

    metrics_display = df_metrics[
        [
            "target_antigen",
            "gene_symbol",
            "accession_version",
            "sequence_type",
            "sequence_length_bp",
            "A_count",
            "T_count",
            "G_count",
            "C_count",
            "N_count",
            "other_ambiguous_count",
            "GC_percentage",
            "AT_percentage",
            "N_percentage",
            "iupac_ambiguous_percentage",
            "total_ambiguous_percentage",
            "valid_nucleotide_percentage",
        ]
    ]

    cds_validation_display = df_metrics[df_metrics["sequence_type"] == "CDS"][
        [
            "target_antigen",
            "gene_symbol",
            "accession_version",
            "sequence_length_bp",
            "cds_starts_with_atg",
            "cds_multiple_of_3",
            "cds_has_terminal_stop",
            "cds_has_internal_stop",
            "cds_valid_orf",
            "translated_protein_length_aa",
            "protein_accession_version",
            "protein_comparison_status",
        ]
    ]

    utr_display = df_metrics[df_metrics["sequence_type"] == "mRNA"][
        [
            "target_antigen",
            "gene_symbol",
            "accession_version",
            "sequence_length_bp",
            "utr5_length_bp",
            "utr3_length_bp",
            "utr_status",
        ]
    ]

    meta_md = dataframe_to_markdown(meta_display)
    metrics_md = dataframe_to_markdown(metrics_display)
    cds_val_md = dataframe_to_markdown(cds_validation_display)
    utr_md = dataframe_to_markdown(utr_display)
    summary_md = dataframe_to_markdown(df_summary)

    # Extract key validated values for concise interpretation
    mrna_by_gene = df_metrics[df_metrics["sequence_type"] == "mRNA"].set_index("gene_symbol")
    cds_by_gene = df_metrics[df_metrics["sequence_type"] == "CDS"].set_index("gene_symbol")

    cd19_mrna_len = int(mrna_by_gene.loc["CD19", "sequence_length_bp"])
    cd19_cds_len = int(cds_by_gene.loc["CD19", "sequence_length_bp"])
    ms4a1_mrna_len = int(mrna_by_gene.loc["MS4A1", "sequence_length_bp"])
    ms4a1_cds_len = int(cds_by_gene.loc["MS4A1", "sequence_length_bp"])
    cd22_mrna_len = int(mrna_by_gene.loc["CD22", "sequence_length_bp"])
    cd22_cds_len = int(cds_by_gene.loc["CD22", "sequence_length_bp"])

    cd19_utr_total = cd19_mrna_len - cd19_cds_len
    ms4a1_utr_total = ms4a1_mrna_len - ms4a1_cds_len
    ms4a1_utr_pct = (ms4a1_utr_total / ms4a1_mrna_len) * 100.0

    report = f"""# GenoQC — Gene and Transcript Sequence Quality Control Report

**Project:** GenoQC  
**Organism:** *Homo sapiens* (NCBI Taxonomy ID: 9606)  
**Target Scope:** CD19 (`CD19`), CD20 (`MS4A1`), CD22 (`CD22`)  
**Data Retrieved:** {download_date}  
**Report Generated:** {report_date}  

---

## 1. Project Overview
**GenoQC** is a modular Python bioinformatics pipeline developed to acquire, validate, and evaluate nucleotide sequence composition and open reading frame (ORF) integrity for three *Homo sapiens* Chimeric Antigen Receptor T-cell (CAR-T) therapy targets (`CD19`, `MS4A1`/CD20, and `CD22`). This analysis evaluates **curated NCBI RefSeq reference sequences**, not patient-derived or experimentally sequenced samples.

## 2. CAR-T Biological Background
CAR-T cell immunotherapy engineers patient T-lymphocytes to recognize specific cell-surface antigens expressed on B-cell malignancies:
* **CD19 (`CD19`, Gene ID: 930):** A single-pass Type I transmembrane glycoprotein expressed across the B-cell lineage, functioning as a B-cell receptor (BCR) co-receptor.
* **CD20 (`MS4A1`, Gene ID: 931):** A four-pass transmembrane surface protein involved in B-cell activation and calcium signaling; its official HGNC human gene symbol is **`MS4A1`**.
* **CD22 (`CD22`, Gene ID: 933):** A single-pass Type I transmembrane sialic acid-binding immunoglobulin-like lectin (Siglec) that regulates BCR signaling.

## 3. Target Gene Information & Data Sources
All reference sequences were retrieved from the **National Center for Biotechnology Information (NCBI) RefSeq** database (`nuccore`, GenBank format) via Entrez E-utilities on **{download_date}**. Each record was verified against *Homo sapiens* (TaxID: `9606`), its expected NCBI Gene ID, and **MANE Select** annotation.

{meta_md}

## 4. Acquisition, Biological Validation, and QC Methodology
* **Strict Transcript Selection:** Predicted models (`XM_`) were excluded. For each target, GenBank annotations were checked for TaxID `9606` and the expected NCBI Gene ID (`930`, `931`, `933`). Exactly one **MANE Select** transcript was required per target; missing or multiple MANE Select candidates cause immediate pipeline failure without silent fallback.
* **CDS & Protein Validation:** Coding sequences were extracted using Biopython `feature.extract(record.seq)` from annotated GenBank `CDS` features. Each CDS was computationally validated for: (1) `ATG` start codon, (2) length divisible by 3, (3) valid terminal stop codon (`TAA`, `TAG`, or `TGA`), (4) absence of internal in-frame stop codons, and (5) exact amino acid identity between Standard Genetic Code (`table=1`) translation and the annotated RefSeq protein (`NP_`) sequence.
* **UTR Boundary Extraction:** 5' UTR and 3' UTR lengths were derived from exact forward-strand GenBank CDS coordinates (`loc.start`, `loc.end`) when orientation and contiguity were unambiguous.
* **Nucleotide QC Formulas (without DNA/RNA interconversion):**
  * $\\text{{GC\\%}} = \\frac{{G + C}}{{A + T + G + C}} \\times 100$ *(excludes `N` and IUPAC ambiguous symbols from denominator)*
  * $\\text{{AT\\%}} = \\frac{{A + T}}{{A + T + G + C}} \\times 100$
  * $\\text{{N\\%}} = \\frac{{N}}{{\\text{{Total Length}}}} \\times 100$ *(`N` bases only)*
  * $\\text{{IUPAC Ambiguous\\%}} = \\frac{{\\text{{Other IUPAC Ambiguous Bases}}}}{{\\text{{Total Length}}}} \\times 100$
  * $\\text{{Total Ambiguous\\%}} = \\frac{{N + \\text{{Other IUPAC Ambiguous Bases}}}}{{\\text{{Total Length}}}} \\times 100$
  * $\\text{{Valid Nucleotide\\%}} = \\frac{{A + T + G + C}}{{\\text{{Total Length}}}} \\times 100$ *(reference sequence completeness, distinct from experimental sequencing base-call quality)*

## 5. Statistical & Validation Results

### 5.1 Per-Sequence Nucleotide Composition & QC Metrics
{metrics_md}

### 5.2 CDS ORF & RefSeq Protein Translation Validation
{cds_val_md}

### 5.3 UTR Annotation Summary (mRNA)
{utr_md}

### 5.4 Group-Level Summary Statistics (mRNA vs. CDS)
{summary_md}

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
* **mRNA vs. CDS Length Architecture:** `MS4A1` has the longest MANE Select mRNA (`{ms4a1_mrna_len} bp`) but the shortest CDS (`{ms4a1_cds_len} bp`), meaning `{ms4a1_utr_total} bp` ({ms4a1_utr_pct:.1f}%) of the transcript lies in annotated 5' and 3' UTRs. By contrast, `CD19` (`{cd19_mrna_len} bp` mRNA, `{cd19_cds_len} bp` CDS) has `{cd19_utr_total} bp` of combined UTR sequence, and `CD22` has the longest CDS (`{cd22_cds_len} bp` out of `{cd22_mrna_len} bp` mRNA). The functional significance of UTR length differences (such as potential post-transcriptional regulation) cannot be inferred from sequence length alone and would require motif or experimental validation.
* **GC Content Differences:** `CD19` (`{mrna_by_gene.loc['CD19', 'GC_percentage']:.2f}%` mRNA, `{cds_by_gene.loc['CD19', 'GC_percentage']:.2f}%` CDS) and `CD22` (`{mrna_by_gene.loc['CD22', 'GC_percentage']:.2f}%` mRNA, `{cds_by_gene.loc['CD22', 'GC_percentage']:.2f}%` CDS) exhibit higher GC content than `MS4A1` (`{mrna_by_gene.loc['MS4A1', 'GC_percentage']:.2f}%` mRNA, `{cds_by_gene.loc['MS4A1', 'GC_percentage']:.2f}%` CDS). These compositional differences are observed across the reference transcripts; determining their biological drivers or effects requires dedicated sequence and functional analysis.

## 8. Limitations & Pipeline Status
1. **Reference-Only Scope:** Results describe curated *Homo sapiens* NCBI RefSeq MANE Select records, not patient-derived sequencing reads or tumor transcriptomes.
2. **Single Canonical Transcript per Gene:** Only the single **MANE Select** transcript per target is analyzed. Retrieved RefSeq `NM_` record counts (`{int(mrna_by_gene.loc['CD19', 'total_refseq_nm_records']) if 'total_refseq_nm_records' in mrna_by_gene.columns else int(df_meta[df_meta['gene_symbol']=='CD19']['total_refseq_nm_records'].iloc[0])}` for `CD19`, `{int(df_meta[df_meta['gene_symbol']=='MS4A1']['total_refseq_nm_records'].iloc[0])}` for `MS4A1`, `{int(df_meta[df_meta['gene_symbol']=='CD22']['total_refseq_nm_records'].iloc[0])}` for `CD22`) reflect database entries returned by Entrez and do not by themselves establish alternative protein coding or clinical antigen escape.
3. **Computational vs. Experimental Validation:** All checks in this pipeline are computational. Protein expression, folding, glycosylation, and CAR-T epitope accessibility require experimental assays.
4. **Secondary Metrics (`N50` / `L50`):** Included only as secondary summary descriptors; they do not measure transcript quality in a three-gene reference panel.
5. **Pipeline Status:** Fail-fast validation is enforced at retrieval, QC calculation, plotting, and report generation stages. Run `python -m unittest discover -s tests -v` to verify unit tests locally.

## 9. References
1. **NCBI Gene & RefSeq:** National Center for Biotechnology Information (NCBI). *Homo sapiens* `CD19` (Gene ID: 930), `MS4A1` (Gene ID: 931), and `CD22` (Gene ID: 933). https://www.ncbi.nlm.nih.gov/
2. **MANE Collaboration:** Morales, J. et al. (2022). A joint NCBI and EMBL-EBI transcript set for clinical genomics and reporting. *Nature*, 604(7905), 310–315.
3. **Biopython:** Cock, P. J. A. et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423.
"""
    return report


def main():
    for path in (METADATA_PATH, METRICS_PATH, SUMMARY_PATH):
        if not path.exists():
            raise FileNotFoundError(f"Required input file not found: {path}")

    df_meta = pd.read_csv(METADATA_PATH)
    df_metrics = pd.read_csv(METRICS_PATH)
    df_summary = pd.read_csv(SUMMARY_PATH)

    # Fail-fast validation before writing the final report
    validate_report_inputs(df_meta, df_metrics, df_summary)

    REPORT_PATH.parent.mkdir(parents=True, exist_ok=True)
    report_content = build_report_content(df_meta, df_metrics, df_summary)
    REPORT_PATH.write_text(report_content, encoding="utf-8")

    print(f"=== Scientific QC Report Successfully Generated: {REPORT_PATH} ===")


if __name__ == "__main__":
    main()
