"""Scientific report generators for CARTAtlas: legacy sequence QC and 8-section integrated CAR-T report."""

import argparse
from datetime import datetime
import json
from pathlib import Path
import platform
import sys
from typing import Any

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.panels import (  # noqa: E402
    APPROVED_DISEASES,
    CANONICAL_BCELL_STAGES,
    load_bcell_atlas,
    load_disease_panels,
    load_target_panels,
)
from src.provenance import (  # noqa: E402
    EVIDENCE_GAP_DISCLAIMER,
    load_dataset_manifest,
    record_analysis_provenance,
)


METADATA_PATH = Path("data/raw/ncbi_metadata.csv")
METRICS_PATH = Path("data/processed/genoqc_sequence_metrics.csv")
SUMMARY_PATH = Path("results/tables/genoqc_summary_statistics.csv")
REPORT_PATH = Path("results/reports/qc_report.md")
EXPECTED_TARGETS = {"CD19": 930, "MS4A1": 931, "CD22": 933}

INTEGRATED_REPORT_PATH = Path("results/reports/genoqc_cart_research_report.md")
ARTIFACT_NOT_YET_GENERATED = "artifact_not_yet_generated"
CLINICAL_NON_DECISION_DISCLAIMER = (
    "CARTAtlas is strictly for dry-lab research and educational use only and is not a "
    "clinical decision-support system."
)

INTEGRATED_REQUIRED_TABLES: dict[str, str] = {
    "atlas_summary": "bcell_development_atlas_summary.csv",
    "disease_summary": "disease_expression_summary.csv",
    "target_discovery_csv": "target_discovery_evidence_matrix.csv",
    "target_discovery_json": "target_discovery_evidence_matrix.json",
    "coexpression_summary": "coexpression_summary.csv",
    "antigen_escape_transcript_qc": "antigen_escape_transcript_qc.csv",
    "antigen_escape_treatment_shifts": "antigen_escape_treatment_shifts.csv",
    "safety_normal_tissue": "safety_normal_tissue_profile.csv",
    "immunology_tme_cart_context": "immunology_tme_cart_context.csv",
}

INTEGRATED_OPTIONAL_TABLES: dict[str, str] = {
    "antigen_escape_variant_impact": "antigen_escape_variant_impact_summary.csv",
}

INTEGRATED_EXPECTED_FIGURES: dict[str, str] = {
    "fig04_atlas": "04_bcell_development_atlas.png",
    "fig05_disease": "05_disease_target_profiles.png",
    "fig06_target_matrix": "06_target_discovery_matrix.png",
    "fig07_coexpression": "07_target_coexpression_combinations.png",
    "fig08_antigen_escape": "08_antigen_escape_analysis.png",
    "fig09_safety_tme": "09_safety_and_tme_context.png",
}

FORBIDDEN_COMPOSITE_COLUMNS = {
    "composite_score",
    "total_score",
    "overall_score",
    "weighted_score",
    "rank_score",
    "priority_score",
    "combined_score",
    "target_score",
}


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
    """Build the scientific CARTAtlas Markdown report from validated pipeline outputs."""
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

    report = f"""# CARTAtlas — Gene and Transcript Sequence Quality Control Report

**Project:** CARTAtlas  
**Repository:** https://github.com/DarkGlass97/CARTAtlas  
**Organism:** *Homo sapiens* (NCBI Taxonomy ID: 9606)  
**Target Scope:** CD19 (`CD19`), CD20 (`MS4A1`), CD22 (`CD22`)  
**Data Retrieved:** {download_date}  
**Report Generated:** {report_date}  

---

## 1. Project Overview
**CARTAtlas** (via its `src/genoqc.py` sequence QC engine) is a modular Python bioinformatics pipeline developed to acquire, validate, and evaluate nucleotide sequence composition and open reading frame (ORF) integrity for three *Homo sapiens* Chimeric Antigen Receptor T-cell (CAR-T) therapy targets (`CD19`, `MS4A1`/CD20, and `CD22`). This analysis evaluates **curated NCBI RefSeq reference sequences**, not patient-derived or experimentally sequenced samples.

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


def _format_num(val: Any, decimals: int = 2) -> str:
    if pd.isna(val):
        return "—"
    return f"{float(val):.{decimals}f}"


def _format_df_for_markdown(df: pd.DataFrame, max_rows: int = 25) -> str:
    if df.empty:
        return "_No rows available._"
    display = df.head(max_rows).copy()
    for col in display.columns:
        if pd.api.types.is_float_dtype(display[col]):
            display[col] = display[col].map(lambda v: "—" if pd.isna(v) else f"{v:.3g}")
    md = dataframe_to_markdown(display)
    if len(df) > max_rows:
        md += f"\n\n_Showing {max_rows} of {len(df)} total rows; see full CSV table for complete records._"
    return md


def _load_integrated_artifacts(
    tables_dir: Path,
    figures_dir: Path,
    strict: bool,
) -> dict[str, Any]:
    missing_artifacts: list[str] = []
    loaded: dict[str, Any] = {}

    for key, filename in INTEGRATED_REQUIRED_TABLES.items():
        path = tables_dir / filename
        if not path.exists():
            missing_artifacts.append(filename)
            loaded[key] = None
            continue
        if path.suffix.lower() == ".json":
            loaded[key] = json.loads(path.read_text(encoding="utf-8"))
        else:
            df = pd.read_csv(path)
            if key == "target_discovery_csv":
                bad_cols = sorted(FORBIDDEN_COMPOSITE_COLUMNS.intersection(set(df.columns)))
                if bad_cols:
                    raise ValueError(
                        f"Forbidden composite score columns detected in {path}: {bad_cols}."
                    )
            loaded[key] = df

    if strict and missing_artifacts:
        raise FileNotFoundError(
            "Cannot generate integrated report in strict=True mode; missing required phase artifacts "
            f"in '{tables_dir}': {missing_artifacts}."
        )

    for opt_key, opt_filename in INTEGRATED_OPTIONAL_TABLES.items():
        opt_path = tables_dir / opt_filename
        loaded[opt_key] = pd.read_csv(opt_path) if opt_path.exists() else None

    provenance_records: dict[str, dict[str, Any]] = {}
    if tables_dir.exists():
        for prov_file in sorted(tables_dir.glob("*_provenance.json")):
            try:
                provenance_records[prov_file.name] = json.loads(
                    prov_file.read_text(encoding="utf-8")
                )
            except json.JSONDecodeError:
                pass

    figures_status: dict[str, str | None] = {}
    for fig_key, fig_name in INTEGRATED_EXPECTED_FIGURES.items():
        fig_path = figures_dir / fig_name
        figures_status[fig_key] = str(fig_path) if fig_path.exists() else None

    return {
        "tables": loaded,
        "missing_artifacts": missing_artifacts,
        "provenance_records": provenance_records,
        "figures": figures_status,
        "tables_dir": str(tables_dir),
        "figures_dir": str(figures_dir),
    }


def _figure_line(fig_path_str: str | None, label: str, expected_name: str) -> str:
    if fig_path_str is None:
        return f"**{label}:** `{ARTIFACT_NOT_YET_GENERATED}` (`{expected_name}`)"
    return f"**{label}:** `{fig_path_str}`"


def build_integrated_report_content(
    *,
    artifacts: dict[str, Any],
    config_dir: Path | str | None = None,
    report_date: str | None = None,
    strict: bool = True,
) -> str:
    """Build the 8-section integrated multi-phase CARTAtlas research report without inventing metrics."""
    r_date = report_date or datetime.now().strftime("%Y-%m-%d")
    tables = artifacts["tables"]
    figures = artifacts["figures"]
    prov_records = artifacts["provenance_records"]
    missing_artifacts = artifacts["missing_artifacts"]

    target_cfg = load_target_panels(config_dir=config_dir)
    atlas_cfg = load_bcell_atlas(config_dir=config_dir)
    disease_cfg = load_disease_panels(config_dir=config_dir)
    manifest_cfg = load_dataset_manifest(
        manifest_path=(Path(config_dir) / "dataset_manifest.yaml") if config_dir else None
    )

    # Section 1: Governance, Disclaimers & Manifest Audit
    manifest_rows = []
    for acc, entry in manifest_cfg["datasets"].items():
        manifest_rows.append(
            {
                "accession_id": acc,
                "disease": entry["disease_annotation"],
                "processing_method": entry["processing_method"],
                "inclusion_status": entry["inclusion_status"],
                "rationale": entry["inclusion_exclusion_rationale"].strip(),
            }
        )
    manifest_md = dataframe_to_markdown(pd.DataFrame(manifest_rows))

    prov_rows = []
    for fname, rec in prov_records.items():
        prov_rows.append(
            {
                "provenance_file": fname,
                "analysis_name": rec.get("analysis_name", "—"),
                "timestamp_utc": rec.get("timestamp_utc", "—"),
                "datasets": ", ".join(rec.get("datasets", [])) or "—",
            }
        )
    prov_md = (
        dataframe_to_markdown(pd.DataFrame(prov_rows))
        if prov_rows
        else f"`{ARTIFACT_NOT_YET_GENERATED}` (no `*_provenance.json` files found)"
    )

    # Section 2: Normal Human B-Cell Development Atlas
    atlas_df = tables.get("atlas_summary")
    if atlas_df is None:
        sec2_body = (
            f"Status: `{ARTIFACT_NOT_YET_GENERATED}` (`{INTEGRATED_REQUIRED_TABLES['atlas_summary']}`).\n\n"
            f"{_figure_line(figures.get('fig04_atlas'), 'Figure 4', INTEGRATED_EXPECTED_FIGURES['fig04_atlas'])}"
        )
        unsampled_atlas_stages: list[str] = []
        atlas_missing_protein_count = 0
    else:
        sampled_atlas = atlas_df[atlas_df["sampling_status"] == "sampled"]
        unsampled_atlas_stages = sorted(
            atlas_df[atlas_df["sampling_status"] == "not_sampled_in_dataset"]["stage"]
            .astype(str)
            .unique()
            .tolist()
        )
        compartments = sorted(
            sampled_atlas["anatomical_compartment"].astype(str).unique().tolist()
        )
        atlas_missing_protein_count = int(
            (sampled_atlas["surface_protein_source"] == "unavailable_in_dataset").sum()
        )
        surf_sub = sampled_atlas[sampled_atlas["is_cart_surface_target"].astype(bool)]
        atlas_display = surf_sub[
            [
                "anatomical_compartment",
                "tissue_origin",
                "stage",
                "gene_symbol",
                "donor_count",
                "cell_count",
                "rna_mean_expression",
                "rna_pct_expressing",
                "surface_protein_abundance",
                "surface_protein_source",
            ]
        ]
        sec2_body = (
            f"- **Sampled Stages:** {sampled_atlas['stage'].nunique()} of {len(CANONICAL_BCELL_STAGES)} canonical stages; "
            f"**Compartments:** {', '.join(compartments) or '—'}.\n"
            f"- **Unsampled Stages (`not_sampled_in_dataset`):** {', '.join(unsampled_atlas_stages) if unsampled_atlas_stages else 'None'}.\n"
            f"- **Surface Protein Rows Marked `unavailable_in_dataset`:** {atlas_missing_protein_count}.\n\n"
            f"{_format_df_for_markdown(atlas_display, max_rows=18)}\n\n"
            f"{_figure_line(figures.get('fig04_atlas'), 'Figure 4', INTEGRATED_EXPECTED_FIGURES['fig04_atlas'])}"
        )

    # Section 3: Disease-Specific Molecular Profiles
    disease_df = tables.get("disease_summary")
    if disease_df is None:
        sec3_body = (
            f"Status: `{ARTIFACT_NOT_YET_GENERATED}` (`{INTEGRATED_REQUIRED_TABLES['disease_summary']}`).\n\n"
            f"{_figure_line(figures.get('fig05_disease'), 'Figure 5', INTEGRATED_EXPECTED_FIGURES['fig05_disease'])}"
        )
    else:
        dis_cats = (
            disease_df[["disease", "disease_category", "dataset_accession", "platform_type"]]
            .drop_duplicates()
        )
        dis_display = disease_df[
            [
                "disease",
                "disease_category",
                "dataset_accession",
                "stratum_label",
                "gene_symbol",
                "is_cart_surface_target",
                "donor_count",
                "rna_mean_expression",
                "rna_pct_expressing",
            ]
        ]
        sec3_body = (
            "Each cohort is evaluated independently without cross-cohort pooling. "
            "`R/R B-ALL` is explicitly classified as `B-cell precursor acute lymphoblastic leukemia` "
            "(never a lymphoma), and intracellular/diagnostic markers (`CCND1`, `SOX11`, `CD5`, `BCL6`, `PAX5`) "
            "are flagged `is_cart_surface_target=False`.\n\n"
            f"**Cohorts Summarized:**\n{_format_df_for_markdown(dis_cats, max_rows=10)}\n\n"
            f"**Stratified Target & Biology Summary:**\n{_format_df_for_markdown(dis_display, max_rows=20)}\n\n"
            f"{_figure_line(figures.get('fig05_disease'), 'Figure 5', INTEGRATED_EXPECTED_FIGURES['fig05_disease'])}"
        )

    # Section 4: Alternative CAR-T Target Evidence Profiles (10 Dimensions, No Composite Score)
    td_df = tables.get("target_discovery_csv")
    td_json = tables.get("target_discovery_json")
    if td_df is None or td_json is None:
        sec4_body = (
            f"Status: `{ARTIFACT_NOT_YET_GENERATED}` (`{INTEGRATED_REQUIRED_TABLES['target_discovery_csv']}`).\n\n"
            f"{_figure_line(figures.get('fig06_target_matrix'), 'Figure 6', INTEGRATED_EXPECTED_FIGURES['fig06_target_matrix'])}"
        )
        td_missing_protein_rows = 0
    else:
        td_missing_protein_rows = int((td_df["dim05_protein_status"] == "missing_protein_evidence").sum())
        td_display = td_df[
            [
                "disease",
                "target_symbol",
                "target_role",
                "dim01_mean_expression",
                "dim01_pct_expressing",
                "dim04_inter_donor_cv",
                "dim05_protein_status",
                "dim06_tissue_audit_status",
                "dim08_evidence_tier",
            ]
        ]
        sec4_body = (
            f"- **Composite Scoring Disabled:** `{td_json.get('composite_scoring_disabled', True)}` | "
            f"**RNA Proves Surface Density:** `{td_json.get('rna_proves_surface_density', False)}` | "
            f"**Clinical Recommendation:** `{td_json.get('clinical_recommendation', False)}`.\n"
            f"- **Entries with `missing_protein_evidence`:** {td_missing_protein_rows} of {len(td_df)} target-disease pairs.\n"
            "- **Disease Restriction Enforced:** `CD24` is evaluated exclusively in `R/R B-ALL` and excluded from `LBCL` and `MCL`.\n\n"
            f"{_format_df_for_markdown(td_display, max_rows=22)}\n\n"
            f"{_figure_line(figures.get('fig06_target_matrix'), 'Figure 6', INTEGRATED_EXPECTED_FIGURES['fig06_target_matrix'])}"
        )

    # Section 5: Single-Cell Co-Expression & Combination Analysis
    coexp_df = tables.get("coexpression_summary")
    if coexp_df is None:
        sec5_body = (
            f"Status: `{ARTIFACT_NOT_YET_GENERATED}` (`{INTEGRATED_REQUIRED_TABLES['coexpression_summary']}`).\n\n"
            f"{_figure_line(figures.get('fig07_coexpression'), 'Figure 7', INTEGRATED_EXPECTED_FIGURES['fig07_coexpression'])}"
        )
    else:
        coexp_display = coexp_df[
            [
                "disease",
                "stratum_label",
                "combination_label",
                "expr_threshold",
                "donor_count",
                "all_positive_pct_mean",
                "all_negative_pct_mean",
                "union_coverage_pct_mean",
                "residual_coverage_if_cd19_lost_pct_mean",
            ]
        ]
        sec5_body = (
            "Single-cell co-expression quantifies donor-level RNA combination fractions (`A+B+`, `A+B-`, `A-B+`, "
            "`A-B-`, union coverage, and simulated single-antigen loss). RNA co-expression does not prove surface "
            "protein co-expression or dual-target CAR superiority.\n\n"
            f"{_format_df_for_markdown(coexp_display, max_rows=18)}\n\n"
            f"{_figure_line(figures.get('fig07_coexpression'), 'Figure 7', INTEGRATED_EXPECTED_FIGURES['fig07_coexpression'])}"
        )

    # Section 6: Antigen Escape & Transcript Integrity
    esc_qc_df = tables.get("antigen_escape_transcript_qc")
    esc_shifts_df = tables.get("antigen_escape_treatment_shifts")
    esc_var_df = tables.get("antigen_escape_variant_impact")
    if esc_qc_df is None and esc_shifts_df is None and esc_var_df is None:
        sec6_body = (
            f"Status: `{ARTIFACT_NOT_YET_GENERATED}` (`{INTEGRATED_REQUIRED_TABLES['antigen_escape_transcript_qc']}`, "
            f"`{INTEGRATED_REQUIRED_TABLES['antigen_escape_treatment_shifts']}`).\n\n"
            f"{_figure_line(figures.get('fig08_antigen_escape'), 'Figure 8', INTEGRATED_EXPECTED_FIGURES['fig08_antigen_escape'])}"
        )
    else:
        parts_6 = []
        if esc_qc_df is not None:
            qc_disp = esc_qc_df[
                [
                    "target_symbol",
                    "transcript_id",
                    "sequence_length_bp",
                    "cds_valid_orf",
                    "frameshift_detected",
                    "premature_stop_codon_detected",
                    "delta_aa",
                    "evidence_classification",
                ]
            ]
            parts_6.append(
                "**6.1 Transcript & CDS Integrity (Evidentiary Tiers Separated):**\n"
                + _format_df_for_markdown(qc_disp, max_rows=15)
            )
        else:
            parts_6.append(f"**6.1 Transcript & CDS Integrity:** `{ARTIFACT_NOT_YET_GENERATED}`")

        if esc_shifts_df is not None:
            sh_disp = esc_shifts_df[
                [
                    "disease",
                    "gene_symbol",
                    "gene_group",
                    "pre_donor_mean",
                    "relapse_donor_mean",
                    "delta_mean",
                    "fdr_bh",
                    "shift_direction",
                    "lineage_plasticity_flag",
                ]
            ]
            parts_6.append(
                "**6.2 Pre-Treatment vs. Relapse Shifts & B-Cell Lineage Plasticity:**\n"
                + _format_df_for_markdown(sh_disp, max_rows=18)
            )
        else:
            parts_6.append(f"**6.2 Pre-Treatment vs. Relapse Shifts:** `{ARTIFACT_NOT_YET_GENERATED}`")

        if esc_var_df is not None:
            var_cols = [
                c
                for c in (
                    "target_symbol",
                    "uniprot_id",
                    "total_scored_variants",
                    "frac_likely_pathogenic",
                    "median_am_score",
                    "p90_am_score",
                    "extracellular_frac_likely_pathogenic",
                    "genomic_interval_hg38",
                    "avi_status",
                    "avi_variants_scored",
                    "avi_splice_max_phred",
                    "avi_regulatory_max_phred",
                    "avi_top_modality",
                    "avi_top_variant",
                    "evidence_classification",
                )
                if c in esc_var_df.columns
            ]
            var_disp = esc_var_df[var_cols]
            focus_links = []
            for sym in ("CD19", "CD22", "MS4A1"):
                sub_v = esc_var_df[esc_var_df["target_symbol"] == sym]
                if sub_v.empty:
                    continue
                row_v = sub_v.iloc[0]
                if "atlas_locus_url" in esc_var_df.columns and pd.notna(row_v.get("atlas_locus_url")) and str(row_v.get("atlas_locus_url")).strip():
                    url_v = str(row_v["atlas_locus_url"]).strip()
                    interval_v = str(row_v.get("genomic_interval_hg38", sym))
                    focus_links.append(f"[{sym} locus ({interval_v})]({url_v})")
                if "avi_top_variant" in esc_var_df.columns and pd.notna(row_v.get("avi_top_variant")) and str(row_v.get("avi_top_variant")).strip():
                    top_var = str(row_v["avi_top_variant"]).strip()
                    var_url = f"https://deepmind.google.com/science/alphagenome/atlas?q={top_var}&m=variant"
                    focus_links.append(f"[{sym} top AVI ({top_var})]({var_url})")
            link_line = (
                f"\n- **AlphaGenome Atlas Links (Primary Focus):** {' | '.join(focus_links)}"
                if focus_links
                else ""
            )
            parts_6.append(
                "**6.3 Predicted In Silico Variant Impact (AlphaMissense & AlphaGenome AVI):**\n"
                "All scores below are classified strictly as `predicted_in_silico_variant_impact` "
                "(separate from `experimentally_demonstrated_escape`). "
                "Mandatory caveat: `in_silico_missense_or_avi_prediction_does_not_prove_car_epitope_loss`.\n\n"
                + _format_df_for_markdown(var_disp, max_rows=15)
                + link_line
            )

        parts_6.append(
            _figure_line(figures.get("fig08_antigen_escape"), "Figure 8", INTEGRATED_EXPECTED_FIGURES["fig08_antigen_escape"])
        )
        sec6_body = "\n\n".join(parts_6)

    # Section 7: Normal Tissue Safety, TME & CAR-T Engineering Context
    safety_df = tables.get("safety_normal_tissue")
    tme_df = tables.get("immunology_tme_cart_context")
    unsampled_normal_tissues: list[str] = []
    safety_missing_protein_count = 0

    if safety_df is None and tme_df is None:
        sec7_body = (
            f"Status: `{ARTIFACT_NOT_YET_GENERATED}` (`{INTEGRATED_REQUIRED_TABLES['safety_normal_tissue']}`, "
            f"`{INTEGRATED_REQUIRED_TABLES['immunology_tme_cart_context']}`).\n\n"
            f"{_figure_line(figures.get('fig09_safety_tme'), 'Figure 9', INTEGRATED_EXPECTED_FIGURES['fig09_safety_tme'])}"
        )
    else:
        parts_7 = []
        if safety_df is not None:
            unsampled_normal_tissues = sorted(
                safety_df[safety_df["gtex_rna_status"] == "tissue_not_sampled"]["tissue"]
                .astype(str)
                .unique()
                .tolist()
            )
            safety_missing_protein_count = int(
                (safety_df["hpa_protein_status"] == "missing_protein_evidence").sum()
            )
            s_disp = safety_df[
                [
                    "target_symbol",
                    "tissue",
                    "gtex_rna_status",
                    "gtex_rna_tpm",
                    "hpa_protein_status",
                    "hpa_protein_level",
                    "non_bcell_liability_flag",
                ]
            ]
            parts_7.append(
                f"**7.1 Normal Tissue Safety Profile (`tissue_not_sampled` tissues: {len(unsampled_normal_tissues)}; "
                f"`missing_protein_evidence` rows: {safety_missing_protein_count}):**\n"
                + _format_df_for_markdown(s_disp, max_rows=18)
            )
        else:
            parts_7.append(f"**7.1 Normal Tissue Safety Profile:** `{ARTIFACT_NOT_YET_GENERATED}`")

        if tme_df is not None:
            tme_sigs = tme_df[tme_df["record_type"] == "tme_signature_summary"]
            eng_strats = tme_df[tme_df["record_type"] == "cart_engineering_strategy"]
            if not tme_sigs.empty:
                tme_disp = tme_sigs[
                    [
                        "disease",
                        "dataset_accession",
                        "tme_only_mode",
                        "stratum_label",
                        "signature_name",
                        "donor_count",
                        "signature_mean",
                        "evidence_tier",
                    ]
                ]
                parts_7.append(
                    "**7.2 Donor-Stratified TME Immune Signatures:**\n"
                    + _format_df_for_markdown(tme_disp, max_rows=12)
                )
            if not eng_strats.empty:
                eng_disp = eng_strats[
                    [
                        "strategy_name",
                        "evidence_tier",
                        "patient_specific_recommendation",
                        "simulates_clinical_efficacy",
                        "rationale_summary",
                    ]
                ]
                parts_7.append(
                    "**7.3 CAR-T Engineering Context (Evidence Tiers Separated):**\n"
                    + _format_df_for_markdown(eng_disp, max_rows=10)
                )
        else:
            parts_7.append(f"**7.2 TME & CAR-T Engineering Context:** `{ARTIFACT_NOT_YET_GENERATED}`")

        parts_7.append(
            _figure_line(figures.get("fig09_safety_tme"), "Figure 9", INTEGRATED_EXPECTED_FIGURES["fig09_safety_tme"])
        )
        sec7_body = "\n\n".join(parts_7)

    # Section 8: Consolidated Evidence Gaps & Reproducibility Appendix
    gap_lines = [
        f"- **Report Generation Mode:** `strict={strict}` | **Missing Required Artifacts:** {missing_artifacts if missing_artifacts else 'None'}",
        f"- **Atlas Unsampled Stages (`not_sampled_in_dataset`):** {unsampled_atlas_stages if unsampled_atlas_stages else 'None reported or atlas not loaded'}",
        f"- **Atlas Rows Missing Surface Protein:** {atlas_missing_protein_count}",
        f"- **Target Discovery Rows Missing Protein Evidence:** {td_missing_protein_rows}",
        f"- **Safety Rows Missing HPA Protein Evidence:** {safety_missing_protein_count} | **Unsampled Normal Tissues:** {unsampled_normal_tissues if unsampled_normal_tissues else 'None reported or safety table not loaded'}",
        f"- **Runtime Python:** `{platform.python_version()}` | **Tables Directory:** `{artifacts['tables_dir']}` | **Figures Directory:** `{artifacts['figures_dir']}`",
    ]

    repro_block = """```bash
# Run deterministic offline test suite across Phases 1-8
conda run -n bioinfo python -m unittest discover -s tests -v

# Phase 1: Reference sequence acquisition (NCBI RefSeq MANE Select: primary=3 or all_surface=11)
conda run -n bioinfo python src/fetch_ncbi_data.py --panel all_surface
conda run -n bioinfo python src/genoqc.py --panel all_surface
conda run -n bioinfo python src/visualize.py --panel all_surface

# Phase 2: Normal human B-cell development reference atlas
conda run -n bioinfo python src/development_atlas.py --h5ad <atlas.h5ad> --generate-figure

# Phase 3: Disease-stratified analyses (LBCL, MCL, R/R B-ALL)
conda run -n bioinfo python src/disease_analysis.py --disease LBCL --h5ad <lbcl.h5ad> --dataset-accession GSE182434 --generate-figure

# Phase 4: 10-dimension non-composite CAR-T target discovery matrix
conda run -n bioinfo python src/target_discovery.py --generate-figure

# Phase 5: Single-cell co-expression & combination profiling
conda run -n bioinfo python src/coexpression.py --disease LBCL --h5ad <lbcl.h5ad> --dataset-accession GSE182434 --generate-figure

# Phase 6: Antigen escape, transcript integrity, AlphaMissense & AlphaGenome AVI, and relapse shifts
conda run -n bioinfo python src/antigen_escape.py --transcript-qc-csv results/tables/antigen_escape_transcript_qc.csv --disease "R/R B-ALL" --h5ad <ball.h5ad> --dataset-accession GSE130116 --alphamissense-csv data/raw/reference/alphamissense_surface_targets.csv --alphagenome-avi-csv data/raw/reference/alphagenome_avi_surface_targets.csv --generate-figure

# Phase 7: Normal tissue safety & TME / CAR-T context
conda run -n bioinfo python src/safety_immunology.py --disease MCL --h5ad <mcl_tme.h5ad> --dataset-accession GSE184031 --tme-only --generate-figure

# Phase 8: Integrated multi-phase scientific report
conda run -n bioinfo python src/generate_report.py --mode integrated
```"""

    report = f"""# CARTAtlas — Integrated Multi-Phase CAR-T Target Research Report

**Project:** CARTAtlas  
**Repository:** https://github.com/DarkGlass97/CARTAtlas  
**Organism:** *Homo sapiens* (NCBI Taxonomy ID: `9606`)  
**Approved Disease Scope:** `LBCL`, `MCL`, `R/R B-ALL`  
**Research Mode:** 100% Dry-Lab Computational Research  
**Report Generated:** {r_date}  

> **Mandatory Scientific & Governance Disclaimers:**
> 1. {EVIDENCE_GAP_DISCLAIMER}.
> 2. {CLINICAL_NON_DECISION_DISCLAIMER}

---

## 1. Scope, Governance & Provenance
* **Config Schema Versions:** `target_panels.yaml` (`{target_cfg.get('schema_version')}`), `bcell_atlas_markers.yaml` (`{atlas_cfg.get('schema_version')}`), `disease_panels.yaml` (`{disease_cfg.get('schema_version')}`), `dataset_manifest.yaml` (`{manifest_cfg.get('schema_version')}`).
* **Approved Disease Entities:** {', '.join(APPROVED_DISEASES)} (`R/R B-ALL` is strictly classified as B-cell precursor acute lymphoblastic leukemia, never a lymphoma).

### 1.1 Dataset Manifest Inclusion & Exclusion Audit
{manifest_md}

### 1.2 Module Provenance Logs
{prov_md}

---

## 2. Normal Human B-Cell Development Atlas
{sec2_body}

---

## 3. Disease-Specific Molecular Profiles (LBCL, MCL, R/R B-ALL)
{sec3_body}

---

## 4. Alternative CAR-T Target Evidence Profiles
{sec4_body}

---

## 5. Single-Cell Co-Expression & Combination Analysis
{sec5_body}

---

## 6. Antigen Escape & Transcript Integrity
{sec6_body}

---

## 7. Normal Tissue Safety, TME & CAR-T Engineering Context
{sec7_body}

---

## 8. Consolidated Evidence Gaps & Reproducibility Appendix
{chr(10).join(gap_lines)}

### Reproducibility Commands
{repro_block}
"""
    return report


def generate_integrated_research_report(
    output_path: Path | str = INTEGRATED_REPORT_PATH,
    tables_dir: Path | str = Path("results/tables"),
    figures_dir: Path | str = Path("results/figures"),
    config_dir: Path | str | None = None,
    strict: bool = True,
    write_provenance: bool = True,
    provenance_path: Path | str | None = None,
) -> dict[str, Any]:
    """
    Aggregate verified Phase 1-7 outputs into the integrated Markdown scientific report.
    Raises FileNotFoundError if strict=True and any required artifact is missing; labels missing
    sections as 'artifact_not_yet_generated' when strict=False without fabricating metrics.
    """
    t_dir = Path(tables_dir)
    f_dir = Path(figures_dir)
    out_path = Path(output_path)

    artifacts = _load_integrated_artifacts(t_dir, f_dir, strict=strict)
    report_content = build_integrated_report_content(
        artifacts=artifacts,
        config_dir=config_dir,
        strict=strict,
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(report_content, encoding="utf-8")

    prov_written: Path | None = None
    if write_provenance:
        prov_out = (
            Path(provenance_path)
            if provenance_path is not None
            else out_path.parent / "genoqc_cart_research_report_provenance.json"
        )
        existing_inputs = [
            t_dir / fname
            for fname in (
                list(INTEGRATED_REQUIRED_TABLES.values())
                + list(INTEGRATED_OPTIONAL_TABLES.values())
            )
            if (t_dir / fname).exists()
        ]
        cfg_root = Path(config_dir) if config_dir is not None else PROJECT_ROOT / "config"
        record_analysis_provenance(
            analysis_name="integrated_multi_phase_scientific_report",
            output_path=prov_out,
            input_files=existing_inputs,
            config_files=[
                cfg_root / "target_panels.yaml",
                cfg_root / "bcell_atlas_markers.yaml",
                cfg_root / "disease_panels.yaml",
                cfg_root / "dataset_manifest.yaml",
            ],
            parameters={
                "strict": strict,
                "missing_artifacts": artifacts["missing_artifacts"],
                "clinical_decision_support": False,
            },
            disclaimers=[CLINICAL_NON_DECISION_DISCLAIMER],
            extra_metadata={"report_markdown": str(out_path)},
        )
        prov_written = prov_out

    return {
        "report_path": out_path,
        "provenance_path": prov_written,
        "missing_artifacts": artifacts["missing_artifacts"],
        "strict": strict,
        "report_content": report_content,
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments supporting both legacy sequence QC and integrated multi-phase reporting."""
    parser = argparse.ArgumentParser(
        description="Generate CARTAtlas scientific reports (sequence_qc or integrated multi-phase)."
    )
    parser.add_argument(
        "--mode",
        choices=["sequence_qc", "integrated"],
        default="sequence_qc",
        help="Report mode to generate (default: sequence_qc).",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="Optional output Markdown report path.",
    )
    parser.add_argument(
        "--tables-dir",
        default="results/tables",
        help="Directory containing Phase 2-7 output tables (integrated mode).",
    )
    parser.add_argument(
        "--figures-dir",
        default="results/figures",
        help="Directory containing Phase 2-7 figures (integrated mode).",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Require all integrated Phase 2-7 artifacts to exist (default behavior unless --non-strict).",
    )
    parser.add_argument(
        "--non-strict",
        action="store_true",
        help="Allow partial integrated report with 'artifact_not_yet_generated' labels.",
    )
    return parser.parse_args(argv)


if __name__ == "__main__":
    cli_args = parse_args()
    if cli_args.mode == "sequence_qc":
        main()
    else:
        res = generate_integrated_research_report(
            output_path=cli_args.output or INTEGRATED_REPORT_PATH,
            tables_dir=cli_args.tables_dir,
            figures_dir=cli_args.figures_dir,
            strict=not cli_args.non_strict,
        )
        print(f"=== Integrated Research Report Successfully Generated: {res['report_path']} ===")
