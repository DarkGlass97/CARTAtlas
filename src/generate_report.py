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
    APPROVED_TARGET_GENES,
    CANONICAL_BCELL_STAGES,
    FORMER_ALTERNATIVE_TARGETS,
    load_bcell_atlas,
    load_disease_panels,
    load_target_panels,
)
from src.provenance import (  # noqa: E402
    EVIDENCE_GAP_DISCLAIMER,
    get_git_commit_info,
    get_software_versions,
    load_dataset_manifest,
    record_analysis_provenance,
)
from src.validation import validate_csv_table, validate_markdown_tables  # noqa: E402


METADATA_PATH = Path("data/raw/ncbi_metadata.csv")
METRICS_PATH = Path("data/processed/genoqc_sequence_metrics.csv")
SUMMARY_PATH = Path("results/tables/genoqc_summary_statistics.csv")
REPORT_PATH = Path("results/reports/qc_report.md")
EXPECTED_TARGETS = {"CD19": 930, "MS4A1": 931, "CD22": 933}

INTEGRATED_REPORT_PATH = Path("results/reports/genoqc_cart_research_report.md")
THREE_TARGET_REPORT_PATH = Path("results/reports/cartatlas_three_target_scientific_report.md")
ARTIFACT_NOT_YET_GENERATED = "artifact_not_yet_generated"
PENDING_THREE_TARGET_REANALYSIS = "pending_three_target_reanalysis"
CLINICAL_NON_DECISION_DISCLAIMER = (
    "CARTAtlas is strictly for dry-lab research and educational use only and is not a "
    "clinical decision-support system."
)

INTEGRATED_REQUIRED_TABLES: dict[str, str] = {
    "atlas_summary": "bcell_development_atlas_summary.csv",
    "disease_summary": "disease_expression_summary.csv",
    "coexpression_summary": "phase5_coexpression_summary.csv",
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
    "fig07_coexpression": "07_target_coexpression_combinations.png",
    "fig08_antigen_escape": "08_antigen_escape_analysis.png",
    "fig09_safety_tme": "09_safety_and_tme_context.png",
}

LEGACY_ELEVEN_TARGET_ARTIFACTS: tuple[str, ...] = (
    "genoqc_all_surface_summary_statistics.csv",
    "target_discovery_evidence_matrix.csv",
    "target_discovery_evidence_matrix.json",
    "target_discovery_provenance.json",
    "06_target_discovery_matrix.png",
)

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
        formatted_vals = []
        for col, val in zip(df.columns, row.tolist()):
            if pd.isna(val):
                cell = "—"
            elif isinstance(val, float) and val.is_integer() and col.endswith("_bp"):
                cell = str(int(val))
            elif isinstance(val, float):
                cell = f"{val:.4g}"
            else:
                cell = str(val)
            cell = cell.replace("|", "/").replace("\n", " ").strip()
            formatted_vals.append(cell)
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


def _detect_out_of_scope_genes(df: pd.DataFrame) -> list[str]:
    """Return sorted out-of-scope gene symbols if a table contains genes outside CD19/MS4A1/CD22."""
    allowed = set(APPROVED_TARGET_GENES)
    found: set[str] = set()
    for col in ("gene_symbol", "target_symbol", "target_a", "target_b"):
        if col in df.columns:
            vals = df[col].dropna().astype(str).str.strip().tolist()
            found.update(v for v in vals if v and v not in allowed)
    if "targets_json" in df.columns:
        for raw in df["targets_json"].dropna().astype(str).tolist():
            try:
                parsed = json.loads(raw)
                if isinstance(parsed, list):
                    found.update(str(v).strip() for v in parsed if str(v).strip() not in allowed)
            except json.JSONDecodeError:
                pass
    return sorted(found)


def _load_integrated_artifacts(
    tables_dir: Path,
    figures_dir: Path,
    strict: bool,
) -> dict[str, Any]:
    missing_artifacts: list[str] = []
    legacy_excluded: dict[str, dict[str, Any]] = {}
    validated_tables: list[str] = []
    loaded: dict[str, Any] = {}

    for key, filename in INTEGRATED_REQUIRED_TABLES.items():
        path = tables_dir / filename
        if not path.exists():
            missing_artifacts.append(filename)
            loaded[key] = None
            continue
        if path.suffix.lower() == ".json":
            loaded[key] = json.loads(path.read_text(encoding="utf-8"))
            validated_tables.append(filename)
        else:
            df = pd.read_csv(path)
            out_of_scope = _detect_out_of_scope_genes(df)
            if out_of_scope:
                legacy_excluded[filename] = {
                    "key": key,
                    "reason": f"contains_out_of_scope_genes: {out_of_scope}",
                }
                missing_artifacts.append(f"{filename} ({PENDING_THREE_TARGET_REANALYSIS})")
                loaded[key] = None
            else:
                loaded[key] = df
                validated_tables.append(filename)

    for legacy_name in LEGACY_ELEVEN_TARGET_ARTIFACTS:
        if (tables_dir / legacy_name).exists() or (figures_dir / legacy_name).exists():
            legacy_excluded.setdefault(
                legacy_name,
                {
                    "key": "retired_legacy_artifact",
                    "reason": "former_11_target_or_alternative_discovery_output",
                },
            )

    if strict and missing_artifacts:
        raise FileNotFoundError(
            "Cannot generate integrated report in strict=True mode; missing or legacy-excluded "
            f"3-target phase artifacts in '{tables_dir}': {missing_artifacts}."
        )

    for opt_key, opt_filename in INTEGRATED_OPTIONAL_TABLES.items():
        opt_path = tables_dir / opt_filename
        if not opt_path.exists():
            loaded[opt_key] = None
            continue
        opt_df = pd.read_csv(opt_path)
        out_of_scope = _detect_out_of_scope_genes(opt_df)
        if out_of_scope:
            legacy_excluded[opt_filename] = {
                "key": opt_key,
                "reason": f"contains_out_of_scope_genes: {out_of_scope}",
            }
            loaded[opt_key] = None
        else:
            loaded[opt_key] = opt_df
            validated_tables.append(opt_filename)

    provenance_records: dict[str, dict[str, Any]] = {}
    if tables_dir.exists():
        for prov_file in sorted(tables_dir.glob("*_provenance.json")):
            if prov_file.name == "target_discovery_provenance.json":
                continue
            try:
                provenance_records[prov_file.name] = json.loads(
                    prov_file.read_text(encoding="utf-8")
                )
            except json.JSONDecodeError:
                pass

    figures_status: dict[str, str | None] = {}
    for fig_key, fig_name in INTEGRATED_EXPECTED_FIGURES.items():
        fig_path = figures_dir / fig_name
        # If the corresponding table was excluded as legacy 11-target, do not attach the legacy figure
        table_excluded = any(
            info.get("key", "").startswith(fig_key.split("_", 1)[1][:4])
            for info in legacy_excluded.values()
        )
        figures_status[fig_key] = str(fig_path) if (fig_path.exists() and not table_excluded) else None

    return {
        "tables": loaded,
        "missing_artifacts": missing_artifacts,
        "validated_tables": validated_tables,
        "legacy_excluded_artifacts": legacy_excluded,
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
        rna_cols_2 = [
            c
            for c in (
                "source_dataset",
                "anatomical_compartment",
                "tissue_origin",
                "age_group",
                "stage",
                "gene_symbol",
                "donor_count",
                "statistical_estimate_scope",
                "cell_count",
                "rna_mean_expression",
                "rna_pct_expressing",
            )
            if c in surf_sub.columns
        ]
        prot_cols_2 = [
            c
            for c in (
                "source_dataset",
                "tissue_origin",
                "age_group",
                "stage",
                "gene_symbol",
                "donor_count",
                "measured_protein_available",
                "surface_protein_abundance",
                "surface_protein_source",
                "curated_literature_note",
            )
            if c in surf_sub.columns
        ]
        atlas_rna_display = surf_sub[rna_cols_2]
        atlas_prot_display = surf_sub[prot_cols_2]
        sec2_body = (
            f"- **Sampled Stages:** {sampled_atlas['stage'].nunique()} of {len(CANONICAL_BCELL_STAGES)} canonical stages; "
            f"**Compartments:** {', '.join(compartments) or '—'}.\n"
            f"- **Unsampled Stages (`not_sampled_in_dataset`):** {', '.join(unsampled_atlas_stages) if unsampled_atlas_stages else 'None'}.\n"
            f"- **Surface Protein Rows Marked `unavailable_in_dataset`:** {atlas_missing_protein_count}.\n\n"
            "**2.1 Developmental RNA Expression Trajectory (Stratified by Dataset, Tissue, Age Group, Donor):**\n"
            f"{_format_df_for_markdown(atlas_rna_display, max_rows=18)}\n\n"
            "**2.2 Measured Surface Protein Evidence (CITE-seq ADT Only; Strictly Separate from RNA):**\n"
            f"{_format_df_for_markdown(atlas_prot_display, max_rows=18)}\n\n"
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

    # Section 4: Artifact Status Classification (Current Validated vs. Legacy Excluded vs. Pending)
    validated_list = artifacts.get("validated_tables", [])
    legacy_excluded = artifacts.get("legacy_excluded_artifacts", {})
    sec4_lines = [
        f"- **Strict Three-Target Scope:** `{', '.join(APPROVED_TARGET_GENES)}` (alternative-target discovery outputs retired).",
        f"- **Current Validated Outputs (Tables):** {validated_list if validated_list else 'None in active tables directory (see `results/tables/genoqc_summary_statistics.csv` for primary 3-target QC)'}.",
        f"- **Legacy Outputs (Preserved Historically, Excluded from Report):** {sorted(legacy_excluded.keys()) if legacy_excluded else 'None detected'}.",
        f"- **Pending Analyses (Awaiting 3-Target Re-Execution):** {missing_artifacts if missing_artifacts else 'None'}.",
    ]
    sec4_body = "\n".join(sec4_lines)

    # Section 5: Single-Cell Co-Expression & Combination Analysis
    coexp_df = tables.get("coexpression_summary")
    if coexp_df is None:
        sec5_body = (
            f"Status: `{ARTIFACT_NOT_YET_GENERATED}` (`{INTEGRATED_REQUIRED_TABLES['coexpression_summary']}`).\n\n"
            f"{_figure_line(figures.get('fig07_coexpression'), 'Figure 7', INTEGRATED_EXPECTED_FIGURES['fig07_coexpression'])}"
        )
    else:
        wanted_coexp_cols = [
            "disease",
            "stratum_label",
            "sorting_fraction",
            "selection_bias_status",
            "combination_label",
            "detection_basis",
            "detection_threshold",
            "donor_count",
            "fraction_cells_all_targets_rna_detected_mean",
            "fraction_cells_no_target_rna_detected_mean",
            "fraction_cells_any_target_rna_detected_mean",
        ]
        avail_coexp_cols = [c for c in wanted_coexp_cols if c in coexp_df.columns]
        coexp_display = coexp_df[avail_coexp_cols] if avail_coexp_cols else coexp_df
        sec5_body = (
            "Single-cell co-expression quantifies donor-level RNA detection combinations across `CD19`, `MS4A1`, and `CD22` "
            "(all targets detected, single-target only, no target detected, and any target detected) while keeping sorting fractions separate. "
            "RNA detection does not prove surface antigen positivity, RNA non-detection does not prove antigen loss, "
            "and dual-target CAR superiority cannot be inferred from RNA alone.\n\n"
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
                    "alphagenome_model_version",
                    "alphagenome_atlas_release",
                    "alphagenome_sdk_version",
                    "avi_variants_scored",
                    "avi_splice_max_phred",
                    "avi_regulatory_max_phred",
                    "avi_top_modality",
                    "avi_top_variant",
                    "variant_origin_class",
                    "evidence_classification",
                    "evidence_category",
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
                "Separated strictly across three evidence categories: (1) `observed_transcript_variation`, "
                "(2) `predicted_structural_or_regulatory_impact` (`predicted_in_silico_variant_impact`), and "
                "(3) `experimentally_demonstrated_antigen_escape` (citation-gated). All AlphaMissense/AVI entries are "
                "theoretically enumerated variants (not observed human/tumour variants) under `alphagenome==2.1.0`. "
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
            rna_s_cols = [
                c
                for c in (
                    "target_symbol",
                    "tissue",
                    "gtex_rna_status",
                    "gtex_rna_tpm",
                    "non_bcell_liability_flag",
                )
                if c in safety_df.columns
            ]
            prot_s_cols = [
                c
                for c in (
                    "target_symbol",
                    "tissue",
                    "cell_types_evaluated",
                    "hpa_protein_status",
                    "hpa_protein_level",
                    "hpa_reliability",
                    "hpa_source_release",
                    "missing_data_status",
                )
                if c in safety_df.columns
            ]
            parts_7.append(
                f"**7.1 Normal Tissue RNA Expression (`tissue_not_sampled` tissues: {len(unsampled_normal_tissues)}):**\n"
                + _format_df_for_markdown(safety_df[rna_s_cols], max_rows=18)
            )
            parts_7.append(
                f"**7.2 Normal Tissue Protein IHC Profile (`missing_protein_evidence` rows: {safety_missing_protein_count}):**\n"
                + _format_df_for_markdown(safety_df[prot_s_cols], max_rows=18)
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
        f"- **Report Generation Mode:** `strict={strict}` | **Pending / Missing 3-Target Artifacts:** {missing_artifacts if missing_artifacts else 'None'}",
        f"- **Legacy 11-Target Artifacts Excluded:** {sorted(legacy_excluded.keys()) if legacy_excluded else 'None'}",
        f"- **Atlas Unsampled Stages (`not_sampled_in_dataset`):** {unsampled_atlas_stages if unsampled_atlas_stages else 'None reported or atlas not loaded'}",
        f"- **Atlas Rows Missing Surface Protein:** {atlas_missing_protein_count}",
        f"- **Safety Rows Missing HPA Protein Evidence:** {safety_missing_protein_count} | **Unsampled Normal Tissues:** {unsampled_normal_tissues if unsampled_normal_tissues else 'None reported or safety table not loaded'}",
        f"- **Runtime Python:** `{platform.python_version()}` | **Tables Directory:** `{artifacts['tables_dir']}` | **Figures Directory:** `{artifacts['figures_dir']}`",
    ]

    repro_block = """```bash
# Run deterministic offline test suite across Phases 1-8
conda run -n bioinfo python -m unittest discover -s tests -v

# Phase 1: Reference sequence acquisition (NCBI RefSeq MANE Select: strictly 3 approved targets)
conda run -n bioinfo python src/fetch_ncbi_data.py --panel primary
conda run -n bioinfo python src/genoqc.py --panel primary
conda run -n bioinfo python src/visualize.py

# Phase 2: Normal human B-cell development reference atlas (CD19, MS4A1, CD22)
conda run -n bioinfo python src/development_atlas.py --h5ad <atlas.h5ad> --generate-figure

# Phase 3: Disease-stratified analyses (LBCL, MCL, R/R B-ALL; CD19, MS4A1, CD22)
conda run -n bioinfo python src/disease_analysis.py --disease LBCL --h5ad <lbcl.h5ad> --dataset-accession GSE182434 --generate-figure

# Phase 5: Single-cell co-expression & combination profiling (CD19, MS4A1, CD22)
conda run -n bioinfo python src/coexpression.py --disease LBCL --h5ad <lbcl.h5ad> --dataset-accession GSE182434 --generate-figure

# Phase 6: Antigen escape, transcript integrity, AlphaMissense & AlphaGenome AVI (CD19, MS4A1, CD22)
conda run -n bioinfo python src/antigen_escape.py --transcript-qc-csv results/tables/antigen_escape_transcript_qc.csv --disease "R/R B-ALL" --h5ad <ball.h5ad> --dataset-accession GSE130116 --alphamissense-csv data/raw/reference/alphamissense_surface_targets.csv --alphagenome-avi-csv data/raw/reference/alphagenome_avi_surface_targets.csv --generate-figure

# Phase 7: Normal tissue safety & TME / CAR-T context (CD19, MS4A1, CD22)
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

## 4. Artifact Status Classification (Current Validated vs. Legacy vs. Pending)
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
            for fname in artifacts.get("validated_tables", [])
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
        "validated_tables": artifacts.get("validated_tables", []),
        "legacy_excluded_artifacts": artifacts.get("legacy_excluded_artifacts", {}),
        "strict": strict,
        "report_content": report_content,
    }


def generate_three_target_scientific_report(
    *,
    output_path: Path | str | None = None,
    processed_dir: Path | str = PROJECT_ROOT / "data" / "processed",
    tables_dir: Path | str = PROJECT_ROOT / "results" / "tables",
    figures_dir: Path | str = PROJECT_ROOT / "results" / "figures",
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """
    Generate the revised 12-section Phase 8 scientific report strictly from validated
    3-target outputs (CD19, MS4A1 [CD20], CD22) and Phase 8 figures.
    """
    out_path = Path(output_path) if output_path is not None else THREE_TARGET_REPORT_PATH
    p_dir = Path(processed_dir)
    t_dir = Path(tables_dir)
    f_dir = Path(figures_dir)
    cfg_dir = Path(config_dir) if config_dir is not None else PROJECT_ROOT / "config"

    table_paths = {
        "seq_qc": p_dir / "genoqc_sequence_metrics.csv",
        "lbcl_desc": t_dir / "phase4_lbcl_descriptive_summary.csv",
        "mcl_ebayes": t_dir / "phase4_mcl_microarray_ebayes.csv",
        "ball_deseq2": t_dir / "phase4_rr_ball_paired_pseudobulk_stats.csv",
        "ball_pb_counts": t_dir / "phase4_rr_ball_pseudobulk_counts.csv",
        "ball_shifts": t_dir / "phase4_antigen_escape_treatment_shifts.csv",
        "rna_det": t_dir / "phase5_rna_detection_summary.csv",
        "coexp": t_dir / "phase5_coexpression_summary.csv",
        "sensitivity": t_dir / "phase5_depth_and_threshold_sensitivity.csv",
        "dev_rna": t_dir / "phase6_bcell_development_rna_summary.csv",
        "dev_prot": t_dir / "phase6_bcell_development_protein_summary.csv",
        "gse132509_eval": t_dir / "phase6_gse132509_pediatric_evaluation.csv",
        "safety_profile": t_dir / "phase6_safety_normal_tissue_profile.csv",
        "safety_prot": t_dir / "phase6_safety_normal_tissue_protein_hpa_v26.csv",
        "tx_qc": t_dir / "phase7_transcript_integrity_qc.csv",
        "am_audit": t_dir / "phase7_alphamissense_total_audit.csv",
        "var_summary": t_dir / "phase7_variant_impact_summary.csv",
    }

    loaded: dict[str, pd.DataFrame] = {}
    for key, tpath in table_paths.items():
        validate_csv_table(tpath, allow_legacy_audit=(key == "am_audit"))
        loaded[key] = pd.read_csv(tpath)

    manifest_cfg = load_dataset_manifest(cfg_root := cfg_dir / "dataset_manifest.yaml")
    git_info = get_git_commit_info()
    sw_info = get_software_versions()
    report_date = datetime.now().strftime("%Y-%m-%d")

    seq_disp = loaded["seq_qc"][
        [
            "gene_symbol",
            "target_antigen",
            "accession_version",
            "sequence_type",
            "transcript_status",
            "protein_accession_version",
            "protein_comparison_status",
            "sequence_length_bp",
            "GC_percentage",
            "valid_nucleotide_percentage",
            "cds_valid_orf",
            "translated_protein_length_aa",
        ]
    ]

    ds_rows = []
    for acc_id, ds in manifest_cfg["datasets"].items():
        ds_rows.append(
            {
                "accession_id": acc_id,
                "disease": ds["disease_annotation"],
                "inclusion_status": ds["inclusion_status"],
                "sample_count": ds["sample_count"],
                "cell_count": ds["cell_count"],
                "sorting_enrichment_protocol": ds["sorting_enrichment_protocol"],
                "processing_method": ds["processing_method"],
            }
        )
    ds_df = pd.DataFrame(ds_rows)

    dev_sampled = loaded["dev_rna"][loaded["dev_rna"]["sampling_status"] == "sampled"][
        [
            "source_dataset",
            "tissue_origin",
            "age_group",
            "stage",
            "gene_symbol",
            "donor_count",
            "statistical_estimate_scope",
            "population_level_estimate_permitted",
            "total_cells",
            "donor_level_detection_fraction_mean",
            "rna_mean_expression",
        ]
    ]
    dev_unsampled = sorted(
        set(CANONICAL_BCELL_STAGES)
        - set(loaded["dev_rna"][loaded["dev_rna"]["sampling_status"] == "sampled"]["stage"].unique())
    )

    lbcl_det_main = loaded["rna_det"][
        (loaded["rna_det"]["disease"] == "LBCL")
        & (loaded["rna_det"]["detection_basis"] == "raw_counts")
        & (loaded["rna_det"]["detection_threshold"] == 0.0)
    ][
        [
            "subtype",
            "sorting_fraction",
            "selection_bias_status",
            "gene_symbol",
            "donor_count",
            "total_cells",
            "detected_cells_total",
            "donor_level_detection_fraction_mean",
            "mean_normalized_expression_mean",
        ]
    ]

    mcl_disp = loaded["mcl_ebayes"][
        [
            "testing_family",
            "group_a",
            "group_b",
            "gene_symbol",
            "n_biological_a",
            "n_biological_b",
            "group_a_mean",
            "group_b_mean",
            "log2_fold_change",
            "effect_size",
            "p_value",
            "fdr_bh",
            "statistical_method",
        ]
    ]

    ball_disp = loaded["ball_deseq2"][
        [
            "gene_symbol",
            "n_biological_a",
            "paired_sample_size",
            "group_a_mean",
            "group_b_mean",
            "log2_fold_change",
            "ci_95_lower",
            "ci_95_upper",
            "p_value",
            "fdr_bh",
            "statistical_method",
        ]
    ]
    ball_det = loaded["rna_det"][
        (loaded["rna_det"]["disease"] == "R/R B-ALL")
        & (loaded["rna_det"]["detection_basis"] == "raw_counts")
        & (loaded["rna_det"]["detection_threshold"] == 0.0)
    ][
        [
            "subtype",
            "treatment_status",
            "sorting_fraction",
            "gene_symbol",
            "donor_count",
            "total_cells",
            "donor_level_detection_fraction_mean",
            "mean_normalized_expression_mean",
        ]
    ]

    coexp_main = loaded["coexp"][loaded["coexp"]["detection_threshold"] == 0.0][
        [
            "disease",
            "subtype",
            "treatment_status",
            "sorting_fraction",
            "selection_bias_status",
            "combination_label",
            "donor_count",
            "total_cells",
            "fraction_cells_all_targets_rna_detected_mean",
            "fraction_cells_target_a_only_rna_detected_mean",
            "fraction_cells_target_b_only_rna_detected_mean",
            "fraction_cells_no_target_rna_detected_mean",
            "fraction_cells_any_target_rna_detected_mean",
        ]
    ]

    tx_disp = loaded["tx_qc"][
        [
            "target_symbol",
            "transcript_accession",
            "protein_accession",
            "mrna_length_bp",
            "cds_length_bp",
            "utr5_length_bp",
            "utr3_length_bp",
            "cds_valid_orf",
            "translated_protein_length_aa",
            "tumor_specific_variation_inferred",
            "evidence_category",
        ]
    ]
    var_disp = loaded["var_summary"][
        [
            "target_symbol",
            "total_scored_variants",
            "frac_likely_pathogenic",
            "median_am_score",
            "p90_am_score",
            "alphagenome_model_version",
            "alphagenome_sdk_version",
            "avi_variants_scored",
            "avi_max_phred",
            "avi_top_variant",
            "avi_top_modality",
            "is_observed_human_or_tumor_variant",
            "evidence_category",
        ]
    ]
    am_audit_sum = loaded["am_audit"][loaded["am_audit"]["audit_level"] == "cohort_sum"][
        [
            "target_symbol",
            "in_approved_three_target_scope",
            "protein_length_aa",
            "table_total_scored_variants",
            "per_variant_record_count",
            "matches_19x_rule",
            "audit_note",
        ]
    ]

    safety_core_tissues = [
        "brain_cortex",
        "heart_left_ventricle",
        "lung",
        "liver",
        "kidney_cortex",
        "colon_transverse",
        "bone_marrow",
        "spleen",
        "lymph_node",
        "whole_blood",
        "ovary",
        "testis",
    ]
    safety_sub = loaded["safety_profile"][
        loaded["safety_profile"]["tissue"].isin(safety_core_tissues)
    ]
    safety_rna_disp = safety_sub[
        [
            "target_symbol",
            "tissue",
            "gtex_rna_status",
            "gtex_rna_tpm",
            "non_bcell_liability_flag",
        ]
    ]
    safety_prot_disp = safety_sub[
        [
            "target_symbol",
            "tissue",
            "hpa_protein_status",
            "hpa_protein_level",
            "hpa_reliability",
            "hpa_source_release",
            "cell_types_evaluated",
            "safety_inferred_from_missing_protein",
        ]
    ]
    n_missing_hpa = int((loaded["safety_profile"]["hpa_protein_status"] == "missing_protein_evidence").sum())

    # Build dynamic MCL & R/R B-ALL summary statistics from validated tables (CRIT-03)
    def _mcl_row(fam: str, sym: str) -> pd.Series:
        sub = loaded["mcl_ebayes"][
            (loaded["mcl_ebayes"]["testing_family"] == fam)
            & (loaded["mcl_ebayes"]["gene_symbol"] == sym)
        ]
        if sub.empty:
            raise ValueError(f"Missing MCL eBayes row for family={fam!r}, gene={sym!r}.")
        return sub.iloc[0]

    mcl_all_cd19 = _mcl_row("mcl_vs_all_normal_controls", "CD19")
    mcl_ln_cd19 = _mcl_row("mcl_vs_normal_lymph_node", "CD19")
    mcl_ton_cd19 = _mcl_row("mcl_vs_reactive_tonsil", "CD19")
    mcl_all_ms4a1 = _mcl_row("mcl_vs_all_normal_controls", "MS4A1")
    mcl_all_cd22 = _mcl_row("mcl_vs_all_normal_controls", "CD22")
    mcl_ln_ms4a1 = _mcl_row("mcl_vs_normal_lymph_node", "MS4A1")
    mcl_ton_ms4a1 = _mcl_row("mcl_vs_reactive_tonsil", "MS4A1")
    mcl_ln_cd22 = _mcl_row("mcl_vs_normal_lymph_node", "CD22")
    mcl_ton_cd22 = _mcl_row("mcl_vs_reactive_tonsil", "CD22")

    mcl_df_prior = float(mcl_all_cd19["df_prior"])
    mcl_note_str = str(mcl_all_cd19.get("note", f"Smyth empirical Bayes prior d0={mcl_df_prior:.2f}"))
    mcl_min_mean = float(
        min(
            loaded["mcl_ebayes"]["group_a_mean"].min(),
            loaded["mcl_ebayes"]["group_b_mean"].min(),
        )
    )
    mcl_max_mean = float(
        max(
            loaded["mcl_ebayes"]["group_a_mean"].max(),
            loaded["mcl_ebayes"]["group_b_mean"].max(),
        )
    )
    mcl_method_str = str(mcl_all_cd19["statistical_method"])

    def _ball_row(sym: str) -> pd.Series:
        sub = loaded["ball_deseq2"][loaded["ball_deseq2"]["gene_symbol"] == sym]
        if sub.empty:
            raise ValueError(f"Missing R/R B-ALL paired DESeq2 row for gene={sym!r}.")
        return sub.iloc[0]

    ball_cd19 = _ball_row("CD19")
    ball_ms4a1 = _ball_row("MS4A1")
    ball_cd22 = _ball_row("CD22")

    report_text = f"""# CARTAtlas — Validated Three-Target Scientific Report (`CD19`, `MS4A1` [CD20], `CD22`)

**Project:** CARTAtlas  
**Repository:** https://github.com/DarkGlass97/CARTAtlas  
**Report Date:** {report_date}  
**Git Commit:** `{git_info['git_commit']}` | **Python:** `{sw_info['python']}` | **R/limma Environment:** `{sw_info['r_limma_environment']}`

> **Mandatory Scientific & Epistemic Disclaimers:**  
> 1. {CLINICAL_NON_DECISION_DISCLAIMER}  
> 2. {EVIDENCE_GAP_DISCLAIMER}.  
> 3. Single-cell RNA co-detection does **not** prove surface protein co-expression or clinical superiority of dual-target CAR-T constructs.  
> 4. Computational variant predictions (`AlphaMissense`, `AlphaGenome AVI`) reflect theoretically enumerated substitutions/SNVs (`predicted_structural_or_regulatory_impact`), **not** observed patient tumour variants or experimentally demonstrated antigen escape.

---

## Abstract

CARTAtlas is a 100% dry-lab *Homo sapiens* (`tax_id: 9606`, `GRCh38`) computational atlas evaluating the three canonical CAR-T surface targets—`CD19`, `MS4A1` (`CD20`), and `CD22`—across Large B-Cell Lymphoma (`LBCL`), Mantle Cell Lymphoma (`MCL`), and Relapsed/Refractory B-Cell Precursor Acute Lymphoblastic Leukemia (`R/R B-ALL`), alongside normal human B-cell development and off-tumour tissue safety references. Across primary analyses, CARTAtlas integrates **`31,426` independent primary single cells** (`28,073` `GSE130116` B-ALL B-lineage cells + `3,353` `GSE182434` DLBCL malignant B cells) and **`52` independent primary donors/bulk samples** (`4` LBCL, `11` B-ALL/healthy BM, `37` `GSE32018` MCL/control bulk microarrays), complemented by Stage 4 cohorts totaling **`280,874` single cells** across all active tables (including `25,042` overlapping `GSE153358` cells). Normal B-cell references span `3,507` `Jardine 2021` fetal BM B-lineage cells (RNA + CITE-seq ADT) and `25,728` `King 2021` tonsil B cells (RNA only) in `results/phase9c_normal_bcell_atlas/`. All `3` MANE Select mRNA/CDS pairs pass `100%` `EXACT_MATCH` sequence QC, accompanied by `32,300` theoretically enumerated `AlphaMissense` substitutions and `9,000` `AlphaGenome AVI` SNVs.

## Background

CAR-T cell therapy has transformed outcomes in relapsed/refractory B-cell malignancies, yet target antigen heterogeneity, lineage-restricted normal B-cell aplasia, and post-treatment antigen modulation motivate systematic cross-disease comparison (`docs/release/stage2_clinical_evidence_table.csv`):

- **LBCL / DLBCL:** `CD19`-directed CAR-T products (`axi-cel`, `tisa-cel`, `liso-cel`; e.g., Neelapu et al. *NEJM* 2017 `PMID: 29226797`, Abramson et al. *Lancet* 2020 `PMID: 32888407`) are FDA-approved; `MS4A1` (`CD20`, e.g., tandem `CD20-CD19` CAR-T, Tong et al. *Blood* 2020 `PMID: 32556247`, `NCT03097770`) and `CD22` (Frank et al. *Lancet* 2024 `PMID: 38996463`, `NCT06340737`) have clinical trial evidence.
- **MCL:** `CD19`-directed `brexu-cel` (`ZUMA-2`, Wang et al. *NEJM* 2020 `PMID: 32242358`) and `liso-cel` are FDA-approved; `MS4A1` (`CD20`) has tandem `CD19/CD20` B-NHL evidence (`PMID: 32556247`, `NCT03097770`); `CD22` trial activity includes `NCT06340737`.
- **R/R B-ALL:** `CD19`-directed `tisa-cel` (`ELIANA`, Maude et al. *NEJM* 2018 `PMID: 29385370`), `brexu-cel`, and `obe-cel` (`FELIX`, Roddie et al. *NEJM* 2024 `PMID: 39602653`) are FDA-approved; `CD22` CAR-T is clinically active (`Shah et al. J Clin Oncol 2020 PMID: 32286905`, `NCT06559189`); `MS4A1` (`CD20`) is investigational in tandem constructs (`NCT03097770`).

---

## 1. Research scope and governance

- **Strict Organism & Genome Scope:** *Homo sapiens* (`tax_id: 9606`), reference genome build `GRCh38`.
- **Strict Analytical Target Panel:** `CD19` (Gene ID `930`, UniProt `P15391`), `MS4A1` / CD20 (Gene ID `931`, UniProt `P11836`), and `CD22` (Gene ID `933`, UniProt `P20273`) **only**. All former alternative targets and intracellular/lineage-marker panels were retired in Phase 1 and are blocked by fail-fast validation (`src/panels.py`, `src/validation.py`).
- **Approved B-Cell Malignancy Scope:** Large B-Cell Lymphoma (`LBCL`), Mantle Cell Lymphoma (`MCL`), and Relapsed/Refractory B-Cell Precursor Acute Lymphoblastic Leukemia (`R/R B-ALL`).
- **Evidence Governance:** RNA transcript detection (`counts > 0`), measured CITE-seq surface protein (`Jardine_2021` `CD19`, `CD20`/`MS4A1`, `CD22` ADT present; absent in `King_2021` and primary disease cohorts `GSE182434`/`GSE32018`/`GSE130116`), HPA v26.0 protein IHC, observed transcript variation, *in silico* variant predictions, and experimentally demonstrated escape (requires verifiable citation) are strictly separated in code, tables, figures, and this report.

---

## 2. Reference sequence QC

Curated NCBI RefSeq **MANE Select** mRNA and CDS records for `CD19`, `MS4A1`, and `CD22` pass 100.0% valid `A/T/G/C` nucleotide completeness, canonical `ATG` start codons, multiples-of-3 CDS frame, terminal stop codons, zero internal stop codons, and 100% (`EXACT_MATCH`) amino acid identity vs. RefSeq `NP_` sequences (`src/genoqc.py`, `src/antigen_escape.py`).

{dataframe_to_markdown(seq_disp)}

- ![Figure 1: Sequence Length Comparison](../figures/phase8_01_sequence_length_comparison.png)
- ![Figure 2: GC Percentage Comparison](../figures/phase8_02_gc_percentage_comparison.png)
- ![Figure 3: Nucleotide Base Composition QC](../figures/phase8_03_nucleotide_composition_qc.png)

---

## 3. Source dataset and preprocessing methodology

Every primary cohort and normal developmental/safety reference is registered in `config/dataset_manifest.yaml` with accession verification, sorting/enrichment metadata, inclusion status, and SHA-256 verification. Accession-specific preprocessing adapters (`src/preprocessing/scrna_adapters.py`, `src/preprocessing/microarray_adapter.py`, `src/preprocessing/stage4_complementary_adapters.py`) preserve unmodified raw count matrices separately from normalized layers, preserve GEO log2 ratios for Agilent microarrays, and enforce `GSE184031` exclusion from malignant B-cell quantification (`CD19`-depleted TME-only cohort).

{dataframe_to_markdown(ds_df)}

> **Retained Active Cell Counts vs. Raw GEO Cohort Totals:** `GSE182434` retains `3,353` malignant B cells (plus `20` Tonsil `T2` Plasma Cells in Phase 6) out of `28,416` raw cells; `GSE130116` retains `28,073` B-lineage cells (`18,881` in Phase 4 paired Diagnosis+Relapse pseudobulk) out of `159,703` raw cells; `GSE132509` retains `33,236` analyzed cells (`26,339` diagnosis B-ALL + `6,897` healthy pediatric `PBMMC`, with `5,686` `PRE-T` cells excluded from the `38,922` raw total). See `docs/release/COUNT_RECONCILIATION.md` for full reconciliation.

---

## 4. B-cell developmental expression

Normal human B-cell expression is strictly stratified by `(source_dataset, tissue_origin, age_group, sorting_fraction, stage, donor_id)` without pooling fetal bone marrow (`Jardine_2021_Fetal_BM`) with pediatric tonsil (`King_2021_Tonsil`) or single-donor adult FACS tonsil control (`GSE182434_Tonsil_T2`, `n=20` Plasma Cells). **Zero-loss developmental reference:** `results/phase9c_normal_bcell_atlas/` preserves all `3,507` `Jardine_2021_Fetal_BM` B-lineage cells and `25,728` `King_2021_Tonsil` cells (`29,235` combined). The Phase 6 canonical 12-stage projection below (`phase6_bcell_development_rna_summary.csv` and Figure 4) uses `unknown_stage_policy="exclude"`, which retains `1,018` Jardine cells, `24,940` King cells, and `20` `GSE182434_Tonsil_T2` Plasma Cells while dropping `2,489` Jardine (`Pre-Pro-B`, `Pre-B (unsplit)`) and `788` King (`Pre-GC`, `Pre-PB`) cells. Four canonical stages (`{', '.join(dev_unsampled)}`) remain `not_sampled_in_dataset`. Single-donor and pooled-donor strata (`Jardine_2021_Fetal_BM`, `King_2021` 5-year and 9-year strata, `GSE182434_Tonsil_T2`) are explicitly labeled `single_donor_or_pooled_descriptive_only` (`population_level_estimate_permitted = False`). Measured CITE-seq ADT protein channels for `CD19`, `CD20` (`MS4A1`), and `CD22` are preserved in `Jardine_2021_Fetal_BM` (`measured_protein_available = True`, `surface_protein_source = cite_seq_adt`), whereas `King_2021_Tonsil` and `GSE182434_Tonsil_T2` lack ADT (`unavailable_in_dataset` / `not_measured_in_dataset`).

{dataframe_to_markdown(dev_sampled)}

**`GSE132509` Pediatric Reference Evaluation (`phase6_gse132509_pediatric_evaluation.csv`):**

{dataframe_to_markdown(loaded['gse132509_eval'][['dataset_accession', 'cohort_fraction', 'n_samples', 'inclusion_status', 'eligible_for_active_trajectory', 'paired_relapse_validation_cohort']])}

- ![Figure 4: Normal B-Cell Developmental Expression & Surface Protein Gap (Phase 6 12-stage subset: 1,018 Jardine, 24,940 King, 20 T2; 2,489 Jardine and 788 King cells excluded under unknown_stage_policy="exclude"; zero-loss atlas in results/phase9c_normal_bcell_atlas/)](../figures/phase8_04_bcell_development_atlas.png)

---

## 5. LBCL results

In `GSE182434` (`10x` scRNA-seq; `3,353` malignant B cells across `4` DLBCL donors: `3,323` `CD19+CD20+` [`2,498` ABC, `825` GCB] plus `30` `CD19-CD20-` [`28` ABC, `2` GCB]), tumour B cells were purified by **CD19+/CD20+ FACS sorting**. Accordingly, target RNA detection fractions are explicitly flagged as `selection_biased_cd19_cd20_enrichment` and cannot be interpreted as unbiased population-wide antigen positivity across unsorted LBCL cells.

{dataframe_to_markdown(lbcl_det_main)}

---

## 6. MCL results

In `GSE32018` (`GPL6480` Agilent 4x44K bulk microarray; `24` MCL tumours vs. `13` normal B-cell controls comprising `7` reactive lymph nodes and `6` reactive tonsils), the original values are normalized Agilent `log2` ratios (`log2_ratio_normalized`, group means `{mcl_min_mean:.2f}–{mcl_max_mean:.2f}`). Contrasts are computed cleanly as `mean(log2_ratio_MCL) - mean(log2_ratio_Control)` using `{mcl_method_str}` ({mcl_note_str}), without clipping or cross-platform pooling against scRNA-seq. Sensitivity contrasts vs. lymph node (`n=7`) vs. tonsil (`n=6`) demonstrate control-site dependence: `CD19` differs vs. tonsil (`log2FC = {float(mcl_ton_cd19['log2_fold_change']):+.2f}`, `FDR = {float(mcl_ton_cd19['fdr_bh']):.3f}`), vs. lymph node (`log2FC = {float(mcl_ln_cd19['log2_fold_change']):+.2f}`, `FDR = {float(mcl_ln_cd19['fdr_bh']):.3f}`), and vs. combined controls (`log2FC = {float(mcl_all_cd19['log2_fold_change']):+.2f}`, `FDR = {float(mcl_all_cd19['fdr_bh']):.3f}`); `MS4A1` (`all_ctrl log2FC = {float(mcl_all_ms4a1['log2_fold_change']):+.2f}`, `FDR = {float(mcl_all_ms4a1['fdr_bh']):.3f}`; `LN log2FC = {float(mcl_ln_ms4a1['log2_fold_change']):+.2f}`; `tonsil log2FC = {float(mcl_ton_ms4a1['log2_fold_change']):+.2f}`) and `CD22` (`all_ctrl log2FC = {float(mcl_all_cd22['log2_fold_change']):+.2f}`, `FDR = {float(mcl_all_cd22['fdr_bh']):.3f}`; `LN log2FC = {float(mcl_ln_cd22['log2_fold_change']):+.2f}`; `tonsil log2FC = {float(mcl_ton_cd22['log2_fold_change']):+.2f}`) are reported directly from the validated contrast table.

{dataframe_to_markdown(mcl_disp)}

---

## 7. R/R B-ALL longitudinal results

Metadata verification of `GSE130116` (`10x` scRNA-seq) identified **`n = {int(ball_cd19['paired_sample_size'])}` matched longitudinal patient pairs** (`ETV001–ETV005` `ETV6-RUNX1` and `PH001–PH002` `Ph+`) with paired `diagnosis` and `relapse` B-lineage raw count pseudobulks totaling **`18,881` cells** (`11,020` Diagnosis + `7,861` Relapse out of `28,073` B-lineage cells in `gse130116_rr_ball_bcells_reconstructed.h5ad`, excluding `6,528` Remission and `2,664` Healthy Control cells; sorted as a `1:5 CD19+ / CD19-CD45+` mixture, not `CD19`-only FACS). Paired `pydeseq2` Wald modeling (`~ patient_id + timepoint`) shows `CD19` RNA shift at relapse (`log2FC = {float(ball_cd19['log2_fold_change']):+.4f}`, 95% CI `[{float(ball_cd19['ci_95_lower']):.4f}, {float(ball_cd19['ci_95_upper']):.4f}]`, raw `p = {float(ball_cd19['p_value']):.4f}`, BH `FDR = {float(ball_cd19['fdr_bh']):.4f}`), while `MS4A1` (`log2FC = {float(ball_ms4a1['log2_fold_change']):+.4f}`, `FDR = {float(ball_ms4a1['fdr_bh']):.4f}`) and `CD22` (`log2FC = {float(ball_cd22['log2_fold_change']):+.4f}`, `FDR = {float(ball_cd22['fdr_bh']):.4f}`) show their respective longitudinal shifts.

{dataframe_to_markdown(ball_disp)}

Donor-level RNA detection (`raw_counts > 0`) across `R/R B-ALL` subtypes and timepoints (`phase5_rna_detection_summary.csv`):

{dataframe_to_markdown(ball_det)}

- ![Figure 5: Disease-Stratified Multi-Platform Target Profiles](../figures/phase8_05_disease_target_profiles.png)

---

## 8. Single-cell RNA co-detection

Same-cell RNA co-detection metrics across `CD19 + MS4A1`, `CD19 + CD22`, `MS4A1 + CD22`, and `CD19 + MS4A1 + CD22` (`raw_counts > 0`) are aggregated with equal weight per donor (`surface_protein_coexpression_inferred = False`, `dual_target_superiority_proven = False`). In `R/R B-ALL` (`GSE130116`), detection depends strongly on sequencing depth and UMI threshold (`phase5_depth_and_threshold_sensitivity.csv`; Spearman `r` up to `0.56` between UMI depth and `MS4A1`/`CD22` detection), confirming that zero scRNA counts represent technical dropout sensitivity rather than proven antigen loss.

{dataframe_to_markdown(coexp_main)}

- ![Figure 7: Single-Cell RNA Co-Detection Across Approved Targets](../figures/phase8_07_target_coexpression_combinations.png)

---

## 9. Antigen escape and variant evidence

Transcript integrity, AlphaMissense (`AlphaMissense_v1_AFDB_v4`), and AlphaGenome (`AlphaGenome 1 (AG1 / v1)`, Atlas `GENCODE v46 / GRCh38`, pinned SDK `alphagenome==2.1.0`) outputs are organized under three strict evidence categories:
1. `observed_transcript_variation` (none observed directly from canonical MANE Select FASTA alone; `tumor_specific_variation_inferred = False`).
2. `predicted_structural_or_regulatory_impact` (`32,300` theoretically enumerated single amino acid substitutions from EBI AlphaFold DB across `CD19`=`10,564`, `MS4A1`=`5,643`, `CD22`=`16,093`, plus `9,000` theoretically enumerated genomic SNVs scored via AlphaGenome Atlas AVI across promoter and ectodomain-junction windows).
3. `experimentally_demonstrated_antigen_escape` (reserved strictly for citation-validated experimental loss evidence; `0` variant-matrix entries qualify).

**9.1 Canonical MANE Select Boundary & ORF Verification (`phase7_transcript_integrity_qc.csv`):**

{dataframe_to_markdown(tx_disp)}

**9.2 AlphaMissense Variant Count Audit (`phase7_alphamissense_total_audit.csv`):**  
The legacy 11-target table totals **`82,593`** (`4,347` aa × `19`), resolving the `+5,000` discrepancy against the historical `77,593` figure; the active 3-target panel totals **`32,300`** (`1,700` aa × `19`).

{dataframe_to_markdown(am_audit_sum)}

**9.3 Per-Variant AlphaMissense & AlphaGenome AVI Summary (`phase7_variant_impact_summary.csv`):**

{dataframe_to_markdown(var_disp)}

> **AlphaGenome Window Disclosure (`MOD-02`):** Each gene's `3,000` `AlphaGenome AVI` SNVs (`9,000` total) saturate a **`1,000 bp` window** (`3` alternate alleles/bp) around the `GRCh38` transcript locus (`chr16:28931965-28932464` for `CD19`, `chr11:60455752-60456251` for `MS4A1`, `chr19:35331850-35332349` for `CD22`), rather than whole-gene saturation.

> **Method Distinction (`phase8_05` Panel C vs. `phase8_08` Panel B):** In Section 7 and Figure 5 (`phase8_05` Panel C), `phase4_rr_ball_paired_pseudobulk_stats.csv` reports the **primary** longitudinal differential test (`PyDESeq2` paired pseudobulk Wald on summed raw counts, `~ patient_id + timepoint`: `CD19 log2FC = -0.526`, `p = 0.054`, `FDR = 0.162`). In Figure 8 (`phase8_08` Panel B), `phase4_antigen_escape_treatment_shifts.csv` reports an **exploratory** paired *t*-test on donor-level mean `log1p` normalized expression (`exploratory_paired_t_log_expr`: `CD19 delta = -0.106`, `p = 0.179`, `FDR = 0.299`, `CD22 delta = +0.058`, `p = 0.243`, `FDR = 0.299`, `MS4A1 delta = +0.113`, `p = 0.299`, `FDR = 0.299`).

- ![Figure 8: Transcript Integrity & Exploratory Longitudinal Shifts](../figures/phase8_08_transcript_integrity_and_relapse_shifts.png)

---

## 10. Normal-tissue safety and limitations

Normal-tissue off-tumor risk separates **GTEx v10** median RNA expression (TPM; `9` locally curated measured tissues in `data/raw/reference/gtex_normal_tissue_tpm.csv`—remaining GTEx compartments are explicitly `tissue_not_sampled`) from live **Human Protein Atlas v26.0** cell-type-level IHC staining (`49` measured tissues; `{n_missing_hpa}` compartment rows lack HPA protein IHC and carry `safety_inferred_from_missing_protein = False`). In `HPA_v26`, non-B parenchyma in `brain_cortex`, `heart_left_ventricle`, `lung`, `liver`, and `kidney_cortex` stain `not detected` across all 3 targets (including `brain_cortex` `CD22` despite `9.331` TPM in bulk GTEx RNA), whereas `colon_transverse` (`Mucosal lymphoid cells:medium` for `CD19`/`MS4A1`), `appendix` (`Enterocytes - Microvilli:low` for `CD19`), `skin 1` (`MS4A1` `Melanocytes:medium`, `Keratinocytes:low`), `rectum` (`CD19`/`MS4A1` `low`), `ovary` (`Follicle cells:medium` for `CD22`), and `testis` (`Sertoli cells:medium` for `CD22`) show focal cell-type staining. Normal B-lineage depletion (Pro-B/Mature B aplasia and hypogammaglobulinemia) remains an expected on-target liability.

**10.1 Normal Tissue RNA (GTEx v10 Selected Compartments):**

{dataframe_to_markdown(safety_rna_disp)}

**10.2 Normal Tissue Protein IHC (Live HPA v26.0 Selected Compartments):**

{dataframe_to_markdown(safety_prot_disp)}

- ![Figure 9: Separated Normal Tissue RNA vs. HPA v26.0 IHC Profile](../figures/phase8_09_normal_tissue_safety.png)

---

## 11. Statistical limitations

1. **RNA ≠ Surface Protein:** Primary malignant cohorts (`GSE182434`, `GSE32018`, `GSE130116`) and `King_2021_Tonsil` lack matched surface-protein CITE-seq ADT; only `Jardine_2021_Fetal_BM` and complementary B-ALL cohort `GSE153358` provide measured CITE-seq ADT for `CD19`, `CD20`, and `CD22`. RNA drop-out and low detection never prove epitope loss.
2. **Sample Size, Single-Donor/Pooled Strata & Case Study Limits:** `GSE182434` GCB (`n=1` donor), `King_2021` ages 5/9 (`n=1` each), `GSE182434_Tonsil_T2` (`n=1`), and `Jardine_2021` (`donor_id='pooled'`) cannot support population-level variance estimation. `GSE153697` is strictly an `n=1` post-CAR-T descriptive case study. `GSE130116` paired DESeq2 (`n={int(ball_cd19['paired_sample_size'])}` patient pairs) has limited statistical power (`CD19` raw `p = {float(ball_cd19['p_value']):.4f}`, BH `FDR = {float(ball_cd19['fdr_bh']):.4f}`) and must not be overinterpreted as null evidence against clinical relapse escape.
3. **Sorting Bias, Absent Author Cell Labels & Platform Heterogeneity:** `GSE182434` is FACS-enriched for `CD19+CD20+` B cells; `GSE130116` mixes `CD19+` and `CD19-CD45+` blasts (`1:5`) and lacks author cell-type labels in GEO (B-lineage subset `28,073` cells is marker-verified); `GSE303064` lacks author cell-type labels (unsorted whole-sample detection only); `GSE32018` (`log2` ratio microarray) cannot be placed on the same numeric scale as scRNA-seq; and `Rscript`/`limma` is replaced by its Python Smyth empirical Bayes equivalent due to R not being installed in this runtime (`{sw_info['r_limma_environment']}`).
4. **In Silico Saturation Limits & GTEx Scope:** All `32,300` `AlphaMissense` substitutions and `9,000` `AlphaGenome` SNVs (`1,000 bp`/gene windows) are computationally enumerated (`is_observed_human_or_tumor_variant = False`) and do not establish tumour allele frequencies or CAR-T epitope escape. Local GTEx v10 RNA covers `9` measured tissues (`49` tissues in HPA v26.0 IHC).

---

## 12. Reproducibility and provenance

- **Code Version:** Git `{git_info['git_commit']}` (`branch={git_info['git_branch']}`, `dirty={git_info['git_dirty']}`)
- **Software Environment:** Python `{sw_info['python']}` | `biopython={sw_info['packages']['biopython']}` | `pandas={sw_info['packages']['pandas']}` | `scipy={sw_info['packages']['scipy']}` | `scanpy={sw_info['packages']['scanpy']}` | `anndata={sw_info['packages']['anndata']}` | `pydeseq2={sw_info['packages']['pydeseq2']}` | `alphagenome={sw_info['packages']['alphagenome']}` | `R/limma={sw_info['r_limma_environment']}`
- **Provenance Logs:** Portable repository-relative paths and SHA-256 checksums are recorded in `results/tables/phase4_statistics_provenance.json`, `results/tables/phase5_rna_detection_coexpression_provenance.json`, `results/tables/phase6_development_safety_provenance.json`, `results/tables/phase7_antigen_escape_provenance.json`, and `results/reports/{out_path.stem}_provenance.json`.
- **Offline Verification Command:** `MPLCONFIGDIR=/tmp/mpl python -m unittest discover -s tests -v`
- **Data Availability:** Reconstructed `.h5ad` matrices are excluded from Git via `.gitignore` and can be regenerated from public NCBI GEO (`GSE182434`, `GSE32018`, `GSE130116`, `GSE153358`, `GSE303064`, `GSE132509`, `GSE153697`), heiDATA (`10.11588/data/VRJUNV`), CELLxGENE / ArrayExpress (`E-MTAB-9003`), GTEx v10, HPA v26.0, EBI AlphaFold DB, and DeepMind AlphaGenome Atlas (`config/dataset_manifest.yaml`, `docs/release/stage5c_raw_source_inventory.csv`, `docs/LICENSING_AND_DATA_TERMS.md`).
- **Sources & Key References:** Morales et al. *Nature* 2022 (MANE Select); Steen et al. *Cancer Cell* 2021 (`GSE182434`, `PMID: 34597589`); Gómez-Abad et al. *Blood* 2011 (`GSE32018`, `PMID: 21937691`); Witkowski et al. *Cancer Cell* 2020 (`GSE130116`/`GSE153358`, `PMID: 32470390`); Jardine et al. *Nature* 2021 (`PMID: 34588693`); King et al. *Sci Immunol* 2021 (`PMID: 33579751`); Caron et al. *Sci Rep* 2020 (`GSE132509`, `PMID: 32415257`); Rabilloud et al. *Nat Commun* 2021 (`GSE153697`, `PMID: 33558546`); Roider et al. *Nat Cell Biol* 2020 (`PMID: 32541878`); `GSE303064` (*Cell Rep Med* 2025, `PMID: 40876452`); Smyth 2004; Love et al. *Genome Biol* 2014; Cheng et al. *Science* 2023 (AlphaMissense); Avsec et al. *Nature* 2026 (AlphaGenome); Neelapu et al. *NEJM* 2017 (`PMID: 29226797`); Wang et al. *NEJM* 2020 (`PMID: 32242358`); Maude et al. *NEJM* 2018 (`PMID: 29385370`); Shah et al. *J Clin Oncol* 2020 (`PMID: 32286905`).
"""

    leaked_legacy = [sym for sym in FORMER_ALTERNATIVE_TARGETS if sym in report_text]
    if leaked_legacy:
        raise ValueError(
            f"Refusing to write three-target report: legacy retired symbols detected: {leaked_legacy}."
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(report_text, encoding="utf-8")
    validate_markdown_tables(out_path)

    prov_out = out_path.with_name(f"{out_path.stem}_provenance.json")
    prov_rec = record_analysis_provenance(
        analysis_name="phase8_three_target_scientific_report",
        output_path=prov_out,
        input_files=list(table_paths.values()),
        config_files=[
            cfg_dir / "target_panels.yaml",
            cfg_dir / "disease_panels.yaml",
            cfg_dir / "dataset_manifest.yaml",
        ],
        parameters={
            "approved_targets": list(APPROVED_TARGET_GENES),
            "sections_count": 12,
            "clinical_decision_support": False,
        },
        datasets=["NCBI_RefSeq_MANE_Select", "Jardine_2021", "King_2021", "GSE182434", "GSE32018", "GSE130116", "GTEx_v10", "HPA_v26", "AlphaMissense_EBI_AFDB", "AlphaGenome_Atlas_AVI"],
        disclaimers=[
            CLINICAL_NON_DECISION_DISCLAIMER,
            "rna_co_detection_does_not_prove_surface_protein_or_dual_car_superiority",
            "in_silico_variant_impact_not_observed_tumor_variant_or_proven_escape",
        ],
        extra_metadata={"report_markdown": out_path},
    )

    return {
        "report_path": out_path,
        "provenance_path": prov_out,
        "provenance_record": prov_rec,
        "report_content": report_text,
        "tables_loaded": list(table_paths.keys()),
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments supporting sequence_qc, integrated, and three_target_v2 reporting."""
    parser = argparse.ArgumentParser(
        description="Generate CARTAtlas scientific reports (sequence_qc, integrated, or three_target_v2)."
    )
    parser.add_argument(
        "--mode",
        choices=["sequence_qc", "integrated", "three_target_v2"],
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
    elif cli_args.mode == "three_target_v2":
        res = generate_three_target_scientific_report(
            output_path=cli_args.output or THREE_TARGET_REPORT_PATH,
            tables_dir=cli_args.tables_dir,
            figures_dir=cli_args.figures_dir,
        )
        print(f"=== Phase 8 Three-Target Scientific Report Generated: {res['report_path']} ===")
    else:
        res = generate_integrated_research_report(
            output_path=cli_args.output or INTEGRATED_REPORT_PATH,
            tables_dir=cli_args.tables_dir,
            figures_dir=cli_args.figures_dir,
            strict=not cli_args.non_strict,
        )
        print(f"=== Integrated Research Report Successfully Generated: {res['report_path']} ===")
