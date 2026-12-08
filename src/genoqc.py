"""Nucleotide composition, UTR boundary, and CDS ORF integrity QC engine for CARTAtlas."""

import argparse
from collections import Counter
from pathlib import Path
import sys
from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.panels import get_alternative_surface_candidates, get_primary_reference_targets  # noqa: E402


# Standard alphabet definitions (DNA and RNA are not automatically interconverted)
VALID_DNA_BASES = {"A", "T", "G", "C"}
IUPAC_AMBIGUOUS_BASES = {"R", "Y", "S", "W", "K", "M", "B", "D", "H", "V"}
VALID_STOP_CODONS = {"TAA", "TAG", "TGA"}

EXPECTED_TARGETS = {
    "CD19": 930,
    "MS4A1": 931,
    "CD22": 933,
}

RAW_DIR = Path("data/raw")
PROCESSED_DIR = Path("data/processed")
TABLES_DIR = Path("results/tables")


def analyze_single_sequence(record, sequence_type: str) -> dict:
    """
    Compute base counts, nucleotide QC percentages, and CDS ORF validation metrics
    for a single nucleotide SeqRecord object.

    Percentage denominators:
    - GC_percentage, AT_percentage: A + T + G + C (excludes N and IUPAC ambiguous bases)
    - N_percentage: total sequence length (N bases only)
    - iupac_ambiguous_percentage: total sequence length (other IUPAC ambiguous bases only)
    - total_ambiguous_percentage: total sequence length (N + other IUPAC ambiguous bases)
    - valid_nucleotide_percentage: total sequence length (A, T, G, C only)
    """
    seq_str = str(record.seq).upper()
    total_len = len(seq_str)
    counts = Counter(seq_str)

    a_count = counts.get("A", 0)
    t_count = counts.get("T", 0)
    g_count = counts.get("G", 0)
    c_count = counts.get("C", 0)
    u_count = counts.get("U", 0)  # RNA U base is tracked separately and not converted to T
    n_count = counts.get("N", 0)

    other_ambiguous_count = sum(counts.get(base, 0) for base in IUPAC_AMBIGUOUS_BASES)
    total_ambiguous_count = n_count + other_ambiguous_count

    known_chars = VALID_DNA_BASES | IUPAC_AMBIGUOUS_BASES | {"N", "U"}
    invalid_chars = sorted(ch for ch in counts if ch not in known_chars)
    invalid_count = sum(counts[ch] for ch in invalid_chars)

    valid_atgc_count = a_count + t_count + g_count + c_count

    gc_pct = ((g_count + c_count) / valid_atgc_count * 100) if valid_atgc_count > 0 else 0.0
    at_pct = ((a_count + t_count) / valid_atgc_count * 100) if valid_atgc_count > 0 else 0.0
    n_pct = (n_count / total_len * 100) if total_len > 0 else 0.0
    iupac_pct = (other_ambiguous_count / total_len * 100) if total_len > 0 else 0.0
    total_ambig_pct = (total_ambiguous_count / total_len * 100) if total_len > 0 else 0.0
    valid_nuc_pct = (valid_atgc_count / total_len * 100) if total_len > 0 else 0.0

    # CDS ORF validation
    if sequence_type == "CDS":
        starts_with_atg = seq_str.startswith("ATG") if total_len >= 3 else False
        is_multiple_of_3 = (total_len > 0) and (total_len % 3 == 0)
        has_terminal_stop = (total_len >= 3) and (seq_str[-3:] in VALID_STOP_CODONS)

        has_internal_stop = None
        translated_len_aa = None
        valid_orf = False

        if total_len >= 3 and is_multiple_of_3 and valid_atgc_count == total_len:
            full_translation = str(Seq(seq_str).translate(table=1, to_stop=False))
            protein_body = full_translation[:-1] if full_translation.endswith("*") else full_translation
            has_internal_stop = "*" in protein_body
            translated_len_aa = len(protein_body)
            valid_orf = (
                starts_with_atg
                and is_multiple_of_3
                and has_terminal_stop
                and (not has_internal_stop)
            )
    else:
        starts_with_atg = None
        is_multiple_of_3 = None
        has_terminal_stop = None
        has_internal_stop = None
        translated_len_aa = None
        valid_orf = None

    return {
        "accession_version": record.id,
        "sequence_type": sequence_type,
        "sequence_length_bp": total_len,
        "A_count": a_count,
        "T_count": t_count,
        "G_count": g_count,
        "C_count": c_count,
        "U_count": u_count,
        "N_count": n_count,
        "other_ambiguous_count": other_ambiguous_count,
        "total_ambiguous_count": total_ambiguous_count,
        "invalid_char_count": invalid_count,
        "invalid_chars_found": ",".join(invalid_chars) if invalid_chars else "None",
        "GC_percentage": round(gc_pct, 2),
        "AT_percentage": round(at_pct, 2),
        "N_percentage": round(n_pct, 2),
        "iupac_ambiguous_percentage": round(iupac_pct, 2),
        "total_ambiguous_percentage": round(total_ambig_pct, 2),
        "valid_nucleotide_percentage": round(valid_nuc_pct, 2),
        "cds_starts_with_atg": starts_with_atg,
        "cds_multiple_of_3": is_multiple_of_3,
        "cds_has_terminal_stop": has_terminal_stop,
        "cds_has_internal_stop": has_internal_stop,
        "cds_valid_orf": valid_orf,
        "translated_protein_length_aa": translated_len_aa,
    }


def calculate_n50_l50(lengths: list[int]) -> tuple[int, int]:
    """
    Compute N50 and L50 values as secondary descriptive metrics.
    Note: Designed for genome assembly contig distributions; not a standalone
    quality indicator for small targeted transcript panels.
    """
    if not lengths:
        return 0, 0

    sorted_lengths = sorted(lengths, reverse=True)
    total_bases = sum(sorted_lengths)
    half_total = total_bases / 2.0

    cumulative = 0
    for idx, length in enumerate(sorted_lengths, start=1):
        cumulative += length
        if cumulative >= half_total:
            return int(length), int(idx)

    return 0, 0


def compute_summary_statistics(df: pd.DataFrame) -> pd.DataFrame:
    """Generate separate statistical summary tables for mRNA and CDS sequence groups."""
    summary_rows = []

    for seq_type, group in df.groupby("sequence_type", sort=False):
        lengths = group["sequence_length_bp"].tolist()
        n50_val, l50_val = calculate_n50_l50(lengths)

        summary_rows.append({
            "sequence_type": seq_type,
            "total_sequences": int(len(group)),
            "total_nucleotides_bp": int(group["sequence_length_bp"].sum()),
            "min_length_bp": int(group["sequence_length_bp"].min()),
            "max_length_bp": int(group["sequence_length_bp"].max()),
            "mean_length_bp": round(float(group["sequence_length_bp"].mean()), 2),
            "median_length_bp": round(float(group["sequence_length_bp"].median()), 2),
            "mean_GC_percentage": round(float(group["GC_percentage"].mean()), 2),
            "mean_AT_percentage": round(float(group["AT_percentage"].mean()), 2),
            "mean_N_percentage": round(float(group["N_percentage"].mean()), 2),
            "mean_valid_nucleotide_percentage": round(
                float(group["valid_nucleotide_percentage"].mean()), 2
            ),
            "secondary_N50_bp": n50_val,
            "secondary_L50_count": l50_val,
        })

    return pd.DataFrame(summary_rows)


def validate_pipeline_dataset(
    df_qc: pd.DataFrame,
    expected_targets: dict[str, int] | None = None,
) -> None:
    """
    Enforce fail-fast pipeline integrity before writing any QC outputs:
    all expected targets must be present for both mRNA and CDS,
    annotated with the expected Gene IDs, MANE Select status, valid ORFs, and
    exact protein reference comparisons.
    """
    targets_map = expected_targets if expected_targets is not None else EXPECTED_TARGETS
    for seq_type in ("mRNA", "CDS"):
        sub = df_qc[df_qc["sequence_type"] == seq_type]
        present_genes = set(sub["gene_symbol"].dropna().tolist())
        missing_genes = sorted(set(targets_map) - present_genes)
        if missing_genes:
            raise ValueError(
                f"Pipeline validation failed: missing {seq_type} records for target(s): {', '.join(missing_genes)}."
            )
        if len(sub) != len(targets_map):
            raise ValueError(
                f"Pipeline validation failed: expected {len(targets_map)} {seq_type} records, found {len(sub)}."
            )

    for _, row in df_qc.iterrows():
        gene = row.get("gene_symbol")
        acc = row.get("accession_version")
        expected_id = targets_map.get(gene)
        if expected_id is None or int(row.get("ncbi_gene_id", -1)) != expected_id:
            raise ValueError(
                f"Pipeline validation failed for {acc}: unexpected gene '{gene}' or Gene ID '{row.get('ncbi_gene_id')}'."
            )
        if row.get("transcript_status") != "MANE Select":
            raise ValueError(
                f"Pipeline validation failed for {gene} ({acc}): transcript_status is '{row.get('transcript_status')}', expected 'MANE Select'."
            )
        if row["sequence_type"] == "CDS":
            if not bool(row.get("cds_valid_orf")):
                raise ValueError(
                    f"Pipeline validation failed for {gene} ({acc}): CDS failed ORF integrity checks "
                    f"(ATG={row.get('cds_starts_with_atg')}, div3={row.get('cds_multiple_of_3')}, "
                    f"stop={row.get('cds_has_terminal_stop')}, internal_stop={row.get('cds_has_internal_stop')})."
                )
            if row.get("protein_comparison_status") != "EXACT_MATCH":
                raise ValueError(
                    f"Pipeline validation failed for {gene} ({acc}): protein comparison status is "
                    f"'{row.get('protein_comparison_status')}', expected 'EXACT_MATCH'."
                )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run CARTAtlas sequence quality control (src/genoqc.py) across primary (3) or all_surface (11) human RefSeq targets."
    )
    parser.add_argument(
        "--panel",
        choices=["primary", "all_surface"],
        default="primary",
        help="Target panel to validate and score (default: primary 3 targets).",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None):
    args = parse_args(argv)
    if args.panel == "all_surface":
        mrna_fasta = RAW_DIR / "all_surface_targets_mrna_raw.fasta"
        cds_fasta = RAW_DIR / "all_surface_targets_cds_raw.fasta"
        metadata_csv = RAW_DIR / "ncbi_metadata_all_surface.csv"
        qc_output_path = PROCESSED_DIR / "genoqc_all_surface_sequence_metrics.csv"
        summary_output_path = TABLES_DIR / "genoqc_all_surface_summary_statistics.csv"
        panel_entries = get_primary_reference_targets() + get_alternative_surface_candidates()
        expected_targets = {e["gene_symbol"]: int(e["ncbi_gene_id"]) for e in panel_entries}
    else:
        mrna_fasta = RAW_DIR / "all_targets_mrna_raw.fasta"
        cds_fasta = RAW_DIR / "all_targets_cds_raw.fasta"
        metadata_csv = RAW_DIR / "ncbi_metadata.csv"
        qc_output_path = PROCESSED_DIR / "genoqc_sequence_metrics.csv"
        summary_output_path = TABLES_DIR / "genoqc_summary_statistics.csv"
        expected_targets = EXPECTED_TARGETS

    if not mrna_fasta.exists() or not cds_fasta.exists() or not metadata_csv.exists():
        raise FileNotFoundError(
            "Required raw FASTA or metadata files not found. Please run src/fetch_ncbi_data.py first."
        )

    qc_records = []
    for rec in SeqIO.parse(mrna_fasta, "fasta"):
        qc_records.append(analyze_single_sequence(rec, sequence_type="mRNA"))
    for rec in SeqIO.parse(cds_fasta, "fasta"):
        qc_records.append(analyze_single_sequence(rec, sequence_type="CDS"))

    df_qc = pd.DataFrame(qc_records)

    meta_cols = [
        "accession_version",
        "target_antigen",
        "gene_symbol",
        "ncbi_gene_id",
        "organism",
        "transcript_status",
        "protein_accession_version",
        "protein_comparison_status",
        "utr5_length_bp",
        "utr3_length_bp",
        "utr_status",
    ]
    df_meta = pd.read_csv(metadata_csv)[meta_cols]
    df_qc = pd.merge(df_meta, df_qc, on="accession_version", how="right")

    # Fail-fast validation before writing any output files
    validate_pipeline_dataset(df_qc, expected_targets=expected_targets)

    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    df_qc.to_csv(qc_output_path, index=False)

    df_summary = compute_summary_statistics(df_qc)
    df_summary.to_csv(summary_output_path, index=False)

    print("=== CARTAtlas Sequence Quality Control Results ===")
    print(
        df_qc[
            [
                "target_antigen",
                "gene_symbol",
                "accession_version",
                "sequence_type",
                "sequence_length_bp",
                "GC_percentage",
                "AT_percentage",
                "N_percentage",
                "valid_nucleotide_percentage",
            ]
        ].to_string(index=False)
    )
    print("\n=== Statistical Summary by Sequence Type ===")
    print(df_summary.to_string(index=False))
    print(f"\n[OK] Detailed metrics saved to: {qc_output_path}")
    print(f"[OK] Summary statistics saved to: {summary_output_path}")


if __name__ == "__main__":
    main()
