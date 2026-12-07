from collections import Counter
from pathlib import Path
from Bio import SeqIO
import numpy as np
import pandas as pd


# Standard alphabet definitions (DNA and RNA are not automatically interconverted)
VALID_DNA_BASES = {"A", "T", "G", "C"}
IUPAC_AMBIGUOUS_BASES = {"R", "Y", "S", "W", "K", "M", "B", "D", "H", "V"}

RAW_DIR = Path("data/raw")
PROCESSED_DIR = Path("data/processed")
TABLES_DIR = Path("results/tables")


def analyze_single_sequence(record, sequence_type: str) -> dict:
    """
    Compute base counts and QC metrics for a single nucleotide SeqRecord object.
    Note: Ambiguous bases (N and IUPAC codes) are excluded from the GC% denominator.
    """
    seq_str = str(record.seq).upper()
    total_len = len(seq_str)
    counts = Counter(seq_str)

    a_count = counts.get("A", 0)
    t_count = counts.get("T", 0)
    g_count = counts.get("G", 0)
    c_count = counts.get("C", 0)
    u_count = counts.get("U", 0)  # RNA U base is tracked separately
    n_count = counts.get("N", 0)

    # Sum of IUPAC ambiguous bases excluding N
    other_ambiguous_count = sum(counts.get(base, 0) for base in IUPAC_AMBIGUOUS_BASES)

    # Capture any invalid characters outside defined valid and ambiguous alphabets
    known_chars = VALID_DNA_BASES | IUPAC_AMBIGUOUS_BASES | {"N", "U"}
    invalid_chars = [ch for ch in counts if ch not in known_chars]
    invalid_count = sum(counts[ch] for ch in invalid_chars)

    valid_atgc_count = a_count + t_count + g_count + c_count

    # Compute GC%, N%, and Valid Nucleotide%
    gc_pct = ((g_count + c_count) / valid_atgc_count * 100) if valid_atgc_count > 0 else 0.0
    n_pct = (n_count / total_len * 100) if total_len > 0 else 0.0
    valid_nuc_pct = (valid_atgc_count / total_len * 100) if total_len > 0 else 0.0

    # Additional biological checks for CDS: length divisible by 3 and starts with ATG
    is_multiple_of_3 = (total_len % 3 == 0) if sequence_type == "CDS" else None
    starts_with_atg = seq_str.startswith("ATG") if sequence_type == "CDS" else None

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
        "invalid_char_count": invalid_count,
        "invalid_chars_found": ",".join(invalid_chars) if invalid_chars else "None",
        "GC_percentage": round(gc_pct, 2),
        "N_percentage": round(n_pct, 2),
        "valid_nucleotide_percentage": round(valid_nuc_pct, 2),
        "cds_multiple_of_3": is_multiple_of_3,
        "cds_starts_with_atg": starts_with_atg,
    }


def calculate_n50_l50(lengths: list[int]) -> tuple[int, int]:
    """
    Compute N50 and L50 values as secondary descriptive metrics.
    Note: Primarily designed for genome assembly contig distributions;
    not a standalone quality indicator for small targeted transcript sets.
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
            "mean_N_percentage": round(float(group["N_percentage"].mean()), 2),
            "mean_valid_nucleotide_percentage": round(
                float(group["valid_nucleotide_percentage"].mean()), 2
            ),
            "secondary_N50_bp": n50_val,
            "secondary_L50_count": l50_val,
        })

    return pd.DataFrame(summary_rows)


def main():
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    mrna_fasta = RAW_DIR / "all_targets_mrna_raw.fasta"
    cds_fasta = RAW_DIR / "all_targets_cds_raw.fasta"
    metadata_csv = RAW_DIR / "ncbi_metadata.csv"

    if not mrna_fasta.exists() or not cds_fasta.exists():
        raise FileNotFoundError("Raw FASTA files not found. Please run src/fetch_ncbi_data.py first.")

    qc_records = []

    # 1. Analyze mRNA sequences
    for rec in SeqIO.parse(mrna_fasta, "fasta"):
        qc_records.append(analyze_single_sequence(rec, sequence_type="mRNA"))

    # 2. Analyze CDS sequences
    for rec in SeqIO.parse(cds_fasta, "fasta"):
        qc_records.append(analyze_single_sequence(rec, sequence_type="CDS"))

    df_qc = pd.DataFrame(qc_records)

    # Merge with metadata to attach target antigen and gene symbol annotations
    if metadata_csv.exists():
        df_meta = pd.read_csv(metadata_csv)[
            ["accession_version", "target_antigen", "gene_symbol", "ncbi_gene_id", "organism", "transcript_status"]
        ]
        df_qc = pd.merge(df_meta, df_qc, on="accession_version", how="right")

    # Save output tables
    qc_output_path = PROCESSED_DIR / "genoqc_sequence_metrics.csv"
    df_qc.to_csv(qc_output_path, index=False)

    df_summary = compute_summary_statistics(df_qc)
    summary_output_path = TABLES_DIR / "genoqc_summary_statistics.csv"
    df_summary.to_csv(summary_output_path, index=False)

    print("=== GenoQC Sequence Quality Control Results ===")
    print(df_qc[["target_antigen", "gene_symbol", "accession_version", "sequence_type", "sequence_length_bp", "GC_percentage", "N_percentage", "valid_nucleotide_percentage"]].to_string(index=False))
    print("\n=== Statistical Summary by Sequence Type ===")
    print(df_summary.to_string(index=False))
    print(f"\n[OK] Detailed metrics saved to: {qc_output_path}")
    print(f"[OK] Summary statistics saved to: {summary_output_path}")


if __name__ == "__main__":
    main()
