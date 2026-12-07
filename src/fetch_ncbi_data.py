import os
import time
from datetime import datetime
from pathlib import Path
from dotenv import load_dotenv
from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord
import pandas as pd


# 1. Load environment variables (.env) and configure NCBI Entrez credentials
load_dotenv()
NCBI_EMAIL = os.getenv("NCBI_EMAIL")
NCBI_API_KEY = os.getenv("NCBI_API_KEY")

if not NCBI_EMAIL or NCBI_EMAIL == "your_email@example.com":
    raise ValueError("ERROR: A valid NCBI_EMAIL must be defined in the .env file.")

Entrez.email = NCBI_EMAIL
if NCBI_API_KEY and NCBI_API_KEY != "your_optional_ncbi_api_key":
    Entrez.api_key = NCBI_API_KEY


# 2. Strict Biological Scope: Homo sapiens CD19, CD20 (MS4A1), and CD22 only
TARGETS = [
    {
        "target_antigen": "CD19",
        "gene_symbol": "CD19",
        "ncbi_gene_id": 930,
        "organism": "Homo sapiens",
        "tax_id": 9606,
    },
    {
        "target_antigen": "CD20",
        "gene_symbol": "MS4A1",
        "ncbi_gene_id": 931,
        "organism": "Homo sapiens",
        "tax_id": 9606,
    },
    {
        "target_antigen": "CD22",
        "gene_symbol": "CD22",
        "ncbi_gene_id": 933,
        "organism": "Homo sapiens",
        "tax_id": 9606,
    },
]

RAW_DATA_DIR = Path("data/raw")


def search_refseq_transcripts(gene_symbol: str, organism: str = "Homo sapiens") -> list:
    """Search NCBI Nucleotide for RefSeq mRNA records corresponding to the specified human gene."""
    query = (
        f'({gene_symbol}[Gene Name]) AND "{organism}"[Organism] '
        f'AND biomol_mrna[PROP] AND srcdb_refseq[PROP]'
    )
    try:
        handle = Entrez.esearch(db="nuccore", term=query, retmax=50)
        search_results = Entrez.read(handle)
        handle.close()
        return search_results.get("IdList", [])
    except Exception as exc:
        print(f"[ERROR] NCBI search failed for {gene_symbol}: {exc}")
        return []


def is_mane_select(record) -> bool:
    """Check whether a GenBank record is annotated as a MANE Select (representative canonical) transcript."""
    keywords = [kw.lower() for kw in record.annotations.get("keywords", [])]
    comment = str(record.annotations.get("comment", "")).lower()
    return ("mane select" in keywords) or ("mane select" in comment)


def extract_cds_record(mrna_record, target_info: dict) -> SeqRecord | None:
    """Extract the CDS feature from an mRNA GenBank record and return it as a separate SeqRecord."""
    for feature in mrna_record.features:
        if feature.type == "CDS":
            cds_seq = feature.extract(mrna_record.seq)
            protein_id = feature.qualifiers.get("protein_id", ["Unknown"])[0]
            description = (
                f"{target_info['gene_symbol']} ({target_info['target_antigen']}) "
                f"| CDS extracted from {mrna_record.id} | Protein: {protein_id} "
                f"| {target_info['organism']}"
            )
            return SeqRecord(
                cds_seq,
                id=f"{mrna_record.id}_CDS",
                name=target_info["gene_symbol"],
                description=description,
            )
    return None


def fetch_canonical_data(target_info: dict, id_list: list) -> dict | None:
    """Filter curated NM_ records from retrieved entries and select the MANE Select transcript."""
    if not id_list:
        return None

    try:
        handle = Entrez.efetch(db="nuccore", id=",".join(id_list), rettype="gb", retmode="text")
        records = list(SeqIO.parse(handle, "genbank"))
        handle.close()
    except Exception as exc:
        print(f"[ERROR] Failed to download data for {target_info['gene_symbol']}: {exc}")
        return None

    # Filter strictly for verified Homo sapiens records with the NM_ RefSeq prefix
    curated_nm_records = [
        rec for rec in records
        if rec.id.startswith("NM_")
        and rec.annotations.get("organism") == target_info["organism"]
    ]

    if not curated_nm_records:
        print(f"[WARNING] No curated NM_ record found for {target_info['gene_symbol']}.")
        return None

    # Locate the MANE Select record; fall back to the first curated NM_ record if unavailable
    mane_records = [rec for rec in curated_nm_records if is_mane_select(rec)]
    if mane_records:
        selected_mrna = mane_records[0]
        transcript_status = "MANE Select"
    else:
        selected_mrna = curated_nm_records[0]
        transcript_status = "RefSeq Curated (Primary)"

    # Standardize the mRNA sequence description
    mrna_clean = SeqRecord(
        selected_mrna.seq,
        id=selected_mrna.id,
        name=target_info["gene_symbol"],
        description=(
            f"{target_info['gene_symbol']} ({target_info['target_antigen']}) "
            f"| {transcript_status} mRNA | {target_info['organism']}"
        ),
    )

    cds_clean = extract_cds_record(selected_mrna, target_info)

    return {
        "mrna_record": mrna_clean,
        "cds_record": cds_clean,
        "transcript_status": transcript_status,
        "total_nm_isoforms": len(curated_nm_records),
        "all_nm_accessions": ";".join([r.id for r in curated_nm_records]),
    }


def main(force_refresh: bool = False):
    RAW_DATA_DIR.mkdir(parents=True, exist_ok=True)
    metadata_path = RAW_DATA_DIR / "ncbi_metadata.csv"

    # Prevent redundant downloads when data already exist
    if metadata_path.exists() and not force_refresh:
        print(f"[INFO] Data already exist at: {metadata_path}")
        print("Use main(force_refresh=True) to re-download.")
        return

    all_mrna_records = []
    all_cds_records = []
    metadata_rows = []
    download_date = datetime.now().strftime("%Y-%m-%d")

    print("=== NCBI RefSeq Data Acquisition Started (CD19, CD20/MS4A1, CD22) ===\n")

    for target in TARGETS:
        gene = target["gene_symbol"]
        antigen = target["target_antigen"]
        print(f"-> Querying: {antigen} (Official Gene Symbol: {gene}, Gene ID: {target['ncbi_gene_id']})...")

        id_list = search_refseq_transcripts(gene, target["organism"])
        time.sleep(0.4)  # Brief pause to respect NCBI API rate limits

        result = fetch_canonical_data(target, id_list)
        if not result:
            continue

        mrna_rec = result["mrna_record"]
        cds_rec = result["cds_record"]

        # Save target-specific FASTA files
        mrna_file = RAW_DATA_DIR / f"{gene}_mrna_raw.fasta"
        SeqIO.write(mrna_rec, mrna_file, "fasta")
        all_mrna_records.append(mrna_rec)

        metadata_rows.append({
            "target_antigen": antigen,
            "gene_symbol": gene,
            "ncbi_gene_id": target["ncbi_gene_id"],
            "organism": target["organism"],
            "tax_id": target["tax_id"],
            "accession_version": mrna_rec.id,
            "sequence_type": "mRNA",
            "transcript_status": result["transcript_status"],
            "sequence_length_bp": len(mrna_rec.seq),
            "total_curated_nm_isoforms": result["total_nm_isoforms"],
            "all_nm_isoforms_list": result["all_nm_accessions"],
            "source_database": "NCBI RefSeq",
            "download_date": download_date,
        })

        if cds_rec:
            cds_file = RAW_DATA_DIR / f"{gene}_cds_raw.fasta"
            SeqIO.write(cds_rec, cds_file, "fasta")
            all_cds_records.append(cds_rec)

            metadata_rows.append({
                "target_antigen": antigen,
                "gene_symbol": gene,
                "ncbi_gene_id": target["ncbi_gene_id"],
                "organism": target["organism"],
                "tax_id": target["tax_id"],
                "accession_version": cds_rec.id,
                "sequence_type": "CDS",
                "transcript_status": result["transcript_status"],
                "sequence_length_bp": len(cds_rec.seq),
                "total_curated_nm_isoforms": result["total_nm_isoforms"],
                "all_nm_isoforms_list": result["all_nm_accessions"],
                "source_database": "NCBI RefSeq",
                "download_date": download_date,
            })

        print(
            f"   [OK] Selected: {mrna_rec.id} ({result['transcript_status']}) | "
            f"mRNA: {len(mrna_rec.seq)} bp | CDS: {len(cds_rec.seq) if cds_rec else 0} bp | "
            f"Total NM_ isoforms: {result['total_nm_isoforms']}\n"
        )
        time.sleep(0.4)

    # Save combined FASTA files and metadata table
    if all_mrna_records:
        SeqIO.write(all_mrna_records, RAW_DATA_DIR / "all_targets_mrna_raw.fasta", "fasta")
    if all_cds_records:
        SeqIO.write(all_cds_records, RAW_DATA_DIR / "all_targets_cds_raw.fasta", "fasta")
    if metadata_rows:
        df_meta = pd.DataFrame(metadata_rows)
        df_meta.to_csv(metadata_path, index=False)
        print(f"=== Completed! Metadata saved to: {metadata_path} ===")


if __name__ == "__main__":
    main()
