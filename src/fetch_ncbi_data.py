"""Programmatic NCBI RefSeq (MANE Select / curated NM_/NP_) acquisition for CARTAtlas."""

import argparse
import os
import re
import sys
import time
from datetime import datetime
from pathlib import Path
from dotenv import load_dotenv
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import ExactPosition
from Bio.SeqRecord import SeqRecord
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.panels import (  # noqa: E402
    EXPECTED_ORGANISM,
    EXPECTED_TAX_ID,
    get_alternative_surface_candidates,
    get_primary_reference_targets,
    validate_protein_accession,
    validate_transcript_accession,
)


# Default primary reference panel (CD19, MS4A1/CD20, CD22); use --panel all_surface for all 11 targets.
TARGETS = get_primary_reference_targets()

RAW_DATA_DIR = Path("data/raw")
ACCESSION_VERSION_RE = re.compile(r"^NM_\d+\.\d+$")
PREDICTED_ACCESSION_VERSION_RE = re.compile(r"^XM_\d+\.\d+$")
PROTEIN_VERSION_RE = re.compile(r"^NP_\d+\.\d+$")
PREDICTED_PROTEIN_VERSION_RE = re.compile(r"^XP_\d+\.\d+$")
VALID_STOP_CODONS = {"TAA", "TAG", "TGA"}


def get_targets_for_panel(panel: str = "primary", disease: str | None = None) -> list[dict]:
    """Resolve target metadata list from declarative YAML panels."""
    if panel == "primary":
        return get_primary_reference_targets()
    if panel == "alternative":
        return get_alternative_surface_candidates(disease=disease)
    if panel == "all_surface":
        primary = get_primary_reference_targets()
        seen = {item["gene_symbol"] for item in primary}
        combined = list(primary)
        for cand in get_alternative_surface_candidates(disease=disease):
            if cand["gene_symbol"] not in seen:
                combined.append(cand)
                seen.add(cand["gene_symbol"])
        return combined
    raise ValueError(
        f"Invalid panel '{panel}'; expected one of 'primary', 'alternative', 'all_surface'."
    )


def is_valid_transcript_accession(accession: str, allow_predicted: bool = False) -> bool:
    """Validate curated RefSeq (NM_) and optionally predicted RefSeq (XM_) transcript accessions."""
    try:
        validate_transcript_accession(accession, allow_predicted=allow_predicted)
        return True
    except ValueError:
        return False


def is_valid_protein_accession(accession: str, allow_predicted: bool = False) -> bool:
    """Validate curated RefSeq (NP_) and optionally predicted RefSeq (XP_) protein accessions."""
    try:
        validate_protein_accession(accession, allow_predicted=allow_predicted)
        return True
    except ValueError:
        return False


def configure_entrez() -> float:
    """Load .env credentials, configure Biopython Entrez, and return safe request delay."""
    load_dotenv()
    ncbi_email = os.getenv("NCBI_EMAIL")
    ncbi_api_key = os.getenv("NCBI_API_KEY")

    if not ncbi_email or ncbi_email == "your_email@example.com":
        raise ValueError("ERROR: A valid NCBI_EMAIL must be defined in the .env file.")

    Entrez.email = ncbi_email
    if ncbi_api_key and ncbi_api_key != "your_optional_ncbi_api_key":
        Entrez.api_key = ncbi_api_key
        return 0.15  # Up to 10 requests/sec allowed with API key
    return 0.4  # Up to 3 requests/sec allowed without API key


def _entrez_with_retry(func, max_retries: int = 3, base_delay: float = 1.0, **kwargs):
    """Execute an Entrez request with exponential backoff retries."""
    last_exc = None
    for attempt in range(1, max_retries + 1):
        try:
            return func(**kwargs)
        except Exception as exc:
            last_exc = exc
            if attempt < max_retries:
                sleep_time = base_delay * (2 ** (attempt - 1))
                print(
                    f"[WARNING] NCBI request attempt {attempt}/{max_retries} failed: {exc}. "
                    f"Retrying in {sleep_time:.1f}s..."
                )
                time.sleep(sleep_time)
    raise RuntimeError(
        f"NCBI request failed after {max_retries} attempts: {last_exc}"
    ) from last_exc


def search_refseq_transcripts(
    gene_symbol: str, organism: str = "Homo sapiens", request_delay: float = 0.4
) -> list[str]:
    """
    Search NCBI Nucleotide for RefSeq mRNA records corresponding to the given gene and organism.
    Handles pagination to ensure complete retrieval when results exceed a single page.
    """
    query = (
        f'({gene_symbol}[Gene Name]) AND "{organism}"[Organism] '
        f'AND biomol_mrna[PROP] AND srcdb_refseq[PROP]'
    )
    page_size = 100
    retstart = 0
    all_ids: list[str] = []
    total_count: int | None = None

    while True:
        handle = _entrez_with_retry(
            Entrez.esearch,
            db="nuccore",
            term=query,
            retstart=retstart,
            retmax=page_size,
        )
        search_results = Entrez.read(handle)
        handle.close()

        if not isinstance(search_results, dict):
            raise RuntimeError(
                f"Unexpected NCBI esearch response format for {gene_symbol}: "
                f"{type(search_results).__name__}."
            )

        if total_count is None:
            total_count = int(search_results.get("Count", 0))

        batch_ids = search_results.get("IdList", [])
        all_ids.extend(batch_ids)

        if len(all_ids) >= total_count or not batch_ids:
            break

        retstart += len(batch_ids)
        time.sleep(request_delay)

    if total_count is not None and len(all_ids) < total_count:
        raise RuntimeError(
            f"Incomplete NCBI search retrieval for {gene_symbol}: "
            f"retrieved {len(all_ids)} of {total_count} records."
        )

    return all_ids


def is_mane_select(record) -> bool:
    """Check whether a GenBank record is annotated as a MANE Select transcript."""
    keywords = [str(kw).strip().lower() for kw in record.annotations.get("keywords", [])]
    comment = str(record.annotations.get("comment", "")).lower()
    return ("mane select" in keywords) or ("mane select" in comment)


def extract_gene_ids_from_record(record) -> set[int]:
    """Extract all NCBI GeneID integers from db_xref qualifiers in GenBank features."""
    gene_ids: set[int] = set()
    for feature in getattr(record, "features", []):
        if feature.type in {"gene", "CDS"}:
            for xref in feature.qualifiers.get("db_xref", []):
                if xref.startswith("GeneID:"):
                    raw_id = xref.split(":", 1)[1].strip()
                    if raw_id.isdigit():
                        gene_ids.add(int(raw_id))
    return gene_ids


def extract_taxon_ids_from_record(record) -> set[int]:
    """Extract NCBI Taxonomy IDs from source feature db_xref qualifiers."""
    tax_ids: set[int] = set()
    for feature in getattr(record, "features", []):
        if feature.type == "source":
            for xref in feature.qualifiers.get("db_xref", []):
                if xref.startswith("taxon:"):
                    raw_id = xref.split(":", 1)[1].strip()
                    if raw_id.isdigit():
                        tax_ids.add(int(raw_id))
    return tax_ids


def extract_utr_lengths(mrna_record, cds_feature, cds_seq_len: int) -> dict:
    """
    Determine 5' UTR and 3' UTR lengths from GenBank CDS coordinates when unambiguous.
    Does not invent UTR boundaries if orientation, coordinates, or contiguity are ambiguous.
    """
    mrna_len = len(mrna_record.seq)
    loc = cds_feature.location

    if loc.strand != 1:
        return {
            "utr5_length_bp": None,
            "utr3_length_bp": None,
            "utr_status": f"AMBIGUOUS_ORIENTATION (strand={loc.strand})",
        }

    parts = getattr(loc, "parts", [loc])
    if any(not isinstance(part.start, ExactPosition) or not isinstance(part.end, ExactPosition) for part in parts):
        return {
            "utr5_length_bp": None,
            "utr3_length_bp": None,
            "utr_status": "INEXACT_COORDINATES",
        }

    cds_start = int(loc.start)
    cds_end = int(loc.end)
    utr5_len = cds_start
    utr3_len = mrna_len - cds_end

    if utr5_len < 0 or utr3_len < 0 or (utr5_len + cds_seq_len + utr3_len != mrna_len):
        return {
            "utr5_length_bp": None,
            "utr3_length_bp": None,
            "utr_status": "NON_CONTIGUOUS_OR_MISMATCHED_CDS_COORDINATES",
        }

    return {
        "utr5_length_bp": utr5_len,
        "utr3_length_bp": utr3_len,
        "utr_status": "EXACT_ANNOTATED",
    }


def validate_cds_and_protein(
    cds_seq: Seq,
    cds_feature,
    target_info: dict,
    transcript_id: str,
    allow_predicted: bool = False,
) -> dict:
    """
    Perform strict biological validation on an extracted CDS and compare its
    translation against the GenBank annotated RefSeq protein (NP_, or XP_ when allow_predicted=True) sequence.
    """
    gene_symbol = target_info["gene_symbol"]
    seq_str = str(cds_seq).upper()
    cds_len = len(seq_str)

    if cds_len == 0:
        raise ValueError(f"[{gene_symbol} | {transcript_id}] Extracted CDS sequence is empty.")

    if not seq_str.startswith("ATG"):
        raise ValueError(
            f"[{gene_symbol} | {transcript_id}] CDS does not start with ATG initiation codon "
            f"(starts with '{seq_str[:3]}')."
        )

    if cds_len % 3 != 0:
        raise ValueError(
            f"[{gene_symbol} | {transcript_id}] CDS length ({cds_len} bp) is not divisible by 3."
        )

    terminal_codon = seq_str[-3:]
    if terminal_codon not in VALID_STOP_CODONS:
        raise ValueError(
            f"[{gene_symbol} | {transcript_id}] CDS does not end with a valid terminal stop codon "
            f"(found '{terminal_codon}')."
        )

    # Translate full CDS including terminal stop codon using Standard Genetic Code (table=1)
    try:
        full_translation = str(Seq(seq_str).translate(table="Standard", to_stop=False))
    except Exception as exc:
        raise ValueError(
            f"[{gene_symbol} | {transcript_id}] CDS translation failed: {exc}"
        ) from exc

    if not full_translation.endswith("*"):
        raise ValueError(
            f"[{gene_symbol} | {transcript_id}] Translated CDS does not terminate with a stop codon."
        )

    protein_body = full_translation[:-1]
    if not protein_body or not protein_body.startswith("M"):
        raise ValueError(
            f"[{gene_symbol} | {transcript_id}] Translated protein does not start with Methionine (M)."
        )

    if "*" in protein_body:
        internal_pos = protein_body.index("*") + 1
        raise ValueError(
            f"[{gene_symbol} | {transcript_id}] Internal in-frame stop codon detected at aa position {internal_pos}."
        )

    # Validate RefSeq protein accession.version and annotated translation
    protein_ids = cds_feature.qualifiers.get("protein_id", [])
    if not protein_ids:
        raise ValueError(
            f"[{gene_symbol} | {transcript_id}] CDS feature is missing 'protein_id' qualifier."
        )
    protein_id = protein_ids[0].strip()
    if not is_valid_protein_accession(protein_id, allow_predicted=allow_predicted):
        raise ValueError(
            f"[{gene_symbol} | {transcript_id}] Invalid RefSeq protein accession.version: '{protein_id}'."
        )

    annotated_translations = cds_feature.qualifiers.get("translation", [])
    if not annotated_translations:
        raise ValueError(
            f"[{gene_symbol} | {transcript_id}] CDS feature is missing 'translation' qualifier for {protein_id}."
        )
    annotated_protein = annotated_translations[0].strip().upper()

    if protein_body != annotated_protein:
        raise ValueError(
            f"[{gene_symbol} | {transcript_id}] Translated CDS ({len(protein_body)} aa) does not match "
            f"annotated RefSeq protein {protein_id} ({len(annotated_protein)} aa)."
        )

    return {
        "protein_accession_version": protein_id,
        "translated_protein_length_aa": len(protein_body),
        "protein_comparison_status": "EXACT_MATCH",
    }


def select_and_validate_transcript(
    target_info: dict,
    records: list,
    allow_predicted: bool = False,
) -> dict:
    """
    Validate retrieved GenBank records against expected organism, tax_id, and NCBI Gene ID,
    enforce strict MANE Select uniqueness (no silent fallback), and extract/validate CDS and UTRs.
    """
    gene_symbol = target_info["gene_symbol"]
    expected_gene_id = target_info["ncbi_gene_id"]
    expected_organism = target_info.get("organism", EXPECTED_ORGANISM)
    expected_tax_id = target_info.get("tax_id", EXPECTED_TAX_ID)

    # Filter for RefSeq NM_ (or XM_ when allow_predicted=True) records belonging to the expected organism and Gene ID
    allowed_prefixes = ("NM_", "XM_") if allow_predicted else ("NM_",)
    nm_records = []
    for rec in records:
        if not rec.id.startswith(allowed_prefixes):
            continue
        if rec.annotations.get("organism") != expected_organism:
            continue
        tax_ids = extract_taxon_ids_from_record(rec)
        if tax_ids and expected_tax_id not in tax_ids:
            continue
        gene_ids = extract_gene_ids_from_record(rec)
        if expected_gene_id not in gene_ids:
            continue
        nm_records.append(rec)

    if not nm_records:
        prefix_label = "NM_/XM_" if allow_predicted else "NM_"
        raise ValueError(
            f"[{gene_symbol}] No RefSeq {prefix_label} records matched organism '{expected_organism}' "
            f"(TaxID {expected_tax_id}) and NCBI Gene ID {expected_gene_id}."
        )

    # Strictly identify MANE Select transcripts — no silent fallback, no silent tie-breaking
    mane_records = [rec for rec in nm_records if is_mane_select(rec)]
    if len(mane_records) == 0:
        raise ValueError(
            f"[{gene_symbol}] No MANE Select transcript found among {len(nm_records)} "
            f"RefSeq NM_ records for Gene ID {expected_gene_id}. Silent fallback is disabled."
        )
    if len(mane_records) > 1:
        candidate_ids = ", ".join(r.id for r in mane_records)
        raise ValueError(
            f"[{gene_symbol}] Ambiguous MANE Select selection: found {len(mane_records)} candidates "
            f"({candidate_ids}) for Gene ID {expected_gene_id}."
        )

    selected_mrna = mane_records[0]
    if not is_valid_transcript_accession(selected_mrna.id, allow_predicted=allow_predicted):
        prefix_label = "NM_/XM_" if allow_predicted else "NM_"
        raise ValueError(
            f"[{gene_symbol}] Selected transcript '{selected_mrna.id}' lacks a valid {prefix_label} accession.version."
        )

    # Extract and validate the annotated CDS feature
    cds_features = [f for f in selected_mrna.features if f.type == "CDS"]
    if len(cds_features) != 1:
        raise ValueError(
            f"[{gene_symbol} | {selected_mrna.id}] Expected exactly 1 CDS feature, found {len(cds_features)}."
        )
    cds_feature = cds_features[0]
    cds_seq = cds_feature.extract(selected_mrna.seq)

    protein_validation = validate_cds_and_protein(
        cds_seq,
        cds_feature,
        target_info,
        selected_mrna.id,
        allow_predicted=allow_predicted,
    )
    utr_info = extract_utr_lengths(selected_mrna, cds_feature, len(cds_seq))

    mrna_clean = SeqRecord(
        selected_mrna.seq,
        id=selected_mrna.id,
        name=gene_symbol,
        description=(
            f"{gene_symbol} ({target_info['target_antigen']}) "
            f"| GeneID:{expected_gene_id} | MANE Select mRNA | {expected_organism}"
        ),
    )

    cds_clean = SeqRecord(
        cds_seq,
        id=f"{selected_mrna.id}_CDS",
        name=gene_symbol,
        description=(
            f"{gene_symbol} ({target_info['target_antigen']}) "
            f"| GeneID:{expected_gene_id} | CDS extracted from {selected_mrna.id} "
            f"| Protein: {protein_validation['protein_accession_version']} | {expected_organism}"
        ),
    )

    return {
        "mrna_record": mrna_clean,
        "cds_record": cds_clean,
        "transcript_status": "MANE Select",
        "mane_select_count": 1,
        "total_refseq_nm_records": len(nm_records),
        "all_nm_accessions": ";".join(r.id for r in nm_records),
        **protein_validation,
        **utr_info,
    }


def fetch_canonical_data(
    target_info: dict,
    id_list: list[str],
    request_delay: float = 0.4,
    allow_predicted: bool = False,
) -> dict:
    """Fetch GenBank records from NCBI for a target and validate its MANE Select transcript."""
    gene_symbol = target_info["gene_symbol"]
    if not id_list:
        raise ValueError(
            f"[{gene_symbol}] NCBI search returned 0 RefSeq mRNA records for Gene ID {target_info['ncbi_gene_id']}."
        )

    handle = _entrez_with_retry(
        Entrez.efetch,
        db="nuccore",
        id=",".join(id_list),
        rettype="gb",
        retmode="text",
    )
    records = list(SeqIO.parse(handle, "genbank"))
    handle.close()
    time.sleep(request_delay)

    if len(records) != len(id_list):
        raise RuntimeError(
            f"[{gene_symbol}] Incomplete efetch retrieval: expected {len(id_list)} GenBank records, "
            f"received {len(records)}."
        )

    return select_and_validate_transcript(target_info, records, allow_predicted=allow_predicted)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments for NCBI RefSeq target acquisition."""
    parser = argparse.ArgumentParser(
        description="Acquire and validate human CAR-T target RefSeq transcripts from NCBI Entrez."
    )
    parser.add_argument(
        "--panel",
        choices=["primary", "alternative", "all_surface"],
        default="primary",
        help="Target panel from config/target_panels.yaml to retrieve (default: primary).",
    )
    parser.add_argument(
        "--disease",
        default=None,
        help="Optional approved disease filter (LBCL, MCL, or R/R B-ALL) for alternative/all_surface panels.",
    )
    parser.add_argument(
        "--allow-predicted",
        action="store_true",
        help="Permit predicted RefSeq XM_/XP_ accessions in addition to curated NM_/NP_ accessions.",
    )
    parser.add_argument(
        "--force-refresh",
        action="store_true",
        help="Re-download and overwrite existing metadata/FASTA files.",
    )
    return parser.parse_args(argv)


def main(
    force_refresh: bool = False,
    panel: str = "primary",
    disease: str | None = None,
    allow_predicted: bool = False,
):
    targets = get_targets_for_panel(panel=panel, disease=disease)
    request_delay = configure_entrez()
    RAW_DATA_DIR.mkdir(parents=True, exist_ok=True)
    metadata_filename = "ncbi_metadata.csv" if panel == "primary" else f"ncbi_metadata_{panel}.csv"
    metadata_path = RAW_DATA_DIR / metadata_filename

    if metadata_path.exists() and not force_refresh:
        print(f"[INFO] Data already exist at: {metadata_path}")
        print("Use main(force_refresh=True) or --force-refresh to re-download and re-validate.")
        return

    all_mrna_records: list[SeqRecord] = []
    all_cds_records: list[SeqRecord] = []
    per_target_files: list[tuple[Path, SeqRecord]] = []
    metadata_rows: list[dict] = []
    download_date = datetime.now().strftime("%Y-%m-%d")

    target_labels = ", ".join(
        f"{t['gene_symbol']}/{t['target_antigen']}" if t["gene_symbol"] != t["target_antigen"] else t["gene_symbol"]
        for t in targets
    )
    print(f"=== NCBI RefSeq Data Acquisition & Biological Validation Started ({target_labels}) ===\n")

    # Stage 1: Acquire and validate all targets in memory before writing any files (fail-fast)
    for target in targets:
        gene = target["gene_symbol"]
        antigen = target["target_antigen"]
        print(
            f"-> Querying: {antigen} (Official Gene Symbol: {gene}, "
            f"Expected Gene ID: {target['ncbi_gene_id']})..."
        )

        id_list = search_refseq_transcripts(gene, target["organism"], request_delay=request_delay)
        time.sleep(request_delay)

        result = fetch_canonical_data(
            target,
            id_list,
            request_delay=request_delay,
            allow_predicted=allow_predicted,
        )

        mrna_rec = result["mrna_record"]
        cds_rec = result["cds_record"]

        per_target_files.append((RAW_DATA_DIR / f"{gene}_mrna_raw.fasta", mrna_rec))
        per_target_files.append((RAW_DATA_DIR / f"{gene}_cds_raw.fasta", cds_rec))
        all_mrna_records.append(mrna_rec)
        all_cds_records.append(cds_rec)

        common_meta = {
            "target_antigen": antigen,
            "gene_symbol": gene,
            "ncbi_gene_id": target["ncbi_gene_id"],
            "organism": target["organism"],
            "tax_id": target["tax_id"],
            "transcript_status": result["transcript_status"],
            "mane_select_count": result["mane_select_count"],
            "total_refseq_nm_records": result["total_refseq_nm_records"],
            "all_nm_isoforms_list": result["all_nm_accessions"],
            "protein_accession_version": result["protein_accession_version"],
            "translated_protein_length_aa": result["translated_protein_length_aa"],
            "protein_comparison_status": result["protein_comparison_status"],
            "source_database": "NCBI RefSeq",
            "download_date": download_date,
        }

        metadata_rows.append({
            **common_meta,
            "accession_version": mrna_rec.id,
            "sequence_type": "mRNA",
            "sequence_length_bp": len(mrna_rec.seq),
            "utr5_length_bp": result["utr5_length_bp"],
            "utr3_length_bp": result["utr3_length_bp"],
            "utr_status": result["utr_status"],
        })
        metadata_rows.append({
            **common_meta,
            "accession_version": cds_rec.id,
            "sequence_type": "CDS",
            "sequence_length_bp": len(cds_rec.seq),
            "utr5_length_bp": None,
            "utr3_length_bp": None,
            "utr_status": "NOT_APPLICABLE",
        })

        print(
            f"   [OK] Selected: {mrna_rec.id} ({result['transcript_status']}) | "
            f"Protein: {result['protein_accession_version']} ({result['protein_comparison_status']}, "
            f"{result['translated_protein_length_aa']} aa) | "
            f"mRNA: {len(mrna_rec.seq)} bp | CDS: {len(cds_rec.seq)} bp | "
            f"5'UTR: {result['utr5_length_bp']} bp | 3'UTR: {result['utr3_length_bp']} bp | "
            f"Retrieved NM_ records: {result['total_refseq_nm_records']}\n"
        )

    # Stage 2: Write outputs only after all targets pass mandatory validation
    for file_path, record in per_target_files:
        SeqIO.write(record, file_path, "fasta")

    mrna_bundle_name = (
        "all_targets_mrna_raw.fasta" if panel == "primary" else f"{panel}_targets_mrna_raw.fasta"
    )
    cds_bundle_name = (
        "all_targets_cds_raw.fasta" if panel == "primary" else f"{panel}_targets_cds_raw.fasta"
    )
    SeqIO.write(all_mrna_records, RAW_DATA_DIR / mrna_bundle_name, "fasta")
    SeqIO.write(all_cds_records, RAW_DATA_DIR / cds_bundle_name, "fasta")

    df_meta = pd.DataFrame(metadata_rows)
    df_meta.to_csv(metadata_path, index=False)
    print(f"=== Completed! Validated metadata saved to: {metadata_path} ===")


if __name__ == "__main__":
    cli_args = parse_args()
    main(
        force_refresh=cli_args.force_refresh,
        panel=cli_args.panel,
        disease=cli_args.disease,
        allow_predicted=cli_args.allow_predicted,
    )
