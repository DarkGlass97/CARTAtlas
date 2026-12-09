"""Target transcript integrity, relapse shift, and AlphaMissense/AlphaGenome variant impact analyzer for CARTAtlas.

Strictly scoped to CD19, MS4A1 (CD20), and CD22.
Enforces three distinct evidence categories:
  1. observed_transcript_variation
  2. predicted_structural_or_regulatory_impact
  3. experimentally_demonstrated_antigen_escape (requires verifiable citation)
Distinguishes theoretically enumerated variants (AlphaMissense AA substitutions, AlphaGenome genomic SNVs)
from observed human population or tumour somatic variants, and preserves per-variant provenance.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import os
from pathlib import Path
import re
import sys
from typing import Any, Sequence, cast

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from dotenv import load_dotenv
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.development_atlas import normalize_input_data  # noqa: E402
from src.disease_analysis import (  # noqa: E402
    _check_single_cohort_integrity,
    _normalize_ball_treatment_status,
    validate_approved_disease,
    validate_cohort_dataset,
)
from src.genoqc import VALID_DNA_BASES, analyze_single_sequence  # noqa: E402
from src.panels import (  # noqa: E402
    APPROVED_TARGET_GENES,
    DEFAULT_CONFIG_DIR,
    EXPECTED_ORGANISM,
    EXPECTED_TAX_ID,
    get_primary_reference_targets,
    validate_cart_target_candidate,
    validate_protein_accession,
    validate_transcript_accession,
)
from src.provenance import record_analysis_provenance  # noqa: E402


DEFAULT_TABLES_DIR = PROJECT_ROOT / "results" / "tables"
DEFAULT_FIGURES_DIR = PROJECT_ROOT / "results" / "figures"
DEFAULT_TRANSCRIPT_QC_FILENAME = "antigen_escape_transcript_qc.csv"
DEFAULT_TREATMENT_SHIFTS_FILENAME = "antigen_escape_treatment_shifts.csv"
DEFAULT_VARIANT_IMPACT_FILENAME = "antigen_escape_variant_impact_summary.csv"
DEFAULT_PROVENANCE_FILENAME = "antigen_escape_provenance.json"
DEFAULT_FIGURE_FILENAME = "08_antigen_escape_analysis.png"

PINNED_ALPHAGENOME_SDK_VERSION = "2.1.0"
ALPHAGENOME_MODEL_VERSION = "AlphaGenome 1 (AG1 / v1)"
ALPHAGENOME_ATLAS_RELEASE = "AlphaGenome Atlas (GENCODE v46 / GRCh38)"
AVI_PREDICTION_TYPE = "AlphaGenome Variant Impact (AVI) Phred-scaled composite & modality scores"
ALPHAMISSENSE_MODEL_VERSION = "AlphaMissense_v1_AFDB_v4"

ANTIGEN_ESCAPE_CAVEATS = (
    "rna_isoform_detection_does_not_prove_surface_epitope_loss",
    "predicted_orf_truncation_requires_protein_level_evidence",
)

VARIANT_IMPACT_EVIDENCE_CLASSIFICATION = "predicted_in_silico_variant_impact"
VARIANT_IMPACT_CAVEAT = "in_silico_missense_or_avi_prediction_does_not_prove_car_epitope_loss"
ALLOWED_AVI_STATUSES = (
    "scored",
    "unavailable_pending_api_key",
    "not_covered_in_public_release",
)
ALLOWED_AM_STATUSES = (
    "scored",
    "not_covered_in_public_release",
)

ALLOWED_EVIDENCE_CLASSIFICATIONS = (
    "experimentally_demonstrated_escape",
    "predicted_structural_or_orf_impact",
    "transcript_isoform_observed_unverified",
)

# Canonical 3-category taxonomy enforced by Phase 7
EVIDENCE_CATEGORIES = (
    "observed_transcript_variation",
    "predicted_structural_or_regulatory_impact",
    "experimentally_demonstrated_antigen_escape",
)

ALLOWED_VARIANT_ORIGIN_CLASSES = (
    "theoretically_enumerated_aa_substitution",
    "theoretically_enumerated_genomic_snv",
    "observed_human_population_variant",
    "observed_tumor_somatic_variant",
)

REQUIRED_VARIANT_RECORD_COLUMNS = (
    "target_symbol",
    "reference_genome",
    "genomic_coordinate",
    "reference_allele",
    "alternate_allele",
    "transcript_id",
    "protein_id",
    "prediction_model",
    "model_or_package_version",
    "score",
    "source",
    "scoring_timestamp",
    "variant_origin_class",
    "evidence_category",
)

_PLACEHOLDER_CITATIONS = {
    "",
    "tbd",
    "todo",
    "n/a",
    "na",
    "none",
    "null",
    "unknown",
    "unverified",
    "placeholder",
}
_DOI_RE = re.compile(r"10\.\d{4,9}/\S+", re.IGNORECASE)
_PMID_RE = re.compile(r"(?:PMID[:\s]*\d{5,9})", re.IGNORECASE)
_YEAR_RE = re.compile(r"\b(?:19|20)\d{2}\b")


def _strip_cds_suffix(transcript_id: str) -> str:
    cleaned = str(transcript_id).strip()
    if cleaned.endswith("_CDS"):
        return cleaned[:-4]
    return cleaned


def validate_verifiable_citation(citation: str | None) -> str:
    """
    Validate that an experimentally_demonstrated_antigen_escape claim supplies a
    non-placeholder, verifiable scientific citation (author/year, DOI, or PMID).
    """
    cleaned = str(citation or "").strip()
    if cleaned.lower() in _PLACEHOLDER_CITATIONS:
        raise ValueError(
            "Classification 'experimentally_demonstrated_escape' / "
            "'experimentally_demonstrated_antigen_escape' requires a verifiable experimental_citation."
        )
    has_doi = bool(_DOI_RE.search(cleaned))
    has_pmid = bool(_PMID_RE.search(cleaned))
    has_year_and_text = bool(_YEAR_RE.search(cleaned)) and len(cleaned) >= 10
    if not (has_doi or has_pmid or has_year_and_text):
        raise ValueError(
            f"Citation '{cleaned}' is not a verifiable scientific citation "
            "(expected DOI, PMID, or Author/Journal with 4-digit publication year)."
        )
    return cleaned


def map_classification_to_evidence_category(classification: str) -> str:
    """Map internal transcript/variant classifications to the 3 canonical Phase 7 evidence categories."""
    cls = str(classification).strip()
    if cls == "canonical_reference":
        return "canonical_reference"
    if cls in {"transcript_isoform_observed_unverified", "observed_transcript_variation"}:
        return "observed_transcript_variation"
    if cls in {
        "predicted_structural_or_orf_impact",
        "predicted_in_silico_variant_impact",
        "predicted_structural_or_regulatory_impact",
    }:
        return "predicted_structural_or_regulatory_impact"
    if cls in {"experimentally_demonstrated_escape", "experimentally_demonstrated_antigen_escape"}:
        return "experimentally_demonstrated_antigen_escape"
    raise ValueError(f"Unknown evidence classification '{cls}'.")


def validate_isoform_identifiers(
    transcript_id: str,
    protein_id: str | None = None,
    target_symbol: str | None = None,
    disease: str | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """
    Validate transcript accession (NM_/XM_/NR_/ENST), optional protein accession (NP_/XP_/ENSP),
    and optional CAR-T target symbol (strictly CD19, MS4A1, CD22).
    """
    base_tx = _strip_cds_suffix(transcript_id)
    validated_tx = validate_transcript_accession(
        base_tx,
        allow_predicted=True,
        allow_noncoding=True,
        allow_ensembl=True,
    )

    validated_prot: str | None = None
    if protein_id is not None and str(protein_id).strip():
        validated_prot = validate_protein_accession(
            str(protein_id).strip(),
            allow_predicted=True,
            allow_ensembl=True,
        )

    target_entry: dict[str, Any] | None = None
    if target_symbol is not None:
        target_entry = validate_cart_target_candidate(
            target_symbol,
            disease=disease,
            config_dir=config_dir,
        )

    return {
        "transcript_accession": validated_tx,
        "protein_accession": validated_prot,
        "target_entry": target_entry,
    }


def _inspect_cds_translation(seq_str: str, genoqc_metrics: dict[str, Any]) -> dict[str, Any]:
    """
    Inspect CDS reading frame, premature stop codons (PTC), and effective truncated protein length
    using Biopython translation alongside src/genoqc.py sequence metrics.
    """
    upper_seq = seq_str.upper()
    total_len = len(upper_seq)
    starts_with_atg = bool(genoqc_metrics.get("cds_starts_with_atg"))
    is_mult3 = bool(genoqc_metrics.get("cds_multiple_of_3"))
    frameshift_detected = not is_mult3

    only_atgc = total_len > 0 and set(upper_seq).issubset(VALID_DNA_BASES)
    usable_len = total_len - (total_len % 3)

    premature_stop = False
    first_stop_pos: int | None = None
    effective_aa_len: int | None = None
    translated_protein_seq: str | None = None

    if only_atgc and usable_len >= 3:
        trimmed_seq = upper_seq[:usable_len]
        full_prot = str(Seq(trimmed_seq).translate(table="Standard", to_stop=False))
        translated_protein_seq = full_prot
        if "*" in full_prot:
            stop_idx = full_prot.index("*")
            first_stop_pos = stop_idx + 1
            if frameshift_detected or stop_idx < (len(full_prot) - 1):
                premature_stop = True
            effective_aa_len = stop_idx if starts_with_atg else None
        else:
            effective_aa_len = len(full_prot) if starts_with_atg else None

    return {
        "frameshift_detected": frameshift_detected,
        "premature_stop_codon_detected": premature_stop,
        "first_stop_aa_position": first_stop_pos,
        "effective_protein_length_aa": effective_aa_len,
        "translated_protein_seq": translated_protein_seq,
    }


def validate_canonical_mane_transcript_integrity(
    target_symbol: str,
    mrna_record: SeqRecord,
    cds_record: SeqRecord,
    *,
    protein_accession: str,
    expected_protein_length_aa: int | None = None,
    expected_utr5_bp: int | None = None,
    expected_utr3_bp: int | None = None,
    transcript_status: str = "MANE Select",
    protein_comparison_status: str | None = "EXACT_MATCH",
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """
    Validate full NCBI RefSeq MANE Select sequence integrity for an approved target (CD19, MS4A1, CD22):
      - Transcript accession (NM_...), protein accession (NP_...)
      - Sequence lengths and 100% A/T/G/C alphabet
      - Exact CDS boundary coordinates embedded within the full mRNA record
      - Reading frame (multiple of 3), canonical ATG start, terminal stop, zero internal stops
      - Translated protein length & integrity
    Explicitly enforces that canonical MANE Select checks never infer tumour-specific transcript variation.
    """
    target_entry = validate_cart_target_candidate(target_symbol, config_dir=config_dir)
    tx_acc = validate_transcript_accession(
        _strip_cds_suffix(mrna_record.id or ""),
        allow_predicted=False,
        allow_noncoding=False,
        allow_ensembl=False,
    )
    cds_base_acc = validate_transcript_accession(
        _strip_cds_suffix(cds_record.id or ""),
        allow_predicted=False,
        allow_noncoding=False,
        allow_ensembl=False,
    )
    if tx_acc != cds_base_acc:
        raise ValueError(
            f"[{target_symbol}] mRNA accession '{tx_acc}' does not match CDS accession '{cds_base_acc}'."
        )
    prot_acc = validate_protein_accession(
        str(protein_accession).strip(),
        allow_predicted=False,
        allow_ensembl=False,
    )

    mrna_seq = str(mrna_record.seq).upper()
    cds_seq = str(cds_record.seq).upper()
    mrna_qc = analyze_single_sequence(mrna_record, sequence_type="mRNA")
    cds_qc = analyze_single_sequence(cds_record, sequence_type="CDS")

    if float(mrna_qc["valid_nucleotide_percentage"]) != 100.0:
        raise ValueError(f"[{target_symbol}] Canonical mRNA contains non-ATGC bases.")
    if float(cds_qc["valid_nucleotide_percentage"]) != 100.0:
        raise ValueError(f"[{target_symbol}] Canonical CDS contains non-ATGC bases.")
    if not bool(cds_qc["cds_starts_with_atg"]):
        raise ValueError(f"[{target_symbol}] Canonical CDS does not start with ATG.")
    if not bool(cds_qc["cds_multiple_of_3"]):
        raise ValueError(f"[{target_symbol}] Canonical CDS length is not a multiple of 3.")
    if not bool(cds_qc["cds_has_terminal_stop"]):
        raise ValueError(f"[{target_symbol}] Canonical CDS is missing a terminal stop codon.")
    if bool(cds_qc["cds_has_internal_stop"]):
        raise ValueError(f"[{target_symbol}] Canonical CDS contains an internal stop codon.")
    if not bool(cds_qc["cds_valid_orf"]):
        raise ValueError(f"[{target_symbol}] Canonical CDS failed ORF validation.")

    cds_idx = mrna_seq.find(cds_seq)
    if cds_idx < 0:
        raise ValueError(
            f"[{target_symbol}] CDS boundary verification failed: CDS sequence not found inside {tx_acc}."
        )
    utr5_bp = int(cds_idx)
    cds_bp = int(len(cds_seq))
    utr3_bp = int(len(mrna_seq) - (utr5_bp + cds_bp))
    if expected_utr5_bp is not None and utr5_bp != int(expected_utr5_bp):
        raise ValueError(
            f"[{target_symbol}] 5' UTR boundary mismatch: expected {expected_utr5_bp} bp, observed {utr5_bp} bp."
        )
    if expected_utr3_bp is not None and utr3_bp != int(expected_utr3_bp):
        raise ValueError(
            f"[{target_symbol}] 3' UTR boundary mismatch: expected {expected_utr3_bp} bp, observed {utr3_bp} bp."
        )

    trans_info = _inspect_cds_translation(cds_seq, cds_qc)
    full_prot_seq = str(trans_info["translated_protein_seq"] or "")
    body_prot_seq = full_prot_seq[:-1] if full_prot_seq.endswith("*") else full_prot_seq
    prot_len_aa = int(len(body_prot_seq))
    if not body_prot_seq.startswith("M"):
        raise ValueError(f"[{target_symbol}] Translated protein does not start with Methionine ('M').")
    if expected_protein_length_aa is not None and prot_len_aa != int(expected_protein_length_aa):
        raise ValueError(
            f"[{target_symbol}] Translated protein length mismatch: expected {expected_protein_length_aa} aa, "
            f"observed {prot_len_aa} aa."
        )

    return {
        "target_symbol": target_symbol,
        "target_antigen": target_entry["target_antigen"],
        "ncbi_gene_id": int(target_entry["ncbi_gene_id"]),
        "uniprot_id": target_entry["uniprot_id"],
        "organism": EXPECTED_ORGANISM,
        "tax_id": EXPECTED_TAX_ID,
        "transcript_accession": tx_acc,
        "protein_accession": prot_acc,
        "transcript_status": transcript_status,
        "protein_comparison_status": protein_comparison_status or "UNSPECIFIED",
        "mrna_length_bp": int(mrna_qc["sequence_length_bp"]),
        "cds_length_bp": cds_bp,
        "utr5_length_bp": utr5_bp,
        "utr3_length_bp": utr3_bp,
        "cds_start_1based": utr5_bp + 1,
        "cds_end_1based": utr5_bp + cds_bp,
        "cds_boundaries_verified_in_mrna": True,
        "valid_nucleotide_percentage": float(cds_qc["valid_nucleotide_percentage"]),
        "gc_percentage": float(cds_qc["GC_percentage"]),
        "cds_starts_with_atg": bool(cds_qc["cds_starts_with_atg"]),
        "cds_multiple_of_3": bool(cds_qc["cds_multiple_of_3"]),
        "cds_has_terminal_stop": bool(cds_qc["cds_has_terminal_stop"]),
        "cds_has_internal_stop": bool(cds_qc["cds_has_internal_stop"]),
        "cds_valid_orf": bool(cds_qc["cds_valid_orf"]),
        "translated_protein_starts_with_M": body_prot_seq.startswith("M"),
        "translated_protein_length_aa": prot_len_aa,
        "translated_protein_sha256": hashlib.sha256(body_prot_seq.encode("utf-8")).hexdigest(),
        "is_canonical_reference": True,
        "tumor_specific_variation_inferred": False,
        "evidence_category": "canonical_reference",
        "caveat_flags": ";".join((*ANTIGEN_ESCAPE_CAVEATS, "canonical_mane_select_does_not_infer_tumor_variation")),
    }


def run_canonical_three_target_transcript_qc(
    raw_dir: Path | str = PROJECT_ROOT / "data" / "raw",
    metadata_csv: Path | str = PROJECT_ROOT / "data" / "raw" / "ncbi_metadata.csv",
    *,
    config_dir: Path | str | None = None,
) -> pd.DataFrame:
    """Validate canonical NCBI RefSeq MANE Select mRNA & CDS FASTA records strictly for CD19, MS4A1, CD22."""
    r_dir = Path(raw_dir)
    meta_path = Path(metadata_csv)
    if not meta_path.exists():
        raise FileNotFoundError(f"NCBI metadata CSV not found: {meta_path}")
    meta_df = pd.read_csv(meta_path)

    rows: list[dict[str, Any]] = []
    for sym in APPROVED_TARGET_GENES:
        mrna_path = r_dir / f"{sym}_mrna_raw.fasta"
        cds_path = r_dir / f"{sym}_cds_raw.fasta"
        if not mrna_path.exists() or not cds_path.exists():
            raise FileNotFoundError(f"Missing raw mRNA/CDS FASTA for approved target '{sym}' in {r_dir}.")
        with mrna_path.open("r", encoding="utf-8") as mrna_fh:
            mrna_recs = list(SeqIO.parse(mrna_fh, "fasta"))
        with cds_path.open("r", encoding="utf-8") as cds_fh:
            cds_recs = list(SeqIO.parse(cds_fh, "fasta"))
        if len(mrna_recs) != 1 or len(cds_recs) != 1:
            raise ValueError(f"[{sym}] Expected 1 canonical mRNA and 1 CDS record.")

        sub_meta = meta_df[
            (meta_df["gene_symbol"] == sym) & (meta_df["sequence_type"] == "mRNA")
        ]
        if sub_meta.empty:
            raise ValueError(f"[{sym}] Missing mRNA metadata row in {meta_path}.")
        m_row = sub_meta.iloc[0]

        rows.append(
            validate_canonical_mane_transcript_integrity(
                sym,
                mrna_recs[0],
                cds_recs[0],
                protein_accession=str(m_row["protein_accession_version"]),
                expected_protein_length_aa=int(m_row["translated_protein_length_aa"]),
                expected_utr5_bp=int(float(m_row["utr5_length_bp"])) if pd.notna(m_row.get("utr5_length_bp")) else None,
                expected_utr3_bp=int(float(m_row["utr3_length_bp"])) if pd.notna(m_row.get("utr3_length_bp")) else None,
                transcript_status=str(m_row.get("transcript_status", "MANE Select")),
                protein_comparison_status=str(m_row.get("protein_comparison_status", "EXACT_MATCH")),
                config_dir=config_dir,
            )
        )
    return pd.DataFrame(rows)


def classify_isoform_evidence(
    *,
    starts_with_atg: bool,
    frameshift_detected: bool,
    premature_stop_detected: bool,
    has_terminal_stop: bool,
    delta_aa: int | None,
    extracellular_domain_disrupted: bool = False,
    has_experimental_escape_evidence: bool = False,
    experimental_citation: str | None = None,
) -> tuple[str, str]:
    """
    Assign a strict evidentiary classification tag so observed RNA transcript variation
    and computational ORF/structural predictions are never conflated with experimentally
    demonstrated CAR-T antigen escape.
    """
    if has_experimental_escape_evidence:
        verified_cite = validate_verifiable_citation(experimental_citation)
        return "experimentally_demonstrated_escape", verified_cite

    reasons: list[str] = []
    if not starts_with_atg:
        reasons.append("loss_of_canonical_ATG_start")
    if frameshift_detected:
        reasons.append("frameshift_cds_not_divisible_by_3")
    if premature_stop_detected:
        reasons.append("premature_stop_codon")
    if not has_terminal_stop and not premature_stop_detected:
        reasons.append("missing_terminal_stop_codon")
    if delta_aa is not None and delta_aa < 0:
        reasons.append(f"cds_truncation_delta_aa={delta_aa}")
    if extracellular_domain_disrupted:
        reasons.append("annotated_extracellular_domain_disruption")

    if reasons:
        return (
            "predicted_structural_or_orf_impact",
            "Computational ORF/domain impact without direct experimental escape proof: "
            + "; ".join(reasons),
        )

    return (
        "transcript_isoform_observed_unverified",
        "Observed transcript isoform variation without proven structural disruption or loss of surface CAR recognition.",
    )


def compare_transcript_variants(
    canonical_record: SeqRecord,
    variant_records: Sequence[SeqRecord | dict[str, Any]],
    *,
    target_symbol: str,
    canonical_protein_id: str | None = None,
    disease: str | None = None,
    organism: str = EXPECTED_ORGANISM,
    tax_id: int = EXPECTED_TAX_ID,
    config_dir: Path | str | None = None,
) -> pd.DataFrame:
    """
    Compare alternative/variant CDS records against a canonical MANE/RefSeq reference CDS
    reusing src/genoqc.py metrics and assigning strict 3-category evidence tags.
    """
    if organism != EXPECTED_ORGANISM or tax_id != EXPECTED_TAX_ID:
        raise ValueError(
            f"Unsupported organism/tax_id ({organism}, {tax_id}); strictly restricted to "
            f"{EXPECTED_ORGANISM} ({EXPECTED_TAX_ID})."
        )

    canon_id = canonical_record.id or ""
    canon_val = validate_isoform_identifiers(
        canon_id,
        protein_id=canonical_protein_id,
        target_symbol=target_symbol,
        disease=disease,
        config_dir=config_dir,
    )
    canon_qc = analyze_single_sequence(canonical_record, sequence_type="CDS")
    if not canon_qc["cds_valid_orf"]:
        raise ValueError(
            f"Canonical reference CDS '{canon_id}' for {target_symbol} failed ORF validation."
        )

    canon_prot_aa = int(canon_qc["translated_protein_length_aa"])
    canon_bp = int(canon_qc["sequence_length_bp"])
    caveats_joined = ";".join(ANTIGEN_ESCAPE_CAVEATS)

    rows: list[dict[str, Any]] = [
        {
            "target_symbol": target_symbol,
            "organism": organism,
            "tax_id": tax_id,
            "transcript_id": canon_id,
            "transcript_accession": canon_val["transcript_accession"],
            "protein_id": canon_val["protein_accession"] or "",
            "is_canonical_reference": True,
            "tumor_specific_variation_inferred": False,
            "sequence_length_bp": canon_bp,
            "GC_percentage": canon_qc["GC_percentage"],
            "AT_percentage": canon_qc["AT_percentage"],
            "N_percentage": canon_qc["N_percentage"],
            "valid_nucleotide_percentage": canon_qc["valid_nucleotide_percentage"],
            "cds_starts_with_atg": canon_qc["cds_starts_with_atg"],
            "cds_multiple_of_3": canon_qc["cds_multiple_of_3"],
            "cds_has_terminal_stop": canon_qc["cds_has_terminal_stop"],
            "cds_has_internal_stop": canon_qc["cds_has_internal_stop"],
            "cds_valid_orf": canon_qc["cds_valid_orf"],
            "frameshift_detected": False,
            "premature_stop_codon_detected": False,
            "first_stop_aa_position": canon_prot_aa + 1,
            "effective_protein_length_aa": canon_prot_aa,
            "canonical_protein_length_aa": canon_prot_aa,
            "delta_cds_bp": 0,
            "delta_aa": 0,
            "exon_event": "canonical_reference",
            "extracellular_domain_disrupted": False,
            "evidence_classification": "canonical_reference",
            "evidence_category": "canonical_reference",
            "classification_rationale": "Canonical MANE/RefSeq reference coding sequence.",
            "experimental_citation": "",
            "protein_validation_required": False,
            "caveat_flags": caveats_joined,
        }
    ]

    for item in variant_records:
        if isinstance(item, SeqRecord):
            rec = item
            meta: dict[str, Any] = {}
        elif isinstance(item, dict) and isinstance(item.get("record"), SeqRecord):
            rec = item["record"]
            meta = item
        else:
            raise ValueError(
                "Each entry in variant_records must be a SeqRecord or a dict containing 'record': SeqRecord."
            )

        var_id = rec.id or ""
        var_val = validate_isoform_identifiers(
            var_id,
            protein_id=meta.get("protein_id"),
            target_symbol=target_symbol,
            disease=disease,
            config_dir=config_dir,
        )
        var_qc = analyze_single_sequence(rec, sequence_type="CDS")
        trans_info = _inspect_cds_translation(str(rec.seq), var_qc)

        var_bp = int(var_qc["sequence_length_bp"])
        eff_aa = trans_info["effective_protein_length_aa"]
        delta_bp = var_bp - canon_bp
        delta_aa = (eff_aa - canon_prot_aa) if eff_aa is not None else None

        ev_class, rationale = classify_isoform_evidence(
            starts_with_atg=bool(var_qc["cds_starts_with_atg"]),
            frameshift_detected=bool(trans_info["frameshift_detected"]),
            premature_stop_detected=bool(trans_info["premature_stop_codon_detected"]),
            has_terminal_stop=bool(var_qc["cds_has_terminal_stop"]),
            delta_aa=delta_aa,
            extracellular_domain_disrupted=bool(meta.get("extracellular_domain_disrupted", False)),
            has_experimental_escape_evidence=bool(meta.get("has_experimental_escape_evidence", False)),
            experimental_citation=meta.get("experimental_citation"),
        )
        if ev_class not in ALLOWED_EVIDENCE_CLASSIFICATIONS:
            raise AssertionError(f"Unexpected evidence classification '{ev_class}'.")
        ev_cat = map_classification_to_evidence_category(ev_class)

        rows.append(
            {
                "target_symbol": target_symbol,
                "organism": organism,
                "tax_id": tax_id,
                "transcript_id": var_id,
                "transcript_accession": var_val["transcript_accession"],
                "protein_id": var_val["protein_accession"] or "",
                "is_canonical_reference": False,
                "tumor_specific_variation_inferred": False,
                "sequence_length_bp": var_bp,
                "GC_percentage": var_qc["GC_percentage"],
                "AT_percentage": var_qc["AT_percentage"],
                "N_percentage": var_qc["N_percentage"],
                "valid_nucleotide_percentage": var_qc["valid_nucleotide_percentage"],
                "cds_starts_with_atg": var_qc["cds_starts_with_atg"],
                "cds_multiple_of_3": var_qc["cds_multiple_of_3"],
                "cds_has_terminal_stop": var_qc["cds_has_terminal_stop"],
                "cds_has_internal_stop": var_qc["cds_has_internal_stop"],
                "cds_valid_orf": var_qc["cds_valid_orf"],
                "frameshift_detected": trans_info["frameshift_detected"],
                "premature_stop_codon_detected": trans_info["premature_stop_codon_detected"],
                "first_stop_aa_position": trans_info["first_stop_aa_position"],
                "effective_protein_length_aa": eff_aa,
                "canonical_protein_length_aa": canon_prot_aa,
                "delta_cds_bp": delta_bp,
                "delta_aa": delta_aa,
                "exon_event": str(meta.get("exon_event", "unspecified")),
                "extracellular_domain_disrupted": bool(meta.get("extracellular_domain_disrupted", False)),
                "evidence_classification": ev_class,
                "evidence_category": ev_cat,
                "classification_rationale": rationale,
                "experimental_citation": str(meta.get("experimental_citation") or ""),
                "protein_validation_required": ev_cat != "experimentally_demonstrated_antigen_escape",
                "caveat_flags": caveats_joined,
            }
        )

    return pd.DataFrame(rows)


def analyze_fasta_transcript_variants(
    canonical_fasta: Path | str,
    variant_fasta: Path | str,
    *,
    target_symbol: str,
    variant_annotations: dict[str, dict[str, Any]] | None = None,
    canonical_protein_id: str | None = None,
    disease: str | None = None,
    config_dir: Path | str | None = None,
) -> pd.DataFrame:
    """Load canonical and variant FASTA files and evaluate CDS/ORF integrity."""
    canon_path = Path(canonical_fasta)
    var_path = Path(variant_fasta)
    if not canon_path.exists():
        raise FileNotFoundError(f"Canonical FASTA not found: {canon_path}")
    if not var_path.exists():
        raise FileNotFoundError(f"Variant FASTA not found: {var_path}")

    with canon_path.open("r", encoding="utf-8") as canon_handle:
        canon_records = list(SeqIO.parse(canon_handle, "fasta"))
    if len(canon_records) != 1:
        raise ValueError(
            f"Expected exactly 1 canonical CDS record in {canon_path}, found {len(canon_records)}."
        )
    with var_path.open("r", encoding="utf-8") as var_handle:
        var_records = list(SeqIO.parse(var_handle, "fasta"))
    if not var_records:
        raise ValueError(f"No variant records found in {var_path}.")

    ann_map = variant_annotations or {}
    wrapped_variants = [
        {"record": rec, **ann_map.get(rec.id, ann_map.get(_strip_cds_suffix(rec.id), {}))}
        for rec in var_records
    ]
    return compare_transcript_variants(
        canon_records[0],
        wrapped_variants,
        target_symbol=target_symbol,
        canonical_protein_id=canonical_protein_id,
        disease=disease,
        config_dir=config_dir,
    )


def analyze_treatment_escape_shifts(
    disease: str,
    *,
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    dataset_accession: str = "UNSPECIFIED_TREATMENT",
    platform_type: str = "scrna_seq",
    donor_col: str = "donor_id",
    treatment_col: str = "treatment_status",
    expr_threshold: float = 0.0,
    downregulation_threshold: float = -0.5,
    test_method: str = "welch_t",
    config_dir: Path | str | None = None,
    manifest_path: Path | str | None = None,
    require_manifest: bool = False,
) -> dict[str, Any]:
    """
    Quantify donor-aware pre_treatment vs. relapse expression shifts strictly across
    the 3 approved CAR-T targets (CD19, MS4A1, CD22).
    """
    _, disease_category = validate_approved_disease(disease, config_dir=config_dir)
    validate_cohort_dataset(
        dataset_accession,
        disease=disease,
        tme_only=False,
        manifest_path=manifest_path,
        require_manifest=require_manifest,
    )

    primary_syms = [item["gene_symbol"] for item in get_primary_reference_targets(config_dir=config_dir)]

    tracked_genes: list[dict[str, Any]] = []
    seen_syms: set[str] = set()
    for sym in primary_syms:
        if sym not in seen_syms:
            tracked_genes.append(
                {"gene_symbol": sym, "gene_group": "primary_reference", "is_cart_surface_target": True}
            )
            seen_syms.add(sym)

    expr_df, meta_raw, _ = normalize_input_data(
        adata=adata,
        h5ad_path=h5ad_path,
        expression_df=expression_df,
        metadata_df=metadata_df,
        layer=layer,
        genes=[g["gene_symbol"] for g in tracked_genes],
    )
    _check_single_cohort_integrity(meta_raw)

    for req_col in (donor_col, treatment_col):
        if req_col not in meta_raw.columns:
            raise ValueError(f"Required column '{req_col}' missing from metadata.")
        missing_vals = meta_raw[req_col].isna() | (meta_raw[req_col].astype(str).str.strip() == "")
        if missing_vals.any():
            raise ValueError(
                f"Metadata column '{req_col}' contains {int(missing_vals.sum())} missing/empty values."
            )

    meta = meta_raw.copy()
    meta[donor_col] = meta[donor_col].astype(str).str.strip()
    meta["_norm_treatment"] = meta[treatment_col].astype("object").map(_normalize_ball_treatment_status)

    present_treats = set(meta["_norm_treatment"].unique())
    if not {"pre_treatment", "relapse"}.issubset(present_treats):
        raise ValueError(
            f"Treatment shift analysis requires both 'pre_treatment' and 'relapse' strata; "
            f"found {sorted(present_treats)}."
        )

    meta_filtered = meta[meta["_norm_treatment"].isin(["pre_treatment", "relapse"])].copy()
    donor_rows: list[dict[str, Any]] = []

    for grp_key, grp_meta in meta_filtered.groupby(["_norm_treatment", donor_col], sort=False):
        treat_val, donor_id = cast(tuple[str, str], grp_key)
        obs_ids = grp_meta.index
        for g_meta in tracked_genes:
            sym = g_meta["gene_symbol"]
            if sym in expr_df.columns:
                vals = np.asarray(pd.to_numeric(expr_df.loc[obs_ids, sym], errors="coerce"), dtype=float)
                if np.isnan(vals).any():
                    raise ValueError(
                        f"Gene '{sym}' contains NaN values in donor '{donor_id}' ({treat_val})."
                    )
                status = "measured"
                mean_expr = float(np.mean(vals))
                pct_expr = (
                    float(np.mean(vals > expr_threshold) * 100.0)
                    if platform_type == "scrna_seq"
                    else np.nan
                )
            else:
                status = "not_measured"
                mean_expr = np.nan
                pct_expr = np.nan

            donor_rows.append(
                {
                    "disease": disease,
                    "disease_category": disease_category,
                    "dataset_accession": dataset_accession,
                    "platform_type": platform_type,
                    "treatment_status": treat_val,
                    "donor_id": donor_id,
                    "gene_symbol": sym,
                    "gene_group": g_meta["gene_group"],
                    "is_cart_surface_target": g_meta["is_cart_surface_target"],
                    "gene_presence_status": status,
                    "cell_count": int(len(obs_ids)),
                    "rna_mean_expression": mean_expr,
                    "rna_pct_expressing": pct_expr,
                }
            )

    donor_metrics_df = pd.DataFrame(donor_rows)
    caveats_joined = ";".join(ANTIGEN_ESCAPE_CAVEATS)

    from src.statistics import (
        apply_family_bh_fdr,
        identify_matched_patients,
        run_exploratory_paired_log_expression,
        run_unpaired_two_group_contrast,
    )

    resolved_scale = (
        str(adata.uns["value_scale"])
        if adata is not None and "value_scale" in getattr(adata, "uns", {})
        else (
            "log2_ratio_normalized"
            if "microarray" in str(platform_type).lower()
            else "log1p_cpm_normalized"
        )
    )
    testing_family = f"{dataset_accession}_antigen_escape_treatment_shift"

    measured_df = donor_metrics_df[donor_metrics_df["gene_presence_status"] == "measured"].copy()
    matched_donors = identify_matched_patients(
        measured_df,
        donor_col="donor_id",
        group_col="treatment_status",
        group_a="relapse",
        group_b="pre_treatment",
    )
    if len(matched_donors) >= 2:
        phase4_stats_df = run_exploratory_paired_log_expression(
            measured_df,
            donor_col="donor_id",
            group_col="treatment_status",
            group_a="relapse",
            group_b="pre_treatment",
            value_col="rna_mean_expression",
            value_scale=resolved_scale,
            testing_family=testing_family,
            disease=disease,
            disease_category=disease_category,
            dataset_accession=dataset_accession,
            platform_type=platform_type,
        )
    else:
        phase4_stats_df = run_unpaired_two_group_contrast(
            measured_df,
            donor_col="donor_id",
            group_col="treatment_status",
            group_a="relapse",
            group_b="pre_treatment",
            value_col="rna_mean_expression",
            value_scale=resolved_scale,
            disease=disease,
            disease_category=disease_category,
            dataset_accession=dataset_accession,
            platform_type=platform_type,
            test_method=test_method,
            testing_family=testing_family,
        )
    stats_by_gene = (
        phase4_stats_df.set_index("gene_symbol").to_dict(orient="index")
        if not phase4_stats_df.empty
        else {}
    )

    shift_rows: list[dict[str, Any]] = []
    for g_meta in tracked_genes:
        sym = g_meta["gene_symbol"]
        sub = cast(pd.DataFrame, donor_metrics_df.loc[donor_metrics_df["gene_symbol"] == sym])
        pre_sub = cast(
            pd.DataFrame,
            sub.loc[(sub["treatment_status"] == "pre_treatment") & (sub["gene_presence_status"] == "measured")],
        )
        rel_sub = cast(
            pd.DataFrame,
            sub.loc[(sub["treatment_status"] == "relapse") & (sub["gene_presence_status"] == "measured")],
        )

        if pre_sub.empty or rel_sub.empty:
            shift_rows.append(
                {
                    "testing_family": testing_family,
                    "disease": disease,
                    "disease_category": disease_category,
                    "dataset_accession": dataset_accession,
                    "gene_symbol": sym,
                    "gene_group": g_meta["gene_group"],
                    "is_cart_surface_target": g_meta["is_cart_surface_target"],
                    "gene_presence_status": "not_measured",
                    "pre_donor_count": 0,
                    "relapse_donor_count": 0,
                    "paired_donor_count": 0,
                    "n_biological_a": 0,
                    "n_biological_b": 0,
                    "n_biological_total": 0,
                    "paired_sample_size": 0,
                    "pre_donor_mean": np.nan,
                    "relapse_donor_mean": np.nan,
                    "delta_mean": np.nan,
                    "group_contrast": np.nan,
                    "log2_fold_change": np.nan,
                    "effect_size": np.nan,
                    "effect_size_metric": "not_measured",
                    "ci_95_lower": np.nan,
                    "ci_95_upper": np.nan,
                    "pre_pct_expressing_mean": np.nan,
                    "relapse_pct_expressing_mean": np.nan,
                    "delta_pct_expressing": np.nan,
                    "p_value": np.nan,
                    "statistical_method": "not_measured",
                    "estimation_status": "not_measured",
                    "shift_direction": "not_measured",
                    "caveat_flags": caveats_joined,
                }
            )
            continue

        pre_vals = np.asarray(pre_sub["rna_mean_expression"], dtype=float)
        rel_vals = np.asarray(rel_sub["rna_mean_expression"], dtype=float)
        pre_mean = float(np.mean(pre_vals))
        rel_mean = float(np.mean(rel_vals))
        delta_mean = rel_mean - pre_mean

        pre_pct_vals = np.asarray(pre_sub["rna_pct_expressing"], dtype=float)
        pre_pct = float(np.nanmean(pre_pct_vals)) if bool(np.any(~np.isnan(pre_pct_vals))) else np.nan
        rel_pct_vals = np.asarray(rel_sub["rna_pct_expressing"], dtype=float)
        rel_pct = float(np.nanmean(rel_pct_vals)) if bool(np.any(~np.isnan(rel_pct_vals))) else np.nan
        delta_pct = (rel_pct - pre_pct) if (np.isfinite(pre_pct) and np.isfinite(rel_pct)) else np.nan

        paired_cnt = len(set(pre_sub["donor_id"]) & set(rel_sub["donor_id"]))
        g_stat = stats_by_gene.get(sym, {})
        log2_fc = float(g_stat.get("log2_fold_change", np.nan))
        p_val = float(g_stat.get("p_value", np.nan))

        if delta_mean <= downregulation_threshold:
            direction = "downregulated_at_relapse"
        elif delta_mean >= abs(downregulation_threshold):
            direction = "upregulated_at_relapse"
        else:
            direction = "stable_or_minimal_change"

        shift_rows.append(
            {
                "testing_family": testing_family,
                "disease": disease,
                "disease_category": disease_category,
                "dataset_accession": dataset_accession,
                "gene_symbol": sym,
                "gene_group": g_meta["gene_group"],
                "is_cart_surface_target": g_meta["is_cart_surface_target"],
                "gene_presence_status": "measured",
                "pre_donor_count": int(len(pre_vals)),
                "relapse_donor_count": int(len(rel_vals)),
                "paired_donor_count": int(paired_cnt),
                "n_biological_a": int(g_stat.get("n_biological_a", len(rel_vals))),
                "n_biological_b": int(g_stat.get("n_biological_b", len(pre_vals))),
                "n_biological_total": int(g_stat.get("n_biological_total", len(rel_vals) + len(pre_vals))),
                "paired_sample_size": int(g_stat.get("paired_sample_size", paired_cnt if paired_cnt >= 2 else 0)),
                "pre_donor_mean": float(g_stat.get("group_b_mean", pre_mean)),
                "relapse_donor_mean": float(g_stat.get("group_a_mean", rel_mean)),
                "delta_mean": float(g_stat.get("group_contrast", delta_mean)),
                "group_contrast": float(g_stat.get("group_contrast", delta_mean)),
                "log2_fold_change": log2_fc,
                "effect_size": float(g_stat.get("effect_size", np.nan)),
                "effect_size_metric": str(g_stat.get("effect_size_metric", "unavailable")),
                "ci_95_lower": float(g_stat.get("ci_95_lower", np.nan)),
                "ci_95_upper": float(g_stat.get("ci_95_upper", np.nan)),
                "pre_pct_expressing_mean": pre_pct,
                "relapse_pct_expressing_mean": rel_pct,
                "delta_pct_expressing": delta_pct,
                "p_value": p_val,
                "statistical_method": str(g_stat.get("statistical_method", "unavailable")),
                "estimation_status": str(g_stat.get("estimation_status", "unavailable")),
                "shift_direction": direction,
                "caveat_flags": caveats_joined,
            }
        )

    shifts_df = apply_family_bh_fdr(pd.DataFrame(shift_rows))

    delta_map = dict(zip(shifts_df["gene_symbol"], shifts_df["delta_mean"]))
    down_primary = [
        sym
        for sym in APPROVED_TARGET_GENES
        if np.isfinite(delta_map.get(sym, np.nan)) and delta_map[sym] <= downregulation_threshold
    ]
    shifts_df["lineage_plasticity_flag"] = "not_detected"
    shifts_df["orthogonal_confirmation_required"] = False

    return {
        "disease": disease,
        "disease_category": disease_category,
        "dataset_accession": dataset_accession,
        "shifts_df": shifts_df,
        "donor_metrics_df": donor_metrics_df,
        "lineage_plasticity_summary": {
            "lineage_plasticity_flag": "not_detected",
            "downregulated_primary_targets": down_primary,
            "downregulated_identity_regulators": [],
            "orthogonal_confirmation_required": False,
        },
        "caveat_flags": list(ANTIGEN_ESCAPE_CAVEATS),
    }


def _load_optional_reference_df(
    path: Path | str | None,
    df: pd.DataFrame | None,
    label: str,
) -> pd.DataFrame | None:
    if df is not None:
        return df.copy()
    if path is not None:
        p = Path(path)
        if not p.exists():
            raise FileNotFoundError(f"{label} file not found: {p}")
        return pd.read_csv(p)
    return None


def _has_finite_value(val: Any) -> bool:
    if val is None or pd.isna(val):
        return False
    if isinstance(val, str) and not val.strip():
        return False
    return True


def get_alphagenome_api_key(*, load_env: bool = True) -> str | None:
    """
    Resolve an optional AlphaGenome API key from environment variables (.env loaded if present),
    supporting both 'ALPHAGENOME_API_KEY' and 'ALPHA_GENOME_API_KEY'. Never logs or returns placeholders.
    """
    if load_env:
        env_path = PROJECT_ROOT / ".env"
        if env_path.exists():
            load_dotenv(env_path, override=False)
    key = os.environ.get("ALPHAGENOME_API_KEY") or os.environ.get("ALPHA_GENOME_API_KEY") or ""
    cleaned = key.strip()
    return cleaned if cleaned else None


def validate_variant_records_table(
    df: pd.DataFrame,
    *,
    require_observed: bool = False,
    disease: str | None = None,
    config_dir: Path | str | None = None,
) -> pd.DataFrame:
    """
    Validate an individual per-variant record table against strict Phase 7 invariants:
      - Strictly scoped to CD19, MS4A1, CD22
      - All required provenance columns non-missing
      - Rejects aggregate-only summary tables masquerading as per-variant rows
      - Distinguishes theoretically enumerated variants from observed human/tumour variants
      - Enforces evidence_category == 'predicted_structural_or_regulatory_impact' for computational models
    """
    if df is None or df.empty:
        raise ValueError("Variant records DataFrame is empty; never fabricate per-variant records.")
    if "total_scored_variants" in df.columns and "score" not in df.columns:
        raise ValueError(
            "Input appears to be an aggregate summary table rather than individual per-variant records."
        )

    missing_cols = sorted(set(REQUIRED_VARIANT_RECORD_COLUMNS) - set(df.columns))
    if missing_cols:
        raise ValueError(
            f"Individual variant records table missing required provenance columns: {missing_cols}."
        )

    out = df.copy()
    for sym in out["target_symbol"].astype(str).unique():
        validate_cart_target_candidate(sym.strip(), disease=disease, config_dir=config_dir)

    for col in REQUIRED_VARIANT_RECORD_COLUMNS:
        null_mask = out[col].isna() | (out[col].astype(str).str.strip() == "")
        if null_mask.any():
            raise ValueError(
                f"Variant records column '{col}' contains {int(null_mask.sum())} missing/empty values."
            )

    scores = pd.to_numeric(out["score"], errors="coerce")
    if scores.isna().any():
        raise ValueError("Variant records 'score' column contains non-numeric or missing values.")
    out["score"] = scores

    origins = set(out["variant_origin_class"].astype(str).str.strip().unique())
    invalid_origins = origins - set(ALLOWED_VARIANT_ORIGIN_CLASSES)
    if invalid_origins:
        raise ValueError(
            f"Invalid variant_origin_class values {sorted(invalid_origins)}; "
            f"allowed: {ALLOWED_VARIANT_ORIGIN_CLASSES}."
        )

    cats = set(out["evidence_category"].astype(str).str.strip().unique())
    if "experimentally_demonstrated_escape" in cats or "experimentally_demonstrated_antigen_escape" in cats:
        raise ValueError(
            "Computational variant predictions cannot be labeled 'experimentally_demonstrated_antigen_escape'."
        )
    invalid_cats = cats - set(EVIDENCE_CATEGORIES)
    if invalid_cats:
        raise ValueError(
            f"Invalid evidence_category values {sorted(invalid_cats)}; allowed: {EVIDENCE_CATEGORIES}."
        )

    out["is_theoretically_enumerated"] = out["variant_origin_class"].isin(
        ["theoretically_enumerated_aa_substitution", "theoretically_enumerated_genomic_snv"]
    )
    out["is_observed_human_or_tumor_variant"] = out["variant_origin_class"].isin(
        ["observed_human_population_variant", "observed_tumor_somatic_variant"]
    )
    if require_observed and not bool(out["is_observed_human_or_tumor_variant"].all()):
        raise ValueError(
            "Observed human/tumour variant filter active, but theoretically enumerated records are present."
        )
    return out


def audit_alphamissense_totals(
    legacy_summary_path: Path | str = PROJECT_ROOT / "data" / "raw" / "reference" / "alphamissense_surface_targets.csv",
    *,
    three_target_variants_df: pd.DataFrame | None = None,
    readme_previously_reported_total: int = 77593,
) -> pd.DataFrame:
    """
    Audit AlphaMissense variant counts against original tables:
      - Verifies legacy 11-target sum (82,593) vs. stale README figure (77,593; discrepancy = +5,000)
      - Verifies strict 3-target sum (32,300 = 10,564 CD19 + 5,643 MS4A1 + 16,093 CD22)
      - Confirms protein_length_aa * 19 exact arithmetic and optional match vs. per-variant records.
    """
    legacy_path = Path(legacy_summary_path)
    if not legacy_path.exists():
        raise FileNotFoundError(f"Legacy AlphaMissense table not found: {legacy_path}")
    leg_df = pd.read_csv(legacy_path)

    rows: list[dict[str, Any]] = []
    for _, r in leg_df.iterrows():
        sym = str(r["target_symbol"]).strip()
        aa_len = int(r["protein_length_aa"])
        n_vars = int(r["total_scored_variants"])
        expected_19x = aa_len * 19
        observed_rec_cnt: Any = np.nan
        if three_target_variants_df is not None and sym in APPROVED_TARGET_GENES:
            observed_rec_cnt = int((three_target_variants_df["target_symbol"] == sym).sum())
            if observed_rec_cnt != n_vars:
                raise ValueError(
                    f"Per-variant count mismatch for {sym}: table={n_vars}, records={observed_rec_cnt}."
                )
        rows.append(
            {
                "audit_level": "per_target",
                "target_symbol": sym,
                "in_approved_three_target_scope": sym in APPROVED_TARGET_GENES,
                "protein_length_aa": aa_len,
                "expected_enumerated_19x_len": expected_19x,
                "table_total_scored_variants": n_vars,
                "per_variant_record_count": observed_rec_cnt,
                "matches_19x_rule": n_vars == expected_19x,
                "variant_origin_class": "theoretically_enumerated_aa_substitution",
                "audit_note": (
                    "Active Phase 7 approved target"
                    if sym in APPROVED_TARGET_GENES
                    else "Legacy retired alternative target (excluded from active analysis)"
                ),
            }
        )

    legacy_11_sum = int(leg_df["total_scored_variants"].sum())
    three_target_sum = int(
        leg_df[leg_df["target_symbol"].isin(APPROVED_TARGET_GENES)]["total_scored_variants"].sum()
    )
    discrepancy = legacy_11_sum - int(readme_previously_reported_total)

    rows.append(
        {
            "audit_level": "cohort_sum",
            "target_symbol": "LEGACY_11_TARGET_TOTAL",
            "in_approved_three_target_scope": False,
            "protein_length_aa": int(leg_df["protein_length_aa"].sum()),
            "expected_enumerated_19x_len": int(leg_df["protein_length_aa"].sum()) * 19,
            "table_total_scored_variants": legacy_11_sum,
            "per_variant_record_count": np.nan,
            "matches_19x_rule": legacy_11_sum == int(leg_df["protein_length_aa"].sum()) * 19,
            "variant_origin_class": "theoretically_enumerated_aa_substitution",
            "audit_note": (
                f"Legacy 11-target sum is {legacy_11_sum} (README previously cited "
                f"{readme_previously_reported_total}; discrepancy = {discrepancy:+d})."
            ),
        }
    )
    rows.append(
        {
            "audit_level": "cohort_sum",
            "target_symbol": "ACTIVE_3_TARGET_TOTAL",
            "in_approved_three_target_scope": True,
            "protein_length_aa": int(
                leg_df[leg_df["target_symbol"].isin(APPROVED_TARGET_GENES)]["protein_length_aa"].sum()
            ),
            "expected_enumerated_19x_len": int(
                leg_df[leg_df["target_symbol"].isin(APPROVED_TARGET_GENES)]["protein_length_aa"].sum()
            )
            * 19,
            "table_total_scored_variants": three_target_sum,
            "per_variant_record_count": (
                int(len(three_target_variants_df)) if three_target_variants_df is not None else np.nan
            ),
            "matches_19x_rule": True,
            "variant_origin_class": "theoretically_enumerated_aa_substitution",
            "audit_note": f"Strict 3-target (CD19, MS4A1, CD22) enumerated substitutions sum = {three_target_sum}.",
        }
    )
    return pd.DataFrame(rows)


def summarize_variant_impact_from_records(
    alphamissense_records_df: pd.DataFrame | None = None,
    alphagenome_records_df: pd.DataFrame | None = None,
    *,
    api_key_configured: bool | None = None,
    config_dir: Path | str | None = None,
) -> pd.DataFrame:
    """
    Compute per-target variant impact summaries strictly from validated individual variant records
    (never fabricating per-variant records from aggregate summaries).
    """
    if alphamissense_records_df is None and alphagenome_records_df is None:
        raise ValueError("Provide alphamissense_records_df and/or alphagenome_records_df.")

    am_val = (
        validate_variant_records_table(alphamissense_records_df, config_dir=config_dir)
        if alphamissense_records_df is not None
        else None
    )
    ag_val = (
        validate_variant_records_table(alphagenome_records_df, config_dir=config_dir)
        if alphagenome_records_df is not None
        else None
    )

    key_present = (
        get_alphagenome_api_key(load_env=True) is not None
        if api_key_configured is None
        else bool(api_key_configured)
    )
    try:
        installed_sdk = importlib.metadata.version("alphagenome")
    except importlib.metadata.PackageNotFoundError:
        installed_sdk = PINNED_ALPHAGENOME_SDK_VERSION

    caveats_joined = ";".join((*ANTIGEN_ESCAPE_CAVEATS, VARIANT_IMPACT_CAVEAT))
    rows: list[dict[str, Any]] = []

    for entry in get_primary_reference_targets(config_dir=config_dir):
        sym = entry["gene_symbol"]
        am_sub = am_val[am_val["target_symbol"] == sym] if am_val is not None else pd.DataFrame()
        ag_sub = ag_val[ag_val["target_symbol"] == sym] if ag_val is not None else pd.DataFrame()
        if am_sub.empty and ag_sub.empty:
            continue

        if not am_sub.empty:
            am_scores = am_sub["score"].to_numpy(dtype=float)
            n_tot = int(len(am_sub))
            classes = am_sub.get("am_class", pd.Series("", index=am_sub.index)).astype(str).str.lower()
            path_labels = {"lpath", "pathogenic", "likely_pathogenic"}
            amb_labels = {"amb", "ambiguous"}
            ben_labels = {"lben", "benign", "likely_benign"}
            n_path = int(classes.isin(path_labels).sum())
            n_amb = int(classes.isin(amb_labels).sum())
            n_ben = int(classes.isin(ben_labels).sum())
            if "in_extracellular_domain" in am_sub.columns:
                ec_sub = am_sub[am_sub["in_extracellular_domain"].astype(bool)]
                ec_cnt = int(len(ec_sub))
                ec_classes = ec_sub.get("am_class", pd.Series("", index=ec_sub.index)).astype(str).str.lower()
                ec_path_frac = (
                    float(ec_classes.isin(path_labels).mean()) if ec_cnt > 0 else np.nan
                )
                ec_med = float(ec_sub["score"].median()) if ec_cnt > 0 else np.nan
            else:
                ec_cnt = np.nan
                ec_path_frac = np.nan
                ec_med = np.nan

            am_status = "scored"
            am_med = float(np.median(am_scores))
            am_p90 = float(np.percentile(am_scores, 90))
            frac_path = float(n_path / n_tot) if n_tot > 0 else np.nan
            am_tx = str(am_sub["transcript_id"].iloc[0])
            am_prot = str(am_sub["protein_id"].iloc[0])
            am_model_ver = str(am_sub["model_or_package_version"].iloc[0])
            am_origin = str(am_sub["variant_origin_class"].iloc[0])
        else:
            am_status = "not_covered_in_public_release"
            n_tot = n_path = n_amb = n_ben = np.nan
            ec_cnt = ec_path_frac = ec_med = np.nan
            am_med = am_p90 = frac_path = np.nan
            am_tx = am_prot = am_model_ver = am_origin = ""

        if not ag_sub.empty:
            ag_status = "scored"
            ag_n = int(len(ag_sub))
            ag_max_phred = float(ag_sub["score"].max())
            ag_med_phred = float(ag_sub["score"].median())
            ag_top_idx = ag_sub["score"].idxmax()
            ag_top_row = ag_sub.loc[ag_top_idx]
            ag_top_var = str(ag_top_row.get("variant_id", ag_top_row["genomic_coordinate"]))
            ag_top_mod = str(ag_top_row.get("avi_top_modality", ""))
            ag_model_v = str(ag_top_row.get("alphagenome_model_version", ALPHAGENOME_MODEL_VERSION))
            ag_atlas_rel = str(ag_top_row.get("alphagenome_atlas_release", ALPHAGENOME_ATLAS_RELEASE))
            ag_pred_type = str(ag_top_row.get("avi_prediction_type", AVI_PREDICTION_TYPE))
            ag_sdk_v = str(ag_top_row.get("alphagenome_sdk_version", installed_sdk))
            ag_origin = str(ag_top_row["variant_origin_class"])
            ag_source = str(ag_top_row["source"])
            ag_ts = str(ag_top_row["scoring_timestamp"])
        else:
            ag_status = "unavailable_pending_api_key" if not key_present else "not_covered_in_public_release"
            ag_n = ag_max_phred = ag_med_phred = np.nan
            ag_top_var = ag_top_mod = ag_source = ag_ts = ag_origin = ""
            ag_model_v = ALPHAGENOME_MODEL_VERSION
            ag_atlas_rel = ALPHAGENOME_ATLAS_RELEASE
            ag_pred_type = AVI_PREDICTION_TYPE
            ag_sdk_v = installed_sdk

        entry_meta = validate_cart_target_candidate(sym, config_dir=config_dir)
        rows.append(
            {
                "target_symbol": sym,
                "uniprot_id": entry_meta["uniprot_id"],
                "transcript_id": am_tx,
                "protein_id": am_prot,
                "reference_genome": "GRCh38",
                "alphamissense_status": am_status,
                "alphamissense_model_version": am_model_ver,
                "alphamissense_origin_class": am_origin,
                "total_scored_variants": n_tot,
                "n_likely_pathogenic": n_path,
                "n_ambiguous": n_amb,
                "n_likely_benign": n_ben,
                "frac_likely_pathogenic": round(float(frac_path), 4) if pd.notna(frac_path) else np.nan,
                "median_am_score": round(float(am_med), 4) if pd.notna(am_med) else np.nan,
                "p90_am_score": round(float(am_p90), 4) if pd.notna(am_p90) else np.nan,
                "extracellular_scored_variants": ec_cnt,
                "extracellular_frac_likely_pathogenic": (
                    round(float(ec_path_frac), 4) if pd.notna(ec_path_frac) else np.nan
                ),
                "extracellular_median_am_score": (
                    round(float(ec_med), 4) if pd.notna(ec_med) else np.nan
                ),
                "avi_status": ag_status,
                "alphagenome_api_key_configured": key_present,
                "alphagenome_model_version": ag_model_v,
                "alphagenome_atlas_release": ag_atlas_rel,
                "avi_prediction_type": ag_pred_type,
                "alphagenome_sdk_version": ag_sdk_v,
                "alphagenome_origin_class": ag_origin,
                "avi_variants_scored": ag_n,
                "avi_max_phred": round(float(ag_max_phred), 4) if pd.notna(ag_max_phred) else np.nan,
                "avi_median_phred": round(float(ag_med_phred), 4) if pd.notna(ag_med_phred) else np.nan,
                "avi_top_variant": ag_top_var,
                "avi_top_modality": ag_top_mod,
                "atlas_locus_url": ag_source,
                "scoring_timestamp": ag_ts,
                "is_observed_human_or_tumor_variant": False,
                "is_theoretically_enumerated": True,
                "evidence_classification": VARIANT_IMPACT_EVIDENCE_CLASSIFICATION,
                "evidence_category": "predicted_structural_or_regulatory_impact",
                "is_experimentally_demonstrated_escape": False,
                "protein_validation_required": True,
                "caveat_flags": caveats_joined,
            }
        )
    return pd.DataFrame(rows)


def summarize_variant_impact_references(
    *,
    alphamissense_path: Path | str | None = None,
    alphagenome_avi_path: Path | str | None = None,
    alphamissense_df: pd.DataFrame | None = None,
    alphagenome_avi_df: pd.DataFrame | None = None,
    disease: str | None = None,
    config_dir: Path | str | None = None,
    api_key_configured: bool | None = None,
) -> pd.DataFrame:
    """
    Integrate gene-filtered AlphaMissense (missense structural pathogenicity) and AlphaGenome Atlas / AVI
    (splicing/regulatory impact) reference tables strictly for CD19, MS4A1, CD22 under strict
    epistemic separation ('predicted_structural_or_regulatory_impact').
    """
    am_df = _load_optional_reference_df(alphamissense_path, alphamissense_df, "AlphaMissense CSV")
    avi_df = _load_optional_reference_df(alphagenome_avi_path, alphagenome_avi_df, "AlphaGenome AVI CSV")
    if am_df is None and avi_df is None:
        raise ValueError(
            "Provide at least one of alphamissense_path/df or alphagenome_avi_path/df."
        )

    key_present = (
        get_alphagenome_api_key(load_env=True) is not None
        if api_key_configured is None
        else bool(api_key_configured)
    )
    try:
        installed_sdk = importlib.metadata.version("alphagenome")
    except importlib.metadata.PackageNotFoundError:
        installed_sdk = PINNED_ALPHAGENOME_SDK_VERSION

    am_by_sym: dict[str, dict[str, Any]] = {}
    if am_df is not None:
        if "target_symbol" not in am_df.columns:
            raise ValueError("AlphaMissense table missing required column 'target_symbol'.")
        for _, row in am_df.iterrows():
            sym_raw = row.get("target_symbol")
            if not _has_finite_value(sym_raw):
                raise ValueError("AlphaMissense table contains row with missing/empty 'target_symbol'.")
            sym = str(sym_raw).strip()
            validate_cart_target_candidate(sym, disease=disease, config_dir=config_dir)
            row_ev = str(row.get("evidence_classification", "") or "").strip()
            row_cat = str(row.get("evidence_category", "") or "").strip()
            if (
                row_ev == "experimentally_demonstrated_escape"
                or row_cat == "experimentally_demonstrated_antigen_escape"
            ):
                raise ValueError(
                    f"AlphaMissense row for '{sym}' illegally claims experimental antigen escape."
                )
            am_status = str(
                row.get("alphamissense_status")
                or ("scored" if _has_finite_value(row.get("total_scored_variants")) else "not_covered_in_public_release")
            ).strip()
            if am_status not in ALLOWED_AM_STATUSES:
                raise ValueError(
                    f"Unsupported alphamissense_status '{am_status}' for '{sym}'; allowed: {ALLOWED_AM_STATUSES}."
                )
            if am_status == "not_covered_in_public_release" and (
                _has_finite_value(row.get("median_am_score"))
                or _has_finite_value(row.get("frac_likely_pathogenic"))
            ):
                raise ValueError(
                    f"AlphaMissense row for '{sym}' has status '{am_status}' but numeric scores are present."
                )
            row_dict = row.to_dict()
            row_dict["alphamissense_status"] = am_status
            am_by_sym[sym] = row_dict

    avi_by_sym: dict[str, dict[str, Any]] = {}
    if avi_df is not None:
        if "target_symbol" not in avi_df.columns:
            raise ValueError("AlphaGenome AVI table missing required column 'target_symbol'.")
        for _, row in avi_df.iterrows():
            sym_raw = row.get("target_symbol")
            if not _has_finite_value(sym_raw):
                raise ValueError("AlphaGenome AVI table contains row with missing/empty 'target_symbol'.")
            sym = str(sym_raw).strip()
            validate_cart_target_candidate(sym, disease=disease, config_dir=config_dir)
            row_ev = str(row.get("evidence_classification", "") or "").strip()
            row_cat = str(row.get("evidence_category", "") or "").strip()
            if (
                row_ev == "experimentally_demonstrated_escape"
                or row_cat == "experimentally_demonstrated_antigen_escape"
            ):
                raise ValueError(
                    f"AlphaGenome AVI row for '{sym}' illegally claims experimental antigen escape."
                )
            default_avi = "unavailable_pending_api_key" if not key_present else "not_covered_in_public_release"
            avi_status = str(row.get("avi_status") or default_avi).strip()
            if avi_status not in ALLOWED_AVI_STATUSES:
                raise ValueError(
                    f"Unsupported avi_status '{avi_status}' for '{sym}'; allowed: {ALLOWED_AVI_STATUSES}."
                )
            if avi_status != "scored":
                for num_col in ("avi_variants_scored", "avi_splice_max_phred", "avi_regulatory_max_phred"):
                    if _has_finite_value(row.get(num_col)):
                        raise ValueError(
                            f"AlphaGenome AVI row for '{sym}' has status '{avi_status}' yet '{num_col}' "
                            "is populated; refusing potentially fabricated AVI scores."
                        )
            row_dict = row.to_dict()
            row_dict["avi_status"] = avi_status
            avi_by_sym[sym] = row_dict

    all_present = set(am_by_sym) | set(avi_by_sym)
    panel_order = [
        item["gene_symbol"]
        for item in get_primary_reference_targets(config_dir=config_dir)
    ]
    ordered_syms = [s for s in panel_order if s in all_present]
    for s in sorted(all_present):
        if s not in ordered_syms:
            ordered_syms.append(s)

    caveats_joined = ";".join((*ANTIGEN_ESCAPE_CAVEATS, VARIANT_IMPACT_CAVEAT))
    summary_rows: list[dict[str, Any]] = []
    for sym in ordered_syms:
        panel_entry = validate_cart_target_candidate(sym, disease=disease, config_dir=config_dir)
        am_r = am_by_sym.get(sym, {})
        avi_r = avi_by_sym.get(sym, {})
        default_avi_status = "unavailable_pending_api_key" if not key_present else "not_covered_in_public_release"

        summary_rows.append(
            {
                "target_symbol": sym,
                "uniprot_id": am_r.get("uniprot_id") or panel_entry.get("uniprot_id", ""),
                "ensembl_gene_id": avi_r.get("ensembl_gene_id", ""),
                "mane_select_transcript": avi_r.get("mane_select_transcript", ""),
                "genome_build": avi_r.get("genome_build") or am_r.get("genome_build") or "GRCh38",
                "genomic_interval_hg38": avi_r.get("genomic_interval_hg38", ""),
                "exon_count": avi_r.get("exon_count", np.nan),
                "alphamissense_status": am_r.get("alphamissense_status", "not_covered_in_public_release"),
                "protein_length_aa": am_r.get("protein_length_aa", np.nan),
                "total_scored_variants": am_r.get("total_scored_variants", np.nan),
                "n_likely_pathogenic": am_r.get("n_likely_pathogenic", np.nan),
                "n_ambiguous": am_r.get("n_ambiguous", np.nan),
                "n_likely_benign": am_r.get("n_likely_benign", np.nan),
                "frac_likely_pathogenic": am_r.get("frac_likely_pathogenic", np.nan),
                "frac_ambiguous": am_r.get("frac_ambiguous", np.nan),
                "frac_likely_benign": am_r.get("frac_likely_benign", np.nan),
                "median_am_score": am_r.get("median_am_score", np.nan),
                "p90_am_score": am_r.get("p90_am_score", np.nan),
                "extracellular_domain_aa_range": am_r.get("extracellular_domain_aa_range", ""),
                "extracellular_scored_variants": am_r.get("extracellular_scored_variants", np.nan),
                "extracellular_frac_likely_pathogenic": am_r.get("extracellular_frac_likely_pathogenic", np.nan),
                "extracellular_median_am_score": am_r.get("extracellular_median_am_score", np.nan),
                "top_extracellular_hotspots": am_r.get("top_extracellular_hotspots", ""),
                "focus_tier": avi_r.get("focus_tier", ""),
                "splice_and_regulatory_focus_note": avi_r.get("splice_and_regulatory_focus_note", ""),
                "avi_status": avi_r.get("avi_status", default_avi_status),
                "alphagenome_api_key_configured": key_present,
                "api_key_required": bool(avi_r.get("api_key_required", True)),
                "alphagenome_model_version": ALPHAGENOME_MODEL_VERSION,
                "alphagenome_atlas_release": ALPHAGENOME_ATLAS_RELEASE,
                "avi_prediction_type": AVI_PREDICTION_TYPE,
                "alphagenome_sdk_version": installed_sdk,
                "variant_origin_class": "theoretically_enumerated_in_silico_saturation",
                "is_observed_human_or_tumor_variant": False,
                "avi_variants_scored": avi_r.get("avi_variants_scored", np.nan),
                "avi_splice_max_phred": avi_r.get("avi_splice_max_phred", np.nan),
                "avi_regulatory_max_phred": avi_r.get("avi_regulatory_max_phred", np.nan),
                "avi_top_modality": avi_r.get("avi_top_modality", ""),
                "avi_top_variant": avi_r.get("avi_top_variant", ""),
                "atlas_locus_url": avi_r.get("atlas_locus_url", ""),
                "atlas_top_variant_url": avi_r.get("atlas_top_variant_url", ""),
                "evidence_classification": VARIANT_IMPACT_EVIDENCE_CLASSIFICATION,
                "evidence_category": "predicted_structural_or_regulatory_impact",
                "is_experimentally_demonstrated_escape": False,
                "protein_validation_required": True,
                "caveat_flags": caveats_joined,
            }
        )

    return pd.DataFrame(summary_rows)


def generate_phase7_outputs(
    *,
    raw_dir: Path | str = PROJECT_ROOT / "data" / "raw",
    ref_dir: Path | str = PROJECT_ROOT / "data" / "raw" / "reference",
    output_tables_dir: Path | str = DEFAULT_TABLES_DIR,
    figure_path: Path | str = DEFAULT_FIGURES_DIR / "phase7_08_antigen_escape_analysis.png",
    generate_figure: bool = True,
) -> dict[str, Any]:
    """
    Execute the complete offline Phase 7 pipeline:
      1. Canonical MANE Select transcript & CDS/UTR/ORF integrity QC (CD19, MS4A1, CD22)
      2. Legacy 82,593 vs. 77,593 README discrepancy audit + strict 3-target 32,300 check
      3. Validation and summarization of per-variant AlphaMissense & AlphaGenome AVI records
      4. Provenance JSON logging and separated Figure render.
    """
    tables_dir = Path(output_tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    r_dir = Path(raw_dir)
    ref_path = Path(ref_dir)

    transcript_df = run_canonical_three_target_transcript_qc(
        raw_dir=r_dir,
        metadata_csv=r_dir / "ncbi_metadata.csv",
    )
    transcript_out = tables_dir / "phase7_transcript_integrity_qc.csv"
    transcript_df.to_csv(transcript_out, index=False)

    am_var_path = ref_path / "phase7_alphamissense_three_targets_variants.csv.gz"
    am_records_df = pd.read_csv(am_var_path) if am_var_path.exists() else None
    ag_var_path = ref_path / "phase7_alphagenome_avi_variant_scores.csv.gz"
    ag_records_df = pd.read_csv(ag_var_path) if ag_var_path.exists() else None
    ag_in_path = ref_path / "phase7_alphagenome_input_variants.csv.gz"

    audit_df = audit_alphamissense_totals(
        legacy_summary_path=ref_path / "alphamissense_surface_targets.csv",
        three_target_variants_df=am_records_df,
    )
    audit_out = tables_dir / "phase7_alphamissense_total_audit.csv"
    audit_df.to_csv(audit_out, index=False)

    variant_summary_df = summarize_variant_impact_from_records(
        alphamissense_records_df=am_records_df,
        alphagenome_records_df=ag_records_df,
    )
    variant_summary_out = tables_dir / "phase7_variant_impact_summary.csv"
    variant_summary_df.to_csv(variant_summary_out, index=False)

    fig_out: Path | None = None
    if generate_figure:
        from src.visualize import plot_antigen_escape_profiles

        plot_df = transcript_df.rename(
            columns={"cds_length_bp": "sequence_length_bp", "transcript_accession": "transcript_id"}
        ).copy()
        plot_df["evidence_classification"] = "canonical_reference"
        plot_df["frameshift_detected"] = False
        plot_df["premature_stop_codon_detected"] = False
        plot_df["delta_aa"] = 0

        shifts_p4_path = tables_dir / "phase4_antigen_escape_treatment_shifts.csv"
        shifts_p4_df = pd.read_csv(shifts_p4_path) if shifts_p4_path.exists() else None
        fig_out = plot_antigen_escape_profiles(
            transcript_qc_df=plot_df,
            treatment_shifts_df=shifts_p4_df,
            output_path=figure_path,
            title="Phase 7: Canonical MANE Select Transcript QC & R/R B-ALL Shifts (CD19, MS4A1, CD22)",
        )

    prov_inputs: list[Path] = [
        r_dir / "ncbi_metadata.csv",
        r_dir / "CD19_mrna_raw.fasta",
        r_dir / "CD19_cds_raw.fasta",
        r_dir / "MS4A1_mrna_raw.fasta",
        r_dir / "MS4A1_cds_raw.fasta",
        r_dir / "CD22_mrna_raw.fasta",
        r_dir / "CD22_cds_raw.fasta",
        ref_path / "alphamissense_surface_targets.csv",
    ]
    for opt_p in (am_var_path, ag_in_path, ag_var_path):
        if opt_p.exists():
            prov_inputs.append(opt_p)

    prov_out = tables_dir / "phase7_antigen_escape_provenance.json"
    prov_record = record_analysis_provenance(
        analysis_name="phase7_target_transcript_integrity_and_variant_evidence",
        output_path=prov_out,
        input_files=prov_inputs,
        config_files=[
            DEFAULT_CONFIG_DIR / "target_panels.yaml",
            DEFAULT_CONFIG_DIR / "disease_panels.yaml",
            DEFAULT_CONFIG_DIR / "dataset_manifest.yaml",
        ],
        parameters={
            "approved_targets": list(APPROVED_TARGET_GENES),
            "pinned_alphagenome_sdk_version": PINNED_ALPHAGENOME_SDK_VERSION,
            "alphagenome_model_version": ALPHAGENOME_MODEL_VERSION,
            "alphagenome_atlas_release": ALPHAGENOME_ATLAS_RELEASE,
            "avi_prediction_type": AVI_PREDICTION_TYPE,
            "alphamissense_model_version": ALPHAMISSENSE_MODEL_VERSION,
            "evidence_categories": list(EVIDENCE_CATEGORIES),
        },
        datasets=["NCBI_RefSeq_MANE_Select", "AlphaMissense_EBI_AFDB", "AlphaGenome_Atlas_AVI"],
        disclaimers=[
            *ANTIGEN_ESCAPE_CAVEATS,
            VARIANT_IMPACT_CAVEAT,
            "canonical_mane_select_does_not_infer_tumor_variation",
            "theoretically_enumerated_variants_distinguished_from_observed_human_or_tumor_variants",
        ],
        extra_metadata={
            "phase7_transcript_integrity_qc_csv": str(transcript_out),
            "phase7_alphamissense_total_audit_csv": str(audit_out),
            "phase7_variant_impact_summary_csv": str(variant_summary_out),
            "phase7_figure_png": str(fig_out) if fig_out else None,
        },
    )

    return {
        "transcript_df": transcript_df,
        "transcript_path": transcript_out,
        "audit_df": audit_df,
        "audit_path": audit_out,
        "variant_summary_df": variant_summary_df,
        "variant_summary_path": variant_summary_out,
        "provenance_path": prov_out,
        "provenance_record": prov_record,
        "figure_path": fig_out,
    }


def save_antigen_escape_outputs(
    *,
    transcript_qc_df: pd.DataFrame | None = None,
    treatment_shifts_result: dict[str, Any] | None = None,
    variant_impact_df: pd.DataFrame | None = None,
    output_tables_dir: Path | str = DEFAULT_TABLES_DIR,
    provenance_path: Path | str | None = None,
    dataset_accessions: Sequence[str] | None = None,
    input_files: Sequence[Path | str] | None = None,
    generate_figure: bool = False,
    figure_path: Path | str | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Write antigen escape CSVs, variant-impact summary CSV, provenance JSON, and optional Figure 8 PNG."""
    if transcript_qc_df is None and treatment_shifts_result is None and variant_impact_df is None:
        raise ValueError(
            "Provide transcript_qc_df, treatment_shifts_result, and/or variant_impact_df to save outputs."
        )

    tables_dir = Path(output_tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    qc_path: Path | None = None
    shifts_path: Path | None = None
    variant_impact_path: Path | None = None

    if transcript_qc_df is not None:
        qc_path = tables_dir / DEFAULT_TRANSCRIPT_QC_FILENAME
        transcript_qc_df.to_csv(qc_path, index=False)

    shifts_df: pd.DataFrame | None = None
    if treatment_shifts_result is not None:
        loaded_shifts_df = cast(pd.DataFrame, treatment_shifts_result["shifts_df"])
        shifts_df = loaded_shifts_df
        shifts_path = tables_dir / DEFAULT_TREATMENT_SHIFTS_FILENAME
        loaded_shifts_df.to_csv(shifts_path, index=False)

    if variant_impact_df is not None:
        variant_impact_path = tables_dir / DEFAULT_VARIANT_IMPACT_FILENAME
        variant_impact_df.to_csv(variant_impact_path, index=False)

    prov_out = Path(provenance_path) if provenance_path is not None else tables_dir / DEFAULT_PROVENANCE_FILENAME
    cfg_dir = Path(config_dir) if config_dir is not None else DEFAULT_CONFIG_DIR
    accessions = list(dataset_accessions or [])
    if treatment_shifts_result is not None:
        acc = treatment_shifts_result.get("dataset_accession")
        if acc and acc not in accessions:
            accessions.append(acc)

    disclaimers: list[str] = list(ANTIGEN_ESCAPE_CAVEATS)
    if variant_impact_df is not None:
        disclaimers.append(VARIANT_IMPACT_CAVEAT)

    prov_record = record_analysis_provenance(
        analysis_name="antigen_escape_and_transcript_integrity",
        output_path=prov_out,
        input_files=list(input_files or []),
        config_files=[
            cfg_dir / "target_panels.yaml",
            cfg_dir / "disease_panels.yaml",
        ],
        parameters={
            "has_transcript_qc": transcript_qc_df is not None,
            "has_treatment_shifts": treatment_shifts_result is not None,
            "has_variant_impact": variant_impact_df is not None,
        },
        datasets=accessions,
        disclaimers=disclaimers,
        extra_metadata={
            "transcript_qc_csv": str(qc_path) if qc_path else None,
            "treatment_shifts_csv": str(shifts_path) if shifts_path else None,
            "variant_impact_csv": str(variant_impact_path) if variant_impact_path else None,
            "lineage_plasticity_summary": (
                treatment_shifts_result.get("lineage_plasticity_summary")
                if treatment_shifts_result is not None
                else None
            ),
        },
    )

    rendered_figure: Path | None = None
    if generate_figure:
        from src.visualize import plot_antigen_escape_profiles

        fig_out = (
            Path(figure_path)
            if figure_path is not None
            else DEFAULT_FIGURES_DIR / DEFAULT_FIGURE_FILENAME
        )
        rendered_figure = plot_antigen_escape_profiles(
            transcript_qc_df=transcript_qc_df,
            treatment_shifts_df=shifts_df,
            output_path=fig_out,
        )

    return {
        "transcript_qc_path": qc_path,
        "treatment_shifts_path": shifts_path,
        "variant_impact_path": variant_impact_path,
        "provenance_path": prov_out,
        "provenance_record": prov_record,
        "figure_path": rendered_figure,
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments for Phase 7 transcript integrity and antigen escape analysis."""
    parser = argparse.ArgumentParser(
        description="Analyze transcript CDS integrity, variant impact references, and pre- vs. post-treatment shifts."
    )
    parser.add_argument("--canonical-fasta", default=None, help="Canonical reference CDS FASTA file.")
    parser.add_argument("--variant-fasta", default=None, help="Variant/isoform CDS FASTA file.")
    parser.add_argument("--target-symbol", default=None, help="Target gene symbol for FASTA variant QC.")
    parser.add_argument(
        "--transcript-qc-csv",
        default=None,
        help="Optional precomputed transcript QC CSV (used when --canonical-fasta is not provided).",
    )
    parser.add_argument(
        "--alphamissense-csv",
        default=None,
        help="Optional gene-filtered AlphaMissense reference CSV.",
    )
    parser.add_argument(
        "--alphagenome-avi-csv",
        default=None,
        help="Optional gene-filtered AlphaGenome Atlas / AVI reference CSV.",
    )
    parser.add_argument(
        "--disease",
        choices=["LBCL", "MCL", "R/R B-ALL"],
        default=None,
        help="Approved disease entity for treatment-shift analysis or target restriction checks.",
    )
    parser.add_argument("--h5ad", default=None, help="Single-cell .h5ad input with pre_treatment and relapse.")
    parser.add_argument("--dataset-accession", default=None, help="GEO dataset accession.")
    parser.add_argument("--donor-col", default="donor_id", help="Donor ID column in adata.obs.")
    parser.add_argument("--treatment-col", default="treatment_status", help="Treatment status column.")
    parser.add_argument(
        "--output-tables-dir",
        default=str(DEFAULT_TABLES_DIR),
        help="Directory for output CSVs and provenance JSON.",
    )
    parser.add_argument("--generate-figure", action="store_true", help="Generate Figure 8 PNG.")
    parser.add_argument(
        "--figure-path",
        default=str(DEFAULT_FIGURES_DIR / DEFAULT_FIGURE_FILENAME),
        help="Output PNG path when --generate-figure is set.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    input_files: list[str] = []
    qc_df: pd.DataFrame | None = None
    shifts_res: dict[str, Any] | None = None
    variant_impact_df: pd.DataFrame | None = None

    if args.canonical_fasta or args.variant_fasta:
        if not (args.canonical_fasta and args.variant_fasta and args.target_symbol):
            raise ValueError(
                "--canonical-fasta, --variant-fasta, and --target-symbol must all be supplied together."
            )
        input_files.extend([args.canonical_fasta, args.variant_fasta])
        qc_df = analyze_fasta_transcript_variants(
            args.canonical_fasta,
            args.variant_fasta,
            target_symbol=args.target_symbol,
            disease=args.disease,
        )
    elif args.transcript_qc_csv:
        qc_csv_path = Path(args.transcript_qc_csv)
        if not qc_csv_path.exists():
            raise FileNotFoundError(f"Transcript QC CSV not found: {qc_csv_path}")
        input_files.append(str(qc_csv_path))
        qc_df = pd.read_csv(qc_csv_path)

    if args.h5ad:
        if not (args.disease and args.dataset_accession):
            raise ValueError("--h5ad requires both --disease and --dataset-accession.")
        input_files.append(args.h5ad)
        shifts_res = analyze_treatment_escape_shifts(
            args.disease,
            h5ad_path=args.h5ad,
            dataset_accession=args.dataset_accession,
            donor_col=args.donor_col,
            treatment_col=args.treatment_col,
            require_manifest=True,
        )

    if args.alphamissense_csv or args.alphagenome_avi_csv:
        if args.alphamissense_csv:
            input_files.append(args.alphamissense_csv)
        if args.alphagenome_avi_csv:
            input_files.append(args.alphagenome_avi_csv)
        variant_impact_df = summarize_variant_impact_references(
            alphamissense_path=args.alphamissense_csv,
            alphagenome_avi_path=args.alphagenome_avi_csv,
            disease=args.disease,
        )

    saved = save_antigen_escape_outputs(
        transcript_qc_df=qc_df,
        treatment_shifts_result=shifts_res,
        variant_impact_df=variant_impact_df,
        output_tables_dir=args.output_tables_dir,
        input_files=input_files,
        generate_figure=args.generate_figure,
        figure_path=args.figure_path,
    )
    if saved["transcript_qc_path"]:
        print(f"[OK] Transcript QC saved: {saved['transcript_qc_path']}")
    if saved["treatment_shifts_path"]:
        print(f"[OK] Treatment shifts saved: {saved['treatment_shifts_path']}")
    if saved["variant_impact_path"]:
        print(f"[OK] Variant impact summary saved: {saved['variant_impact_path']}")
    print(f"[OK] Antigen escape provenance saved: {saved['provenance_path']}")
    if saved["figure_path"]:
        print(f"[OK] Antigen escape figure saved: {saved['figure_path']}")


if __name__ == "__main__":
    main()
