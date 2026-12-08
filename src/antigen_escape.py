"""Antigen escape, isoform ORF integrity, relapse shifts, and AlphaMissense/AlphaGenome AVI analyzer for CARTAtlas."""

import argparse
import os
from pathlib import Path
import sys
from typing import Any, Sequence, cast

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from dotenv import load_dotenv
import numpy as np
import pandas as pd
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.development_atlas import normalize_input_data  # noqa: E402
from src.disease_analysis import (  # noqa: E402
    _check_single_cohort_integrity,
    _normalize_ball_treatment_status,
    benjamini_hochberg_fdr,
    validate_approved_disease,
    validate_cohort_dataset,
)
from src.genoqc import VALID_DNA_BASES, analyze_single_sequence  # noqa: E402
from src.panels import (  # noqa: E402
    DEFAULT_CONFIG_DIR,
    EXPECTED_ORGANISM,
    EXPECTED_TAX_ID,
    get_alternative_surface_candidates,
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

LINEAGE_IDENTITY_REGULATORS = ("PAX5", "EBF1", "TCF3", "IKZF1")


def _strip_cds_suffix(transcript_id: str) -> str:
    cleaned = str(transcript_id).strip()
    if cleaned.endswith("_CDS"):
        return cleaned[:-4]
    return cleaned


def validate_isoform_identifiers(
    transcript_id: str,
    protein_id: str | None = None,
    target_symbol: str | None = None,
    disease: str | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """
    Validate transcript accession (NM_/XM_/NR_/ENST), optional protein accession (NP_/XP_/ENSP),
    and optional CAR-T target symbol without silent substitution.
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

    if only_atgc and usable_len >= 3:
        trimmed_seq = upper_seq[:usable_len]
        full_prot = str(Seq(trimmed_seq).translate(table="Standard", to_stop=False))
        if "*" in full_prot:
            stop_idx = full_prot.index("*")
            first_stop_pos = stop_idx + 1
            # Premature if the first stop appears before the terminal codon of an in-frame CDS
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
    }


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
    Assign a strict evidentiary classification tag so RNA isoform detection is never
    overclaimed as proven CAR-T antigen escape.
    """
    if has_experimental_escape_evidence:
        if not experimental_citation or not str(experimental_citation).strip():
            raise ValueError(
                "Classification 'experimentally_demonstrated_escape' requires a non-empty "
                "experimental_citation."
            )
        return "experimentally_demonstrated_escape", str(experimental_citation).strip()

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
        "RNA isoform variation without proven structural disruption or loss of surface CAR recognition.",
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
    reusing src/genoqc.py metrics and assigning strict evidentiary tags.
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

        rows.append(
            {
                "target_symbol": target_symbol,
                "organism": organism,
                "tax_id": tax_id,
                "transcript_id": var_id,
                "transcript_accession": var_val["transcript_accession"],
                "protein_id": var_val["protein_accession"] or "",
                "is_canonical_reference": False,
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
                "classification_rationale": rationale,
                "experimental_citation": str(meta.get("experimental_citation") or ""),
                "protein_validation_required": ev_class != "experimentally_demonstrated_escape",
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
    Quantify donor-aware pre_treatment vs. relapse expression shifts across primary targets,
    alternative surface candidates, and B-cell identity regulators (PAX5, EBF1, TCF3, IKZF1).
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
    alt_syms = [
        item["gene_symbol"]
        for item in get_alternative_surface_candidates(disease=disease, config_dir=config_dir)
    ]

    tracked_genes: list[dict[str, Any]] = []
    seen_syms: set[str] = set()
    for sym in primary_syms:
        if sym not in seen_syms:
            tracked_genes.append(
                {"gene_symbol": sym, "gene_group": "primary_reference", "is_cart_surface_target": True}
            )
            seen_syms.add(sym)
    for sym in alt_syms:
        if sym not in seen_syms:
            tracked_genes.append(
                {
                    "gene_symbol": sym,
                    "gene_group": "alternative_surface_candidate",
                    "is_cart_surface_target": True,
                }
            )
            seen_syms.add(sym)
    for sym in LINEAGE_IDENTITY_REGULATORS:
        if sym not in seen_syms:
            tracked_genes.append(
                {
                    "gene_symbol": sym,
                    "gene_group": "bcell_identity_regulator",
                    "is_cart_surface_target": False,
                }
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

    for grp_key, grp_meta in meta_filtered.groupby(
        ["_norm_treatment", donor_col], sort=False
    ):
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
                    "pre_donor_mean": np.nan,
                    "relapse_donor_mean": np.nan,
                    "delta_mean": np.nan,
                    "log2_fold_change": np.nan,
                    "pre_pct_expressing_mean": np.nan,
                    "relapse_pct_expressing_mean": np.nan,
                    "delta_pct_expressing": np.nan,
                    "p_value": np.nan,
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
        log2_fc = float(np.log2((max(rel_mean, 0.0) + 1e-6) / (max(pre_mean, 0.0) + 1e-6)))

        pre_pct_vals = np.asarray(pre_sub["rna_pct_expressing"], dtype=float)
        pre_pct = (
            float(np.nanmean(pre_pct_vals))
            if bool(np.any(~np.isnan(pre_pct_vals)))
            else np.nan
        )
        rel_pct_vals = np.asarray(rel_sub["rna_pct_expressing"], dtype=float)
        rel_pct = (
            float(np.nanmean(rel_pct_vals))
            if bool(np.any(~np.isnan(rel_pct_vals)))
            else np.nan
        )
        delta_pct = (
            (rel_pct - pre_pct)
            if (np.isfinite(pre_pct) and np.isfinite(rel_pct))
            else np.nan
        )

        paired_cnt = len(set(pre_sub["donor_id"]) & set(rel_sub["donor_id"]))

        p_val = np.nan
        if len(pre_vals) >= 2 and len(rel_vals) >= 2:
            if np.allclose(rel_vals, rel_vals[0]) and np.allclose(pre_vals, pre_vals[0]):
                p_val = 1.0 if np.isclose(rel_vals[0], pre_vals[0]) else 0.0
            elif test_method == "welch_t":
                ttest_res = stats.ttest_ind(rel_vals, pre_vals, equal_var=False)
                p_val = float(cast(Any, ttest_res)[1])
            else:
                mw_res = stats.mannwhitneyu(rel_vals, pre_vals, alternative="two-sided")
                p_val = float(cast(Any, mw_res)[1])

        if delta_mean <= downregulation_threshold:
            direction = "downregulated_at_relapse"
        elif delta_mean >= abs(downregulation_threshold):
            direction = "upregulated_at_relapse"
        else:
            direction = "stable_or_minimal_change"

        shift_rows.append(
            {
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
                "pre_donor_mean": pre_mean,
                "relapse_donor_mean": rel_mean,
                "delta_mean": delta_mean,
                "log2_fold_change": log2_fc,
                "pre_pct_expressing_mean": pre_pct,
                "relapse_pct_expressing_mean": rel_pct,
                "delta_pct_expressing": delta_pct,
                "p_value": p_val,
                "shift_direction": direction,
                "caveat_flags": caveats_joined,
            }
        )

    shifts_df = pd.DataFrame(shift_rows)
    shifts_df["fdr_bh"] = benjamini_hochberg_fdr(
        [float(x) for x in np.asarray(shifts_df["p_value"], dtype=float)]
    )

    # Assess coordinated B-cell lineage plasticity signature
    delta_map = dict(zip(shifts_df["gene_symbol"], shifts_df["delta_mean"]))
    down_primary = [
        sym
        for sym in ("CD19", "CD22")
        if np.isfinite(delta_map.get(sym, np.nan)) and delta_map[sym] <= downregulation_threshold
    ]
    down_regulators = [
        sym
        for sym in LINEAGE_IDENTITY_REGULATORS
        if np.isfinite(delta_map.get(sym, np.nan)) and delta_map[sym] <= downregulation_threshold
    ]
    has_pax5_or_ebf1_loss = any(sym in down_regulators for sym in ("PAX5", "EBF1"))
    plasticity_detected = bool(down_primary) and len(down_regulators) >= 2 and has_pax5_or_ebf1_loss

    plasticity_flag = (
        "suspected_lineage_plasticity_signature" if plasticity_detected else "not_detected"
    )
    shifts_df["lineage_plasticity_flag"] = plasticity_flag
    shifts_df["orthogonal_confirmation_required"] = bool(plasticity_detected)

    return {
        "disease": disease,
        "disease_category": disease_category,
        "dataset_accession": dataset_accession,
        "shifts_df": shifts_df,
        "donor_metrics_df": donor_metrics_df,
        "lineage_plasticity_summary": {
            "lineage_plasticity_flag": plasticity_flag,
            "downregulated_primary_targets": down_primary,
            "downregulated_identity_regulators": down_regulators,
            "orthogonal_confirmation_required": bool(plasticity_detected),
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
    (splicing/regulatory impact) reference summaries under strict epistemic separation.

    All outputs are classified strictly as 'predicted_in_silico_variant_impact' (never
    'experimentally_demonstrated_escape') with mandatory epitope-loss caveats.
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
            if row_ev == "experimentally_demonstrated_escape":
                raise ValueError(
                    f"AlphaMissense row for '{sym}' illegally claims 'experimentally_demonstrated_escape'."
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
            if row_ev == "experimentally_demonstrated_escape":
                raise ValueError(
                    f"AlphaGenome AVI row for '{sym}' illegally claims 'experimentally_demonstrated_escape'."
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
        + get_alternative_surface_candidates(disease=disease, config_dir=config_dir)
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
                "avi_variants_scored": avi_r.get("avi_variants_scored", np.nan),
                "avi_splice_max_phred": avi_r.get("avi_splice_max_phred", np.nan),
                "avi_regulatory_max_phred": avi_r.get("avi_regulatory_max_phred", np.nan),
                "avi_top_modality": avi_r.get("avi_top_modality", ""),
                "avi_top_variant": avi_r.get("avi_top_variant", ""),
                "atlas_locus_url": avi_r.get("atlas_locus_url", ""),
                "atlas_top_variant_url": avi_r.get("atlas_top_variant_url", ""),
                "evidence_classification": VARIANT_IMPACT_EVIDENCE_CLASSIFICATION,
                "is_experimentally_demonstrated_escape": False,
                "protein_validation_required": True,
                "caveat_flags": caveats_joined,
            }
        )

    return pd.DataFrame(summary_rows)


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
    """Parse CLI arguments for Phase 6 antigen escape and transcript integrity analysis."""
    parser = argparse.ArgumentParser(
        description="Analyze transcript CDS integrity, variant impact references, and pre- vs. post-treatment antigen escape shifts."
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
