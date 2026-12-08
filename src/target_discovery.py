"""Non-composite, 10-dimension CAR-T surface target evaluation framework for CARTAtlas."""

import argparse
import json
from pathlib import Path
import sys
from typing import Any, Sequence

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.disease_analysis import DISEASE_CATEGORIES, validate_approved_disease  # noqa: E402
from src.panels import (  # noqa: E402
    APPROVED_DISEASES,
    CANONICAL_BCELL_STAGES,
    DEFAULT_CONFIG_DIR,
    EXPECTED_ORGANISM,
    EXPECTED_TAX_ID,
    get_alternative_surface_candidates,
    get_primary_reference_targets,
    load_bcell_atlas,
    load_target_panels,
    validate_cart_target_candidate,
)
from src.provenance import EVIDENCE_GAP_DISCLAIMER, record_analysis_provenance  # noqa: E402


DEFAULT_TABLES_DIR = PROJECT_ROOT / "results" / "tables"
DEFAULT_FIGURES_DIR = PROJECT_ROOT / "results" / "figures"
DEFAULT_CSV_FILENAME = "target_discovery_evidence_matrix.csv"
DEFAULT_JSON_FILENAME = "target_discovery_evidence_matrix.json"
DEFAULT_PROVENANCE_FILENAME = "target_discovery_provenance.json"
DEFAULT_FIGURE_FILENAME = "06_target_discovery_matrix.png"

MISSING_PROTEIN_EVIDENCE = "missing_protein_evidence"
PENDING_PHASE7_TISSUE_AUDIT = "pending_phase7_tissue_audit"
UNAVAILABLE_IN_DATASET = "unavailable_in_dataset"

ALLOWED_CART_EVIDENCE_TIERS = (
    "clinically_approved_reference",
    "clinical_trial_evidence",
    "preclinical_evidence",
    "hypothesis_exploratory",
)

EVIDENCE_DIMENSION_KEYS = (
    "dim01_disease_rna_expression",
    "dim02_normal_bcell_development",
    "dim03_single_cell_distribution",
    "dim04_tumor_heterogeneity",
    "dim05_protein_level_evidence",
    "dim06_normal_tissue_expression",
    "dim07_disease_subtype_relevance",
    "dim08_existing_cart_evidence",
    "dim09_antigen_escape_considerations",
    "dim10_safety_limitations",
)

FORBIDDEN_COMPOSITE_KEYS = {
    "composite_score",
    "total_score",
    "overall_score",
    "weighted_score",
    "rank_score",
    "priority_score",
    "combined_score",
    "target_score",
}


# Curated dry-lab reference knowledge per target (never used as clinical recommendations)
_TARGET_REFERENCE_KNOWLEDGE: dict[str, dict[str, Any]] = {
    "CD19": {
        "dim06_liabilities": ["Normal B-lineage cells across Pro-B through Memory B / Plasmablast"],
        "dim08_tier": "clinically_approved_reference",
        "dim08_notes": "FDA/EMA-approved CAR-T reference antigen across LBCL, MCL, and R/R B-ALL.",
        "dim09_escape": {
            "LBCL": "CD19 antigen loss or epitope modulation reported in post-CAR-T relapses (~20-30%).",
            "MCL": "CD19 downregulation or clonal escape documented in post-brexu-cel relapse cohorts.",
            "R/R B-ALL": "Exon 2/5-6 alternative splicing, frameshift mutations, and myeloid lineage switch.",
        },
        "dim10_safety": "On-target/off-tumor normal B-cell aplasia, hypogammaglobulinemia, CRS, and ICANS class risks.",
    },
    "MS4A1": {
        "dim06_liabilities": ["Normal B-lineage cells from Small Pre-BII through Memory B (absent on Pro-B/Plasma Cell)"],
        "dim08_tier": "clinical_trial_evidence",
        "dim08_notes": "Extensively validated mAb target (rituximab); CD20 and CD19/CD20 bispecific CAR-Ts in clinical trials.",
        "dim09_escape": {
            "LBCL": "Prior anti-CD20 exposure can drive MS4A1 downregulation or splice-isoform escape.",
            "MCL": "CD20 loss or internalization following rituximab-containing frontline regimens.",
            "R/R B-ALL": "Frequently low or heterogeneous baseline expression in early Pro-B/Pre-BI blasts.",
        },
        "dim10_safety": "Normal B-cell depletion and humoral immunodeficiency; minimal non-hematopoietic tissue expression.",
    },
    "CD22": {
        "dim06_liabilities": ["Normal B-lineage cells from Pre-BI through Memory B"],
        "dim08_tier": "clinical_trial_evidence",
        "dim08_notes": "Multiple Phase 1/2 CD22 and CD19/CD22 CAR-T trials in R/R B-ALL and LBCL.",
        "dim09_escape": {
            "LBCL": "Variable surface density and post-CAR-T CD22 site-density reduction.",
            "MCL": "Moderate baseline expression; limited clinical CAR-T escape data (insufficient_evidence).",
            "R/R B-ALL": "Reduced CD22 surface site density without genetic loss commonly mediates post-CD22 CAR-T relapse.",
        },
        "dim10_safety": "B-cell aplasia; HLH/IEC-HS-like inflammatory toxicities observed in high-burden B-ALL trials.",
    },
    "CD79B": {
        "dim06_liabilities": ["Normal B-lineage cells from Pre-BI through Memory B as part of BCR Ig-beta heterodimer"],
        "dim08_tier": "clinical_trial_evidence",
        "dim08_notes": "Clinically validated ADC target (polatuzumab vedotin) in LBCL; CD79B CAR-T evaluated in early clinical/preclinical studies.",
        "dim09_escape": {
            "LBCL": "ITAM-domain mutations (ABC-DLBCL) can stabilize surface BCR, though BCR downregulation remains a theoretical escape route.",
            "MCL": "BCR-dependent survival supports retention, though clinical CAR-T escape data are insufficient_evidence.",
            "R/R B-ALL": "Early Pro-B blasts may lack full surface BCR/CD79B assembly.",
        },
        "dim10_safety": "On-target normal B-cell aplasia; potential BCR signaling perturbation.",
    },
    "CD37": {
        "dim06_liabilities": ["Normal B cells (Immature B through Memory B); lower expression on T cells, NK cells, and myeloid subsets"],
        "dim08_tier": "clinical_trial_evidence",
        "dim08_notes": "Phase 1 CAR-37 clinical evaluation in B-cell malignancies and preclinical dual-targeting constructs.",
        "dim09_escape": {
            "LBCL": "occasional baseline CD37-negative LBCL subsets reported; post-CAR-T escape data insufficient_evidence.",
            "MCL": "insufficient_evidence regarding acquired resistance under CAR-37 selective pressure.",
            "R/R B-ALL": "Variable expression across early precursor stages; escape dynamics insufficient_evidence.",
        },
        "dim10_safety": "Normal B-cell aplasia plus potential off-tumor fratricide/cytopenia risk on non-B leukocytes requires verification.",
    },
    "TNFRSF13C": {
        "dim06_liabilities": ["Normal mature B cells (Transitional B through Memory B; lost on Plasma Cells)"],
        "dim08_tier": "clinical_trial_evidence",
        "dim08_notes": "BAFF-R CAR-T in Phase 1 clinical trials for R/R B-cell malignancies including CD19-negative relapse.",
        "dim09_escape": {
            "LBCL": "BAFF-R survival dependency may constrain loss, though rare somatic TNFRSF13C alterations occur.",
            "MCL": "Maintained on mature MCL cells; clinical CAR-T escape data insufficient_evidence.",
            "R/R B-ALL": "Precursor B-ALL blasts show variable BAFF-R acquisition compared with Transitional/Mature B stages.",
        },
        "dim10_safety": "Mature B-cell depletion while potentially sparing earliest Pro-B and terminally differentiated Plasma Cells.",
    },
    "CD72": {
        "dim06_liabilities": ["Normal B-lineage cells (Immature B through Memory B); restricted myeloid/NK subset expression"],
        "dim08_tier": "preclinical_evidence",
        "dim08_notes": "Preclinical nanobody-based CD72 CAR-T demonstrated activity in B-ALL and B-cell lymphoma models.",
        "dim09_escape": {
            "LBCL": "insufficient_evidence on clinical antigen-loss resistance.",
            "MCL": "insufficient_evidence on clinical antigen-loss resistance.",
            "R/R B-ALL": "Preclinical persistence in KMT2A-rearranged and CD19-negative models; clinical escape insufficient_evidence.",
        },
        "dim10_safety": "Normal B-cell aplasia; potential low-level expression on non-B immune subsets requires Phase 7 tissue audit.",
    },
    "ROR1": {
        "dim06_liabilities": ["Low-level expression reported in selected normal adult tissues (parathyroid, pancreas, adipose, GI/lung epithelium)"],
        "dim08_tier": "clinical_trial_evidence",
        "dim08_notes": "Phase 1 ROR1 CAR-T trials conducted in MCL, CLL, and solid tumors.",
        "dim09_escape": {
            "LBCL": "Subset-restricted baseline expression in LBCL limits uniform coverage; escape data insufficient_evidence.",
            "MCL": "Heterogeneous surface density across MCL clones; clonal ROR1-low escape possible.",
            "R/R B-ALL": "Enriched primarily in t(1;19) E2A-PBX1 and select Pre-B ALL subsets rather than all B-ALL.",
        },
        "dim10_safety": "On-target/off-tumor normal adult epithelial/endocrine expression liabilities warrant strict Phase 7 tissue profiling.",
    },
    "CD40": {
        "dim06_liabilities": ["Broad expression on dendritic cells, macrophages, endothelial cells, and epithelial subsets"],
        "dim08_tier": "preclinical_evidence",
        "dim08_notes": "Preclinical CAR-T / antibody studies; agonistic CD40 antibodies limited clinically by CRS/hepatotoxicity.",
        "dim09_escape": {
            "LBCL": "insufficient_evidence for CAR-T escape; baseline stromal/immune CD40 expression complicates specificity.",
            "MCL": "insufficient_evidence for CAR-T escape.",
            "R/R B-ALL": "Often low or heterogeneous in early precursor B-ALL blasts.",
        },
        "dim10_safety": "High on-target/off-tumor risk on professional APCs, vascular endothelium, and hepatic/epithelial tissues.",
    },
    "CD38": {
        "dim06_liabilities": ["Activated T/NK cells, monocytes, plasma cells, hematopoietic progenitors, and normal tissues"],
        "dim08_tier": "clinical_trial_evidence",
        "dim08_notes": "Clinical CD38 CAR-T trials in multiple myeloma and T-ALL/B-ALL exploratory cohorts; daratumumab benchmarked.",
        "dim09_escape": {
            "LBCL": "Variable expression across LBCL subsets; insufficient_evidence for CAR-T escape.",
            "MCL": "Moderate expression in subset MCL; insufficient_evidence for CAR-T escape.",
            "R/R B-ALL": "Downregulation or fratricide-associated selection under CD38-directed therapy.",
        },
        "dim10_safety": "CAR-T self-fratricide on activated T cells, broad hematopoietic cytopenias, and NK/myeloid depletion.",
    },
    "CD24": {
        "dim06_liabilities": ["Broad granulocyte (neutrophil) and normal epithelial expression across multiple organs"],
        "dim08_tier": "preclinical_evidence",
        "dim08_notes": "Preclinical CD24 CAR-T / antibody investigations explored specifically in B-ALL and solid tumors.",
        "dim09_escape": {
            "R/R B-ALL": "Retained in many early Pre-B ALL blasts; clinical CAR-T escape data insufficient_evidence.",
        },
        "dim10_safety": "Severe on-target/off-tumor risk: broad granulocyte (neutropenia) and normal epithelial expression.",
    },
}

_DISEASE_SUBTYPE_RELEVANCE: dict[tuple[str, str], str] = {
    ("CD19", "LBCL"): "Broadly expressed across GCB and ABC LBCL; primary CAR-T reference antigen.",
    ("CD19", "MCL"): "Consistently expressed across classical nodal and leukemic MCL; primary reference antigen.",
    ("CD19", "R/R B-ALL"): "Canonical lineage target across Pro-B/Pre-B ALL; vulnerable to post-therapy loss/lineage switch.",
    ("MS4A1", "LBCL"): "Widely expressed in mature GCB/ABC LBCL; standard-of-care rituximab target.",
    ("MS4A1", "MCL"): "Strongly expressed in mature MCL; standard-of-care anti-CD20 backbone.",
    ("MS4A1", "R/R B-ALL"): "Frequently dim or absent in early Pro-B/Pre-BI B-ALL, limiting uniform precursor coverage.",
    ("CD22", "LBCL"): "Expressed across GCB/ABC LBCL as mature B-cell Siglec receptor.",
    ("CD22", "MCL"): "Expressed across mature MCL B cells alongside BCR components.",
    ("CD22", "R/R B-ALL"): "Retained on most Pre-B ALL blasts, including many CD19-negative relapses.",
    ("CD79B", "LBCL"): "Enriched in ABC-DLBCL (frequently mutated ITAMs) and active BCR-signaling LBCL.",
    ("CD79B", "MCL"): "Key BCR complex subunit in BCR-dependent MCL.",
    ("CD79B", "R/R B-ALL"): "Expressed starting at Pre-BI/Pre-BCR assembly; may be absent in earliest Pro-B ALL.",
    ("CD37", "LBCL"): "Highly expressed on mature B-cell lymphomas (GCB and ABC LBCL).",
    ("CD37", "MCL"): "Expressed across mature MCL tumor cells.",
    ("CD37", "R/R B-ALL"): "Lower/variable expression in precursor B-ALL compared with mature B-cell lymphomas.",
    ("TNFRSF13C", "LBCL"): "BAFF-R signaling supports mature GCB/ABC LBCL survival.",
    ("TNFRSF13C", "MCL"): "Highly expressed in mature nodal and leukemic MCL.",
    ("TNFRSF13C", "R/R B-ALL"): "Expressed in later Pre-B/immature-like B-ALL subsets; lower in earliest Pro-B states.",
    ("CD72", "LBCL"): "Pan-B-cell inhibitory co-receptor expressed across mature LBCL.",
    ("CD72", "MCL"): "Expressed across mature B-cell MCL.",
    ("CD72", "R/R B-ALL"): "Expressed across precursor B-ALL including KMT2A-rearranged and CD19-loss blasts.",
    ("ROR1", "LBCL"): "Expressed only in minor/subset LBCL cases; not a pan-LBCL antigen.",
    ("ROR1", "MCL"): "Prominent MCL-enriched surface antigen with minimal expression on normal mature B cells.",
    ("ROR1", "R/R B-ALL"): "Subset-restricted in B-ALL (notably t(1;19)/TCF3-PBX1 Pre-B ALL).",
    ("CD40", "LBCL"): "Expressed on GCB and ABC LBCL alongside microenvironmental APCs.",
    ("CD40", "MCL"): "Expressed on MCL cells with stromal/T-cell CD40L microenvironmental crosstalk.",
    ("CD40", "R/R B-ALL"): "Generally low or heterogeneous on precursor B-ALL blasts.",
    ("CD38", "LBCL"): "Elevated in plasmablastic/ABC-like or high-grade proliferative LBCL states.",
    ("CD38", "MCL"): "Moderately expressed in subset MCL.",
    ("CD38", "R/R B-ALL"): "Frequently expressed across Pro-B/Pre-B ALL and retained in some lineage-plasticity states.",
    ("CD24", "R/R B-ALL"): "Restricted in CARTAtlas to R/R B-ALL evaluation (early Pro-B/Pre-B surface marker; broad granulocyte/epithelial safety flag).",
}


def get_evaluable_targets_for_disease(
    disease: str,
    config_dir: Path | str | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """
    Return (evaluable_surface_targets, excluded_surface_targets) for an approved disease.
    Strictly enforces disease restrictions (e.g., CD24 restricted to R/R B-ALL).
    """
    validate_approved_disease(disease, config_dir=config_dir)
    target_panels = load_target_panels(config_dir=config_dir)

    primary_list = [
        validate_cart_target_candidate(item["gene_symbol"], disease=disease, config_dir=config_dir)
        for item in get_primary_reference_targets(config_dir=config_dir)
    ]
    alt_list = get_alternative_surface_candidates(disease=disease, config_dir=config_dir)
    evaluable = primary_list + alt_list
    evaluable_syms = {entry["gene_symbol"] for entry in evaluable}

    excluded: list[dict[str, Any]] = []
    for sym, raw_entry in target_panels["alternative_surface_candidates"].items():
        if sym not in evaluable_syms:
            excluded.append(
                {
                    "gene_symbol": sym,
                    "disease": disease,
                    "disease_restriction": raw_entry.get("disease_restriction"),
                    "safety_flag": raw_entry.get("safety_flag", ""),
                    "exclusion_reason": (
                        f"Excluded from {disease} evaluation due to disease restriction "
                        f"('{raw_entry.get('disease_restriction', 'disease_panel_exclusion')}')."
                    ),
                }
            )

    return evaluable, excluded


def _build_dim01_disease_rna(
    target_symbol: str,
    disease: str,
    disease_summary_df: pd.DataFrame | None,
    disease_differential_df: pd.DataFrame | None,
) -> dict[str, Any]:
    if disease_summary_df is None or disease_summary_df.empty:
        return {
            "status": UNAVAILABLE_IN_DATASET,
            "mean_expression": np.nan,
            "median_expression": np.nan,
            "pct_expressing": np.nan,
            "donor_count": 0,
            "strata_evaluated": [],
            "vs_control_diff_mean": np.nan,
            "vs_control_fdr_bh": np.nan,
        }

    sub = disease_summary_df[
        (disease_summary_df["disease"] == disease)
        & (disease_summary_df["gene_symbol"] == target_symbol)
        & (disease_summary_df["gene_presence_status"] == "measured")
    ]
    if sub.empty:
        return {
            "status": UNAVAILABLE_IN_DATASET,
            "mean_expression": np.nan,
            "median_expression": np.nan,
            "pct_expressing": np.nan,
            "donor_count": 0,
            "strata_evaluated": [],
            "vs_control_diff_mean": np.nan,
            "vs_control_fdr_bh": np.nan,
        }

    # Exclude healthy_control strata from disease mean when condition column distinguishes them
    disease_only = sub
    if "condition" in sub.columns:
        non_ctrl = sub[~sub["condition"].isin(["normal_b_cell", "healthy_control"])]
        if not non_ctrl.empty:
            disease_only = non_ctrl

    mean_expr = float(pd.to_numeric(disease_only["rna_mean_expression"], errors="coerce").mean())
    median_expr = float(pd.to_numeric(disease_only["rna_mean_expression"], errors="coerce").median())
    pct_series = pd.to_numeric(disease_only["rna_pct_expressing"], errors="coerce").dropna()
    pct_expr = float(pct_series.mean()) if not pct_series.empty else np.nan
    donor_total = int(disease_only["donor_count"].sum())
    strata = sorted(disease_only["stratum_label"].astype(str).unique().tolist())

    vs_ctrl_diff = np.nan
    vs_ctrl_fdr = np.nan
    if disease_differential_df is not None and not disease_differential_df.empty:
        diff_sub = disease_differential_df[
            (disease_differential_df["disease"] == disease)
            & (disease_differential_df["gene_symbol"] == target_symbol)
        ]
        if not diff_sub.empty:
            vs_ctrl_diff = float(diff_sub["diff_mean"].iloc[0])
            vs_ctrl_fdr = float(diff_sub["fdr_bh"].iloc[0])

    return {
        "status": "measured",
        "mean_expression": mean_expr,
        "median_expression": median_expr,
        "pct_expressing": pct_expr,
        "donor_count": donor_total,
        "strata_evaluated": strata,
        "vs_control_diff_mean": vs_ctrl_diff,
        "vs_control_fdr_bh": vs_ctrl_fdr,
    }


def _build_dim02_normal_bcell_development(
    target_symbol: str,
    atlas_summary_df: pd.DataFrame | None,
    config_dir: Path | str | None,
) -> dict[str, Any]:
    atlas_data = load_bcell_atlas(config_dir=config_dir)
    positive_stages = [
        stage
        for stage in CANONICAL_BCELL_STAGES
        if target_symbol in atlas_data["stages"][stage]["canonical_markers"].get("positive", [])
    ]
    low_stages = [
        stage
        for stage in CANONICAL_BCELL_STAGES
        if target_symbol in atlas_data["stages"][stage]["canonical_markers"].get("low_or_absent", [])
    ]

    if atlas_summary_df is None or atlas_summary_df.empty:
        return {
            "atlas_data_status": UNAVAILABLE_IN_DATASET,
            "canonical_positive_stages": positive_stages,
            "canonical_low_or_absent_stages": low_stages,
            "sampled_stages": [],
            "unsampled_stages": [],
            "peak_sampled_stage": None,
            "peak_sampled_mean_expression": np.nan,
        }

    sub = atlas_summary_df[atlas_summary_df["gene_symbol"] == target_symbol]
    sampled = sub[sub["sampling_status"] == "sampled"].copy()
    unsampled = sorted(
        sub[sub["sampling_status"] == "not_sampled_in_dataset"]["stage"].astype(str).unique().tolist()
    )
    sampled_measured = sampled[sampled["gene_presence_status"] == "measured"].copy()

    peak_stage = None
    peak_val = np.nan
    if not sampled_measured.empty:
        valid_means = sampled_measured.dropna(subset=["rna_mean_expression"])
        if not valid_means.empty:
            best_row = valid_means.loc[valid_means["rna_mean_expression"].idxmax()]
            peak_stage = str(best_row["stage"])
            peak_val = float(best_row["rna_mean_expression"])

    return {
        "atlas_data_status": "measured" if not sampled_measured.empty else UNAVAILABLE_IN_DATASET,
        "canonical_positive_stages": positive_stages,
        "canonical_low_or_absent_stages": low_stages,
        "sampled_stages": sorted(sampled["stage"].astype(str).unique().tolist()),
        "unsampled_stages": unsampled,
        "peak_sampled_stage": peak_stage,
        "peak_sampled_mean_expression": peak_val,
    }


def _build_dim03_single_cell_distribution(
    target_symbol: str,
    disease: str,
    disease_donor_metrics_df: pd.DataFrame | None,
) -> dict[str, Any]:
    if disease_donor_metrics_df is None or disease_donor_metrics_df.empty:
        return {
            "status": UNAVAILABLE_IN_DATASET,
            "donor_mean_pct_expressing": np.nan,
            "donor_median_pct_expressing": np.nan,
            "pct_expressing_iqr": np.nan,
            "expression_iqr": np.nan,
            "low_fraction_flag": None,
            "high_dispersion_flag": None,
        }

    sub = disease_donor_metrics_df[
        (disease_donor_metrics_df["disease"] == disease)
        & (disease_donor_metrics_df["gene_symbol"] == target_symbol)
        & (disease_donor_metrics_df["gene_presence_status"] == "measured")
    ]
    if "condition" in sub.columns:
        non_ctrl = sub[~sub["condition"].isin(["normal_b_cell", "healthy_control"])]
        if not non_ctrl.empty:
            sub = non_ctrl

    if sub.empty:
        return {
            "status": UNAVAILABLE_IN_DATASET,
            "donor_mean_pct_expressing": np.nan,
            "donor_median_pct_expressing": np.nan,
            "pct_expressing_iqr": np.nan,
            "expression_iqr": np.nan,
            "low_fraction_flag": None,
            "high_dispersion_flag": None,
        }

    expr_vals = pd.to_numeric(sub["rna_mean_expression"], errors="coerce").dropna().to_numpy(dtype=float)
    pct_vals = pd.to_numeric(sub["rna_pct_expressing"], errors="coerce").dropna().to_numpy(dtype=float)

    expr_iqr = float(np.percentile(expr_vals, 75) - np.percentile(expr_vals, 25)) if len(expr_vals) else np.nan
    pct_mean = float(np.mean(pct_vals)) if len(pct_vals) else np.nan
    pct_median = float(np.median(pct_vals)) if len(pct_vals) else np.nan
    pct_iqr = float(np.percentile(pct_vals, 75) - np.percentile(pct_vals, 25)) if len(pct_vals) else np.nan

    low_fraction_flag = bool(pct_mean < 25.0) if np.isfinite(pct_mean) else None
    high_dispersion_flag = bool(pct_iqr > 30.0) if np.isfinite(pct_iqr) else None

    return {
        "status": "measured" if len(pct_vals) > 0 else "bulk_or_pct_unavailable",
        "donor_mean_pct_expressing": pct_mean,
        "donor_median_pct_expressing": pct_median,
        "pct_expressing_iqr": pct_iqr,
        "expression_iqr": expr_iqr,
        "low_fraction_flag": low_fraction_flag,
        "high_dispersion_flag": high_dispersion_flag,
    }


def _build_dim04_tumor_heterogeneity(
    target_symbol: str,
    disease: str,
    disease_donor_metrics_df: pd.DataFrame | None,
    disease_summary_df: pd.DataFrame | None,
) -> dict[str, Any]:
    if disease_donor_metrics_df is None or disease_donor_metrics_df.empty:
        return {
            "status": UNAVAILABLE_IN_DATASET,
            "n_donors": 0,
            "inter_donor_cv": np.nan,
            "inter_donor_range": np.nan,
            "subtypes_observed": [],
            "intra_subtype_mean_range": np.nan,
        }

    sub = disease_donor_metrics_df[
        (disease_donor_metrics_df["disease"] == disease)
        & (disease_donor_metrics_df["gene_symbol"] == target_symbol)
        & (disease_donor_metrics_df["gene_presence_status"] == "measured")
    ]
    if "condition" in sub.columns:
        non_ctrl = sub[~sub["condition"].isin(["normal_b_cell", "healthy_control"])]
        if not non_ctrl.empty:
            sub = non_ctrl

    if sub.empty:
        return {
            "status": UNAVAILABLE_IN_DATASET,
            "n_donors": 0,
            "inter_donor_cv": np.nan,
            "inter_donor_range": np.nan,
            "subtypes_observed": [],
            "intra_subtype_mean_range": np.nan,
        }

    per_donor = sub.groupby("donor_id")["rna_mean_expression"].mean().dropna().to_numpy(dtype=float)
    n_donors = int(len(per_donor))
    if n_donors >= 2:
        donor_mean = float(np.mean(per_donor))
        donor_std = float(np.std(per_donor, ddof=1))
        cv = float(donor_std / donor_mean) if donor_mean > 0 else np.nan
        val_range = float(np.max(per_donor) - np.min(per_donor))
    elif n_donors == 1:
        cv = np.nan
        val_range = 0.0
    else:
        cv = np.nan
        val_range = np.nan

    subtypes = (
        sorted(sub["subtype"].astype(str).unique().tolist())
        if "subtype" in sub.columns
        else []
    )
    subtype_range = np.nan
    if disease_summary_df is not None and not disease_summary_df.empty and "subtype" in disease_summary_df.columns:
        s_sub = disease_summary_df[
            (disease_summary_df["disease"] == disease)
            & (disease_summary_df["gene_symbol"] == target_symbol)
            & (disease_summary_df["gene_presence_status"] == "measured")
        ]
        if len(s_sub) >= 2:
            sub_means = s_sub.groupby("subtype")["rna_mean_expression"].mean().dropna()
            if len(sub_means) >= 2:
                subtype_range = float(sub_means.max() - sub_means.min())

    return {
        "status": "measured",
        "n_donors": n_donors,
        "inter_donor_cv": cv,
        "inter_donor_range": val_range,
        "subtypes_observed": subtypes,
        "intra_subtype_mean_range": subtype_range,
    }


def _build_dim05_protein_evidence(
    target_symbol: str,
    atlas_summary_df: pd.DataFrame | None,
    protein_evidence: dict[str, dict[str, Any]] | None,
) -> dict[str, Any]:
    """
    Assemble protein-level evidence strictly from experimental protein sources (never from RNA).
    Explicitly returns status='missing_protein_evidence' when unavailable.
    """
    sources: list[str] = []
    details: dict[str, Any] = {}

    if protein_evidence and target_symbol in protein_evidence:
        ev = protein_evidence[target_symbol]
        if isinstance(ev, dict) and ev:
            sources.append(str(ev.get("source", "curated_proteomics_or_uniprot")))
            details["provided_evidence"] = ev

    if atlas_summary_df is not None and not atlas_summary_df.empty:
        if "surface_protein_source" in atlas_summary_df.columns:
            adt_rows = atlas_summary_df[
                (atlas_summary_df["gene_symbol"] == target_symbol)
                & (atlas_summary_df["surface_protein_source"] != UNAVAILABLE_IN_DATASET)
            ]
            if not adt_rows.empty:
                sources.extend(
                    sorted(adt_rows["surface_protein_source"].astype(str).unique().tolist())
                )
                details["atlas_surface_measurements"] = (
                    adt_rows[["stage", "surface_protein_abundance", "surface_protein_source"]]
                    .to_dict(orient="records")
                )

    if not sources:
        return {
            "status": MISSING_PROTEIN_EVIDENCE,
            "summary": MISSING_PROTEIN_EVIDENCE,
            "sources": [],
            "imputed_from_rna": False,
            "details": {},
        }

    return {
        "status": "available",
        "summary": f"Protein evidence present from {', '.join(sorted(set(sources)))}",
        "sources": sorted(set(sources)),
        "imputed_from_rna": False,
        "details": details,
    }


def _build_dim06_normal_tissue_expression(
    target_symbol: str,
    target_entry: dict[str, Any],
    normal_tissue_audit: dict[str, dict[str, Any]] | None,
) -> dict[str, Any]:
    ref_liabilities = list(_TARGET_REFERENCE_KNOWLEDGE.get(target_symbol, {}).get("dim06_liabilities", []))
    safety_flag = str(target_entry.get("safety_flag", "")).strip()

    if normal_tissue_audit and target_symbol in normal_tissue_audit:
        audit = normal_tissue_audit[target_symbol]
        return {
            "tissue_audit_status": "loaded",
            "known_non_bcell_liabilities": ref_liabilities,
            "safety_flag": safety_flag,
            "audit_details": audit,
        }

    return {
        "tissue_audit_status": PENDING_PHASE7_TISSUE_AUDIT,
        "known_non_bcell_liabilities": ref_liabilities,
        "safety_flag": safety_flag,
        "audit_details": {},
    }


def evaluate_single_target(
    target_symbol: str,
    disease: str,
    *,
    disease_summary_df: pd.DataFrame | None = None,
    disease_donor_metrics_df: pd.DataFrame | None = None,
    disease_differential_df: pd.DataFrame | None = None,
    atlas_summary_df: pd.DataFrame | None = None,
    protein_evidence: dict[str, dict[str, Any]] | None = None,
    normal_tissue_audit: dict[str, dict[str, Any]] | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """
    Evaluate a single validated CAR-T surface target independently for an approved disease
    across 10 non-composite evidence dimensions. Fails fast on intracellular/non-target markers.
    """
    _, disease_category = validate_approved_disease(disease, config_dir=config_dir)
    target_entry = validate_cart_target_candidate(
        target_symbol,
        disease=disease,
        config_dir=config_dir,
    )

    ref_knowledge = _TARGET_REFERENCE_KNOWLEDGE.get(target_symbol, {})
    evidence_tier = ref_knowledge.get("dim08_tier", "hypothesis_exploratory")
    if evidence_tier not in ALLOWED_CART_EVIDENCE_TIERS:
        raise ValueError(f"Invalid evidence tier '{evidence_tier}' for {target_symbol}.")

    dim01 = _build_dim01_disease_rna(
        target_symbol, disease, disease_summary_df, disease_differential_df
    )
    dim02 = _build_dim02_normal_bcell_development(target_symbol, atlas_summary_df, config_dir)
    dim03 = _build_dim03_single_cell_distribution(
        target_symbol, disease, disease_donor_metrics_df
    )
    dim04 = _build_dim04_tumor_heterogeneity(
        target_symbol, disease, disease_donor_metrics_df, disease_summary_df
    )
    dim05 = _build_dim05_protein_evidence(target_symbol, atlas_summary_df, protein_evidence)
    dim06 = _build_dim06_normal_tissue_expression(target_symbol, target_entry, normal_tissue_audit)
    dim07 = {
        "disease": disease,
        "disease_category": disease_category,
        "disease_restriction": target_entry.get("disease_restriction"),
        "subtype_relevance_rationale": _DISEASE_SUBTYPE_RELEVANCE.get(
            (target_symbol, disease),
            f"Candidate evaluated in {disease} without cross-disease extrapolation.",
        ),
    }
    dim08 = {
        "evidence_tier": evidence_tier,
        "notes": ref_knowledge.get("dim08_notes", "Exploratory dry-lab candidate."),
    }
    dim09 = {
        "considerations": ref_knowledge.get("dim09_escape", {}).get(
            disease, "insufficient_evidence"
        ),
    }
    dim10 = {
        "safety_limitations": ref_knowledge.get(
            "dim10_safety",
            "On-target normal B-cell aplasia and potential off-tumor tissue risk require experimental validation.",
        ),
        "safety_flag": target_entry.get("safety_flag", ""),
    }

    record: dict[str, Any] = {
        "organism": EXPECTED_ORGANISM,
        "tax_id": EXPECTED_TAX_ID,
        "disease": disease,
        "disease_category": disease_category,
        "target_symbol": target_entry["gene_symbol"],
        "target_antigen": target_entry["target_antigen"],
        "target_role": target_entry["role"],
        "ncbi_gene_id": target_entry["ncbi_gene_id"],
        "uniprot_id": target_entry["uniprot_id"],
        "is_cart_surface_target": True,
        "rna_proves_surface_density": False,
        "clinical_recommendation": False,
        "dim01_disease_rna_expression": dim01,
        "dim02_normal_bcell_development": dim02,
        "dim03_single_cell_distribution": dim03,
        "dim04_tumor_heterogeneity": dim04,
        "dim05_protein_level_evidence": dim05,
        "dim06_normal_tissue_expression": dim06,
        "dim07_disease_subtype_relevance": dim07,
        "dim08_existing_cart_evidence": dim08,
        "dim09_antigen_escape_considerations": dim09,
        "dim10_safety_limitations": dim10,
    }

    forbidden_found = FORBIDDEN_COMPOSITE_KEYS.intersection(record.keys())
    if forbidden_found:
        raise AssertionError(f"Forbidden composite score keys found: {sorted(forbidden_found)}")

    return record


def _record_to_flat_row(record: dict[str, Any]) -> dict[str, Any]:
    dim01 = record["dim01_disease_rna_expression"]
    dim02 = record["dim02_normal_bcell_development"]
    dim03 = record["dim03_single_cell_distribution"]
    dim04 = record["dim04_tumor_heterogeneity"]
    dim05 = record["dim05_protein_level_evidence"]
    dim06 = record["dim06_normal_tissue_expression"]
    dim08 = record["dim08_existing_cart_evidence"]

    row = {
        "disease": record["disease"],
        "disease_category": record["disease_category"],
        "target_symbol": record["target_symbol"],
        "target_antigen": record["target_antigen"],
        "target_role": record["target_role"],
        "ncbi_gene_id": record["ncbi_gene_id"],
        "uniprot_id": record["uniprot_id"],
        "is_cart_surface_target": record["is_cart_surface_target"],
        "rna_proves_surface_density": record["rna_proves_surface_density"],
        "clinical_recommendation": record["clinical_recommendation"],
        "dim01_mean_expression": dim01["mean_expression"],
        "dim01_pct_expressing": dim01["pct_expressing"],
        "dim02_peak_sampled_stage": dim02["peak_sampled_stage"],
        "dim03_pct_expressing_iqr": dim03["pct_expressing_iqr"],
        "dim04_inter_donor_cv": dim04["inter_donor_cv"],
        "dim05_protein_status": dim05["status"],
        "dim06_tissue_audit_status": dim06["tissue_audit_status"],
        "dim08_evidence_tier": dim08["evidence_tier"],
    }
    for dim_key in EVIDENCE_DIMENSION_KEYS:
        row[dim_key] = json.dumps(record[dim_key], default=str)
    return row


def evaluate_disease_targets(
    disease: str,
    targets: Sequence[str] | None = None,
    *,
    disease_summary_df: pd.DataFrame | None = None,
    disease_donor_metrics_df: pd.DataFrame | None = None,
    disease_differential_df: pd.DataFrame | None = None,
    atlas_summary_df: pd.DataFrame | None = None,
    protein_evidence: dict[str, dict[str, Any]] | None = None,
    normal_tissue_audit: dict[str, dict[str, Any]] | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Evaluate all approved CAR-T surface targets (or a validated subset) for one disease."""
    evaluable, excluded = get_evaluable_targets_for_disease(disease, config_dir=config_dir)
    if targets is not None:
        target_symbols = list(targets)
    else:
        target_symbols = [item["gene_symbol"] for item in evaluable]

    records = [
        evaluate_single_target(
            sym,
            disease,
            disease_summary_df=disease_summary_df,
            disease_donor_metrics_df=disease_donor_metrics_df,
            disease_differential_df=disease_differential_df,
            atlas_summary_df=atlas_summary_df,
            protein_evidence=protein_evidence,
            normal_tissue_audit=normal_tissue_audit,
            config_dir=config_dir,
        )
        for sym in target_symbols
    ]

    matrix_df = pd.DataFrame([_record_to_flat_row(rec) for rec in records])
    forbidden_cols = FORBIDDEN_COMPOSITE_KEYS.intersection(set(matrix_df.columns))
    if forbidden_cols:
        raise AssertionError(f"Forbidden composite score columns found: {sorted(forbidden_cols)}")

    return {
        "disease": disease,
        "records": records,
        "matrix_df": matrix_df,
        "excluded_targets": excluded,
    }


def evaluate_all_diseases(
    diseases: Sequence[str] = APPROVED_DISEASES,
    targets_by_disease: dict[str, Sequence[str]] | None = None,
    *,
    disease_summary_df: pd.DataFrame | None = None,
    disease_donor_metrics_df: pd.DataFrame | None = None,
    disease_differential_df: pd.DataFrame | None = None,
    atlas_summary_df: pd.DataFrame | None = None,
    protein_evidence: dict[str, dict[str, Any]] | None = None,
    normal_tissue_audit: dict[str, dict[str, Any]] | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Independently evaluate CAR-T surface targets across LBCL, MCL, and R/R B-ALL."""
    all_records: list[dict[str, Any]] = []
    all_dfs: list[pd.DataFrame] = []
    excluded_by_disease: dict[str, list[dict[str, Any]]] = {}

    for disease in diseases:
        subset = targets_by_disease.get(disease) if targets_by_disease else None
        res = evaluate_disease_targets(
            disease,
            targets=subset,
            disease_summary_df=disease_summary_df,
            disease_donor_metrics_df=disease_donor_metrics_df,
            disease_differential_df=disease_differential_df,
            atlas_summary_df=atlas_summary_df,
            protein_evidence=protein_evidence,
            normal_tissue_audit=normal_tissue_audit,
            config_dir=config_dir,
        )
        all_records.extend(res["records"])
        all_dfs.append(res["matrix_df"])
        excluded_by_disease[disease] = res["excluded_targets"]

    combined_df = pd.concat(all_dfs, ignore_index=True) if all_dfs else pd.DataFrame()
    return {
        "diseases": list(diseases),
        "records": all_records,
        "matrix_df": combined_df,
        "excluded_targets_by_disease": excluded_by_disease,
    }


def export_target_evidence_matrix(
    evaluation_result: dict[str, Any],
    output_tables_dir: Path | str = DEFAULT_TABLES_DIR,
    provenance_path: Path | str | None = None,
    dataset_accessions: Sequence[str] | None = None,
    input_files: Sequence[Path | str] | None = None,
    generate_figure: bool = False,
    figure_path: Path | str | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """
    Export non-composite 10-dimension evidence tables (CSV + JSON), record provenance,
    and optionally render Figure 6 (06_target_discovery_matrix.png).
    """
    tables_dir = Path(output_tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    csv_path = tables_dir / DEFAULT_CSV_FILENAME
    json_path = tables_dir / DEFAULT_JSON_FILENAME
    prov_out = Path(provenance_path) if provenance_path is not None else tables_dir / DEFAULT_PROVENANCE_FILENAME

    matrix_df: pd.DataFrame = evaluation_result["matrix_df"]
    records: list[dict[str, Any]] = evaluation_result["records"]
    excluded_by_disease = evaluation_result.get("excluded_targets_by_disease")
    if excluded_by_disease is None and "disease" in evaluation_result:
        excluded_by_disease = {evaluation_result["disease"]: evaluation_result.get("excluded_targets", [])}

    matrix_df.to_csv(csv_path, index=False)

    json_payload = {
        "organism": EXPECTED_ORGANISM,
        "tax_id": EXPECTED_TAX_ID,
        "research_mode": "100% dry-lab computational research",
        "composite_scoring_disabled": True,
        "rna_proves_surface_density": False,
        "clinical_recommendation": False,
        "disclaimers": [
            EVIDENCE_GAP_DISCLAIMER,
            "No composite target score or clinical prioritization ranking is computed.",
        ],
        "evidence_dimensions": list(EVIDENCE_DIMENSION_KEYS),
        "excluded_targets_by_disease": excluded_by_disease or {},
        "records": records,
    }
    with json_path.open("w", encoding="utf-8") as handle:
        json.dump(json_payload, handle, indent=2, default=str)
        handle.write("\n")

    cfg_dir = Path(config_dir) if config_dir is not None else DEFAULT_CONFIG_DIR
    prov_record = record_analysis_provenance(
        analysis_name="target_discovery_evidence_matrix",
        output_path=prov_out,
        input_files=list(input_files or []),
        config_files=[
            cfg_dir / "target_panels.yaml",
            cfg_dir / "bcell_atlas_markers.yaml",
            cfg_dir / "disease_panels.yaml",
        ],
        parameters={
            "diseases": evaluation_result.get("diseases", [evaluation_result.get("disease")]),
            "composite_scoring_disabled": True,
            "rna_proves_surface_density": False,
            "clinical_recommendation": False,
        },
        datasets=list(dataset_accessions or []),
        extra_metadata={
            "evidence_matrix_csv": str(csv_path),
            "evidence_matrix_json": str(json_path),
        },
    )

    rendered_figure: Path | None = None
    if generate_figure:
        from src.visualize import plot_target_evidence_matrix

        fig_out = (
            Path(figure_path)
            if figure_path is not None
            else DEFAULT_FIGURES_DIR / DEFAULT_FIGURE_FILENAME
        )
        rendered_figure = plot_target_evidence_matrix(matrix_df, output_path=fig_out)

    return {
        "csv_path": csv_path,
        "json_path": json_path,
        "provenance_path": prov_out,
        "provenance_record": prov_record,
        "figure_path": rendered_figure,
        "matrix_df": matrix_df,
        "records": records,
    }


def load_safety_and_protein_evidence_from_csv(
    safety_csv_path: Path | str,
) -> tuple[dict[str, dict[str, Any]], dict[str, dict[str, Any]]]:
    """
    Build verified Dim05 (protein) and Dim06 (normal-tissue audit) dictionaries from
    Phase 7 safety_normal_tissue_profile.csv without imputing missing protein evidence.
    """
    df = pd.read_csv(safety_csv_path)
    if df.empty:
        return {}, {}

    protein_evidence: dict[str, dict[str, Any]] = {}
    normal_tissue_audit: dict[str, dict[str, Any]] = {}

    for sym, grp in df.groupby("target_symbol", sort=False):
        sym_str = str(sym).strip()
        hpa_meas = grp[grp["hpa_protein_status"] == "measured"]
        if not hpa_meas.empty:
            detected = hpa_meas[
                hpa_meas["hpa_protein_level"].astype(str).str.lower() != "not detected"
            ]
            reliabilities = sorted(
                hpa_meas["hpa_reliability"].dropna().astype(str).unique().tolist()
            )
            protein_evidence[sym_str] = {
                "source": "HPA_IHC_and_UniProt",
                "hpa_tissues_measured": int(len(hpa_meas)),
                "hpa_tissues_detected": int(len(detected)),
                "detected_tissue_levels": {
                    str(r["tissue"]): str(r["hpa_protein_level"])
                    for _, r in detected.iterrows()
                },
                "hpa_reliability": reliabilities,
                "uniprot_id": str(grp["uniprot_id"].iloc[0]),
                "extracellular_topology": str(grp["extracellular_topology"].iloc[0]),
            }

        gtex_meas = grp[grp["gtex_rna_status"] == "measured"].copy()
        gtex_meas["gtex_rna_tpm_num"] = pd.to_numeric(gtex_meas["gtex_rna_tpm"], errors="coerce")
        gtex_valid = gtex_meas.dropna(subset=["gtex_rna_tpm_num"])
        if not gtex_valid.empty or not hpa_meas.empty:
            if not gtex_valid.empty:
                top_row = gtex_valid.loc[gtex_valid["gtex_rna_tpm_num"].idxmax()]
                gtex_max = float(top_row["gtex_rna_tpm_num"])
                top_tissue = str(top_row["tissue"])
            else:
                gtex_max = np.nan
                top_tissue = None
            normal_tissue_audit[sym_str] = {
                "gtex_tissues_sampled": int(len(gtex_valid)),
                "gtex_max_tpm": gtex_max,
                "top_gtex_tissue": top_tissue,
                "hpa_tissues_measured": int(len(hpa_meas)),
                "non_bcell_liability_flag": bool(grp["non_bcell_liability_flag"].iloc[0]),
            }

    return protein_evidence, normal_tissue_audit


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments for Phase 4 non-composite target discovery evaluation."""
    parser = argparse.ArgumentParser(
        description="Evaluate human CAR-T surface targets across 10 independent evidence dimensions."
    )
    parser.add_argument(
        "--diseases",
        nargs="+",
        choices=list(APPROVED_DISEASES),
        default=list(APPROVED_DISEASES),
        help="Approved diseases to evaluate independently (default: LBCL MCL R/R B-ALL).",
    )
    parser.add_argument("--disease-summary-csv", default=None, help="Optional Phase 3 disease summary CSV.")
    parser.add_argument("--disease-donor-csv", default=None, help="Optional Phase 3 disease donor metrics CSV.")
    parser.add_argument("--disease-diff-csv", default=None, help="Optional Phase 3 differential stats CSV.")
    parser.add_argument("--atlas-summary-csv", default=None, help="Optional Phase 2 atlas summary CSV.")
    parser.add_argument(
        "--safety-profile-csv",
        default=None,
        help="Optional Phase 7 safety_normal_tissue_profile.csv to populate Dim05/Dim06.",
    )
    parser.add_argument(
        "--output-tables-dir",
        default=str(DEFAULT_TABLES_DIR),
        help="Directory for target_discovery_evidence_matrix.csv/json and provenance.",
    )
    parser.add_argument("--generate-figure", action="store_true", help="Generate Figure 6 PNG.")
    parser.add_argument(
        "--figure-path",
        default=str(DEFAULT_FIGURES_DIR / DEFAULT_FIGURE_FILENAME),
        help="Output path for Figure 6 PNG when --generate-figure is set.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    input_files: list[str] = []

    def _read_optional_csv(path_str: str | None) -> pd.DataFrame | None:
        if not path_str:
            return None
        input_files.append(path_str)
        return pd.read_csv(path_str)

    disease_summary_df = _read_optional_csv(args.disease_summary_csv)
    disease_donor_df = _read_optional_csv(args.disease_donor_csv)
    disease_diff_df = _read_optional_csv(args.disease_diff_csv)
    atlas_summary_df = _read_optional_csv(args.atlas_summary_csv)

    protein_evidence = None
    normal_tissue_audit = None
    if args.safety_profile_csv:
        input_files.append(args.safety_profile_csv)
        protein_evidence, normal_tissue_audit = load_safety_and_protein_evidence_from_csv(
            args.safety_profile_csv
        )

    eval_res = evaluate_all_diseases(
        diseases=args.diseases,
        disease_summary_df=disease_summary_df,
        disease_donor_metrics_df=disease_donor_df,
        disease_differential_df=disease_diff_df,
        atlas_summary_df=atlas_summary_df,
        protein_evidence=protein_evidence,
        normal_tissue_audit=normal_tissue_audit,
    )
    exported = export_target_evidence_matrix(
        eval_res,
        output_tables_dir=args.output_tables_dir,
        input_files=input_files,
        generate_figure=args.generate_figure,
        figure_path=args.figure_path,
    )
    print(f"[OK] Evidence matrix CSV saved: {exported['csv_path']}")
    print(f"[OK] Evidence matrix JSON saved: {exported['json_path']}")
    print(f"[OK] Target discovery provenance saved: {exported['provenance_path']}")
    if exported["figure_path"] is not None:
        print(f"[OK] Evidence matrix figure saved: {exported['figure_path']}")


if __name__ == "__main__":
    main()
