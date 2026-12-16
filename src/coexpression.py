"""Donor-aware single-cell RNA target detection, co-expression, and selection-bias engine for CARTAtlas.

Strictly scoped to CD19, MS4A1 (CD20), and CD22.
Distinguishes RNA transcript detection (> threshold) from unmeasured surface protein density,
preserves raw counts separately from normalized expression, enforces sorting-fraction
separation with explicit selection-bias flags, and removes unsupported biological claims
(e.g., RNA union as tumor antigen coverage or RNA non-detection as proven antigen loss).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Any, Sequence

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.disease_analysis import (  # noqa: E402
    _check_single_cohort_integrity,
    validate_approved_disease,
    validate_cohort_dataset,
)
from src.panels import (  # noqa: E402
    APPROVED_TARGET_GENES,
    DEFAULT_CONFIG_DIR,
    validate_cart_target_candidate,
)
from src.provenance import record_analysis_provenance  # noqa: E402


DEFAULT_TABLES_DIR = PROJECT_ROOT / "results" / "tables"
DEFAULT_FIGURES_DIR = PROJECT_ROOT / "results" / "figures"
DEFAULT_DONOR_METRICS_FILENAME = "phase5_coexpression_donor_metrics.csv"
DEFAULT_SUMMARY_FILENAME = "phase5_coexpression_summary.csv"
DEFAULT_PROVENANCE_FILENAME = "phase5_rna_detection_coexpression_provenance.json"
DEFAULT_FIGURE_FILENAME = "07_target_coexpression_combinations.png"

TARGET_DISPLAY_NAMES: dict[str, str] = {
    "CD19": "CD19",
    "MS4A1": "CD20",
    "CD22": "CD22",
}

RNA_DETECTION_LIMITATIONS = (
    "rna_detection_gt_0_does_not_prove_cell_surface_antigen_positivity",
    "rna_non_detection_does_not_prove_antigen_loss_or_escape",
    "single_cell_rna_coexpression_does_not_prove_surface_protein_coexpression",
    "rna_union_detection_is_not_tumor_antigen_coverage",
    "dual_target_superiority_cannot_be_inferred_from_rna_alone",
)
# Alias maintained for downstream test imports
COEXPRESSION_CAVEAT_FLAGS = RNA_DETECTION_LIMITATIONS

DEFAULT_COMBINATIONS_BY_DISEASE: dict[str, list[tuple[str, ...]]] = {
    "LBCL": [
        ("CD19", "MS4A1"),
        ("CD19", "CD22"),
        ("MS4A1", "CD22"),
        ("CD19", "MS4A1", "CD22"),
    ],
    "MCL": [
        ("CD19", "MS4A1"),
        ("CD19", "CD22"),
        ("MS4A1", "CD22"),
        ("CD19", "MS4A1", "CD22"),
    ],
    "R/R B-ALL": [
        ("CD19", "MS4A1"),
        ("CD19", "CD22"),
        ("MS4A1", "CD22"),
        ("CD19", "MS4A1", "CD22"),
    ],
}

_AGGREGATED_TABLE_MARKERS = {
    "donor_count",
    "rna_mean_expression",
    "rna_median_expression",
    "cell_count",
}


def _classify_sorting_label(label: str) -> tuple[str, str]:
    """Map an explicit sorting-fraction label to a selection-bias status and explanatory flags."""
    upper = label.upper()
    if "CD19-" in upper and "CD20-" in upper:
        return (
            "selection_biased_cd19_cd20_depleted_fraction",
            "cd19_cd20_negative_sorted_fraction;residual_b_cells_subject_to_negative_sorting_selection",
        )
    if "CD19+" in upper and "CD20+" in upper:
        return (
            "selection_biased_cd19_cd20_enrichment",
            "cd19_cd20_positive_facs_enrichment;target_detection_fraction_not_unbiased_estimate_of_all_malignant_b_cells",
        )
    if "CD19-" in upper and "CD45+" in upper:
        return (
            "selection_biased_cd19_negative_cd45_positive_fraction",
            "cd19_negative_cd45_positive_sorted_fraction;separated_from_cd19_positive_fraction",
        )
    if "CD19+" in upper:
        return (
            "selection_biased_cd19_enrichment",
            "cd19_positive_sorted_fraction;target_detection_fraction_biased_by_cd19_sorting",
        )
    if "CD45+" in upper:
        return (
            "cd45_pan_leukocyte_sorted",
            "cd45_positive_sorted_pan_leukocyte_fraction",
        )
    if "UNSORTED" in upper:
        return (
            "unsorted_unbiased_for_target_sorting",
            "no_target_specific_sorting_reported",
        )
    return (
        "sorting_fraction_recorded_evaluate_bias",
        "custom_sorting_fraction_recorded",
    )


def resolve_sorting_fractions(
    meta_df: pd.DataFrame,
    *,
    dataset_accession: str,
    sorting_col: str | None = "sorting_fraction",
    allow_fraction_pooling: bool = False,
    pooling_justification: str | None = None,
) -> pd.DataFrame:
    """Resolve cell-level sorting fractions without silent pooling and annotate selection bias.

    Adds columns ``_sorting_fraction``, ``_selection_bias_status``, and ``_selection_bias_flags``.
    """
    if allow_fraction_pooling and (not pooling_justification or not str(pooling_justification).strip()):
        raise ValueError(
            "Pooling sorting fractions requires an explicit biological pooling_justification."
        )

    meta = meta_df.copy()
    acc = str(dataset_accession).strip()

    if sorting_col and sorting_col in meta.columns:
        raw_vals = meta[sorting_col].astype("object").fillna("").astype(str).str.strip()
        fractions: list[str] = []
        statuses: list[str] = []
        flags_list: list[str] = []
        for val in raw_vals:
            if val:
                st, fl = _classify_sorting_label(val)
                fractions.append(val)
                statuses.append(st)
                flags_list.append(fl)
            else:
                fractions.append("unavailable_in_metadata")
                statuses.append("selection_bias_non_evaluable_missing_sorting_metadata")
                flags_list.append("sorting_metadata_unavailable;selection_bias_non_evaluable")
        meta["_sorting_fraction"] = fractions
        meta["_selection_bias_status"] = statuses
        meta["_selection_bias_flags"] = flags_list
    elif acc == "GSE182434" and (
        "sample_id" in meta.columns or "geo_sample_title" in meta.columns
    ):
        sample_series = (
            meta["sample_id"].astype("object").fillna("").astype(str).str.strip()
            if "sample_id" in meta.columns
            else pd.Series("", index=meta.index)
        )
        title_series = (
            meta["geo_sample_title"].astype("object").fillna("").astype(str).str.strip()
            if "geo_sample_title" in meta.columns
            else pd.Series("", index=meta.index)
        )
        is_neg = sample_series.str.endswith("NB") | title_series.str.contains(
            "CD19-/CD20-", case=False, regex=False
        )
        meta["_sorting_fraction"] = np.where(
            is_neg,
            "CD19-CD20-_non_B_fraction",
            "CD19+CD20+_enriched_B_fraction",
        )
        meta["_selection_bias_status"] = np.where(
            is_neg,
            "selection_biased_cd19_cd20_depleted_fraction",
            "selection_biased_cd19_cd20_enrichment",
        )
        meta["_selection_bias_flags"] = np.where(
            is_neg,
            "cd19_cd20_negative_sorted_fraction;residual_b_cells_subject_to_negative_sorting_selection",
            "cd19_cd20_positive_facs_enrichment;target_detection_fraction_not_unbiased_estimate_of_all_malignant_b_cells",
        )
    elif acc == "GSE130116" and (
        "sample_title" in meta.columns or "treatment_status" in meta.columns
    ):
        title_series = (
            meta["sample_title"].astype("object").fillna("").astype(str).str.strip()
            if "sample_title" in meta.columns
            else pd.Series("", index=meta.index)
        )
        treat_series = (
            meta["treatment_status"].astype("object").fillna("").astype(str).str.strip().str.lower()
            if "treatment_status" in meta.columns
            else pd.Series("", index=meta.index)
        )
        is_healthy = title_series.str.contains("CD45", case=False, regex=False) | (
            treat_series == "healthy_control"
        )
        meta["_sorting_fraction"] = np.where(
            is_healthy,
            "CD45+_healthy_bm",
            "unseparated_1_to_5_CD19+_and_CD19-CD45+_mix",
        )
        meta["_selection_bias_status"] = np.where(
            is_healthy,
            "cd45_pan_leukocyte_sorted",
            "selection_biased_unseparated_sorting_fractions",
        )
        meta["_selection_bias_flags"] = np.where(
            is_healthy,
            "cd45_positive_sorted_pan_leukocyte_fraction",
            "cd19_pos_and_cd19_neg_cd45_pos_physically_mixed_1_to_5_in_geo;cell_level_sorting_fraction_unavailable_in_source_metadata;unbiased_malignant_detection_non_evaluable",
        )
    else:
        meta["_sorting_fraction"] = "unavailable_in_metadata"
        meta["_selection_bias_status"] = "selection_bias_non_evaluable_missing_sorting_metadata"
        meta["_selection_bias_flags"] = "sorting_metadata_unavailable;selection_bias_non_evaluable"

    if allow_fraction_pooling and meta["_sorting_fraction"].nunique() > 1:
        pooled_label = "+".join(sorted(meta["_sorting_fraction"].astype(str).unique().tolist()))
        meta["_sorting_fraction"] = f"pooled({pooled_label})"
        meta["_selection_bias_status"] = "explicitly_pooled_sorting_fractions"
        meta["_selection_bias_flags"] = (
            f"user_approved_fraction_pooling:{str(pooling_justification).strip()}"
        )

    return meta


def _validate_single_cell_metadata(
    obs_index: pd.Index,
    meta_df: pd.DataFrame,
    *,
    modality: str,
    donor_col: str,
    cell_id_col: str | None,
    expr_columns: Sequence[str] | None = None,
) -> pd.DataFrame:
    if str(modality).strip().lower() != "single_cell":
        raise ValueError(
            f"Single-cell RNA detection/co-expression strictly requires modality='single_cell'; "
            f"got modality='{modality}'. Same-cell patterns cannot be inferred from bulk or "
            "donor-aggregated data."
        )

    for col in ("modality", "platform_type"):
        if col in meta_df.columns:
            vals = (
                meta_df[col]
                .dropna()
                .astype(str)
                .str.strip()
                .str.lower()
                .unique()
                .tolist()
            )
            disallowed = [v for v in vals if v not in {"single_cell", "scrna_seq"}]
            if disallowed:
                raise ValueError(
                    f"Analysis requires single-cell observations; metadata column '{col}' "
                    f"contains non-single-cell values: {disallowed}."
                )

    col_union = set(meta_df.columns) | (set(expr_columns) if expr_columns is not None else set())
    found_agg = sorted(_AGGREGATED_TABLE_MARKERS.intersection(col_union))
    if found_agg:
        raise ValueError(
            f"Input appears to be a donor-aggregated/summary table (found columns {found_agg}). "
            "Provide cell-level expression and metadata."
        )

    _check_single_cohort_integrity(meta_df)

    if donor_col not in meta_df.columns:
        raise ValueError(
            f"Required donor column '{donor_col}' missing from single-cell metadata."
        )
    donor_missing = meta_df[donor_col].isna() | (meta_df[donor_col].astype(str).str.strip() == "")
    if donor_missing.any():
        raise ValueError(
            f"Donor column '{donor_col}' contains {int(donor_missing.sum())} missing/empty values."
        )

    meta = meta_df.copy()
    if cell_id_col is not None:
        if cell_id_col not in meta.columns:
            raise ValueError(f"Requested cell_id_col '{cell_id_col}' not found in metadata.")
        cell_ids = meta[cell_id_col]
        if cell_ids.isna().any() or (cell_ids.astype(str).str.strip() == "").any():
            raise ValueError(f"cell_id_col '{cell_id_col}' contains missing/empty identifiers.")
        if cell_ids.astype(str).nunique() != len(meta):
            raise ValueError(f"cell_id_col '{cell_id_col}' contains duplicate cell identifiers.")
    if obs_index.isna().any() or obs_index.nunique() != len(obs_index):
        raise ValueError("Single-cell expression index must contain unique cell identifiers.")
    if len(meta) != len(obs_index) or not meta.index.equals(obs_index):
        if set(meta.index) != set(obs_index):
            raise ValueError("Metadata index and expression index do not match for single-cell input.")
        meta = meta.loc[obs_index].copy()

    meta[donor_col] = meta[donor_col].astype(str).str.strip()
    return meta


def _slice_dense_cols(matrix: Any, var_names: pd.Index, genes: Sequence[str]) -> pd.DataFrame:
    name_to_idx = {str(g): i for i, g in enumerate(var_names)}
    data: dict[str, np.ndarray] = {}
    for sym in genes:
        if sym in name_to_idx:
            col = matrix[:, name_to_idx[sym]]
            arr = col.toarray().ravel() if hasattr(col, "toarray") else np.asarray(col).ravel()
            data[sym] = np.asarray(arr, dtype=float)
    return pd.DataFrame(data, index=pd.Index(var_names.shape if False else range(matrix.shape[0])))


def _extract_single_cell_matrices(
    *,
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    raw_counts_layer: str | None = None,
    genes: Sequence[str],
    modality: str,
    donor_col: str,
    cell_id_col: str | None,
    dataset_accession: str,
    sorting_col: str | None,
    subtype_col: str | None,
    treatment_col: str | None,
    detection_basis: str = "auto",
    allow_fraction_pooling: bool = False,
    pooling_justification: str | None = None,
) -> dict[str, Any]:
    """Load cell-level normalized and raw matrices, sequencing depths, and sorting strata."""
    if detection_basis not in {"auto", "raw_counts", "normalized_expression"}:
        raise ValueError(
            f"Unsupported detection_basis '{detection_basis}'; choose 'auto', 'raw_counts', or 'normalized_expression'."
        )

    validated_genes = tuple(genes)
    adata_obj = ad.read_h5ad(h5ad_path) if h5ad_path is not None else adata

    if adata_obj is not None:
        obs_raw = adata_obj.obs.copy()
        if adata_obj.obs_names.nunique() != len(adata_obj.obs_names):
            raise ValueError("Single-cell expression index must contain unique cell identifiers.")
        meta = _validate_single_cell_metadata(
            adata_obj.obs_names,
            obs_raw,
            modality=modality,
            donor_col=donor_col,
            cell_id_col=cell_id_col,
        )

        # Normalized expression matrix
        norm_mat = adata_obj.layers[layer] if (layer and layer in adata_obj.layers) else adata_obj.X
        if layer and layer not in adata_obj.layers:
            raise KeyError(f"Requested layer '{layer}' not found in AnnData layers.")

        # Raw count layer preservation check
        resolved_raw_layer = raw_counts_layer
        if resolved_raw_layer is None:
            for candidate_layer in ("raw_counts", "counts"):
                if candidate_layer in adata_obj.layers:
                    resolved_raw_layer = candidate_layer
                    break
        elif resolved_raw_layer not in adata_obj.layers:
            raise KeyError(f"Requested raw_counts_layer '{resolved_raw_layer}' not found in AnnData.")

        var_idx = pd.Index(map(str, adata_obj.var_names))
        name_to_idx = {str(g): i for i, g in enumerate(var_idx)}

        norm_data: dict[str, np.ndarray] = {}
        raw_data: dict[str, np.ndarray] = {}
        raw_mat_full = adata_obj.layers[resolved_raw_layer] if resolved_raw_layer else None

        for sym in validated_genes:
            if sym in name_to_idx:
                gi = name_to_idx[sym]
                col_norm = norm_mat[:, gi]
                arr_norm = col_norm.toarray().ravel() if hasattr(col_norm, "toarray") else np.asarray(col_norm).ravel()
                norm_data[sym] = np.asarray(arr_norm, dtype=float)
                if raw_mat_full is not None:
                    col_raw = raw_mat_full[:, gi]
                    arr_raw = col_raw.toarray().ravel() if hasattr(col_raw, "toarray") else np.asarray(col_raw).ravel()
                    raw_data[sym] = np.asarray(arr_raw, dtype=float)

        norm_df = pd.DataFrame(norm_data, index=meta.index)
        raw_df = pd.DataFrame(raw_data, index=meta.index) if raw_mat_full is not None else None

        # Per-cell sequencing depth across the whole cell (prefer obs total_counts or raw matrix row sum)
        if "total_counts" in meta.columns and pd.to_numeric(meta["total_counts"], errors="coerce").notna().all():
            total_umi = pd.to_numeric(meta["total_counts"], errors="raise").to_numpy(dtype=float)
            depth_source = "obs.total_counts"
        elif raw_mat_full is not None:
            row_sums = raw_mat_full.sum(axis=1)
            total_umi = np.asarray(row_sums).ravel().astype(float)
            depth_source = f"layers.{resolved_raw_layer}.sum"
        else:
            row_sums = norm_mat.sum(axis=1)
            total_umi = np.asarray(row_sums).ravel().astype(float)
            depth_source = "X_row_sum"
    else:
        if expression_df is None or metadata_df is None:
            raise ValueError("Provide 'adata', 'h5ad_path', or both 'expression_df' and 'metadata_df'.")
        meta = _validate_single_cell_metadata(
            expression_df.index,
            metadata_df,
            modality=modality,
            donor_col=donor_col,
            cell_id_col=cell_id_col,
            expr_columns=list(map(str, expression_df.columns)),
        )
        present_genes = [g for g in validated_genes if g in expression_df.columns]
        norm_df = expression_df.loc[meta.index, present_genes].apply(pd.to_numeric, errors="coerce")
        raw_df = None
        if raw_counts_layer == "raw_counts" and detection_basis == "raw_counts":
            raw_df = norm_df
        elif detection_basis == "raw_counts":
            raw_df = norm_df

        if "total_counts" in meta.columns and pd.to_numeric(meta["total_counts"], errors="coerce").notna().all():
            total_umi = pd.to_numeric(meta["total_counts"], errors="raise").to_numpy(dtype=float)
            depth_source = "metadata.total_counts"
        else:
            total_umi = expression_df.loc[meta.index].apply(pd.to_numeric, errors="coerce").sum(axis=1).to_numpy(dtype=float)
            depth_source = "expression_df_row_sum"

    if detection_basis == "raw_counts" and raw_df is None:
        raise ValueError("detection_basis='raw_counts' requested, but no raw counts layer is available.")

    if detection_basis == "auto":
        used_basis = "raw_counts" if raw_df is not None else "normalized_expression"
    else:
        used_basis = detection_basis

    detect_df = raw_df if (used_basis == "raw_counts" and raw_df is not None) else norm_df

    meta = resolve_sorting_fractions(
        meta,
        dataset_accession=dataset_accession,
        sorting_col=sorting_col,
        allow_fraction_pooling=allow_fraction_pooling,
        pooling_justification=pooling_justification,
    )
    meta["_total_umi"] = total_umi

    if subtype_col and subtype_col in meta.columns:
        meta["_subtype"] = (
            meta[subtype_col]
            .astype("object")
            .fillna("unspecified")
            .astype(str)
            .str.strip()
            .replace("", "unspecified")
        )
    else:
        meta["_subtype"] = "unspecified"

    if treatment_col and treatment_col in meta.columns:
        meta["_treatment_status"] = (
            meta[treatment_col]
            .astype("object")
            .fillna("unspecified")
            .astype(str)
            .str.strip()
            .replace("", "unspecified")
        )
    else:
        meta["_treatment_status"] = "unspecified"

    return {
        "meta": meta,
        "detect_df": detect_df,
        "norm_df": norm_df,
        "raw_df": raw_df,
        "detection_basis": used_basis,
        "depth_source": depth_source,
    }


def _validate_target_list(
    disease: str,
    genes: Sequence[str] | None,
    config_dir: Path | str | None,
) -> tuple[str, ...]:
    requested = tuple(genes) if genes is not None else APPROVED_TARGET_GENES
    if not requested:
        raise ValueError("At least one target gene must be provided.")
    validated: list[str] = []
    seen: set[str] = set()
    for sym in requested:
        rec = validate_cart_target_candidate(str(sym), disease=disease, config_dir=config_dir)
        canon = str(rec["gene_symbol"])
        if canon not in seen:
            validated.append(canon)
            seen.add(canon)
    return tuple(validated)


def _validate_combinations(
    disease: str,
    combinations: Sequence[Sequence[str]] | None,
    config_dir: Path | str | None,
) -> list[tuple[str, ...]]:
    validate_approved_disease(disease, config_dir=config_dir)
    raw_combos = combinations if combinations is not None else DEFAULT_COMBINATIONS_BY_DISEASE[disease]
    if not raw_combos:
        raise ValueError("At least one target combination must be provided.")

    validated: list[tuple[str, ...]] = []
    seen_labels: set[str] = set()
    for combo in raw_combos:
        cleaned = [str(sym).strip() for sym in combo if str(sym).strip()]
        if len(cleaned) < 2:
            raise ValueError(
                f"Target combination {combo!r} must contain at least 2 distinct surface targets."
            )
        if len(set(cleaned)) != len(cleaned):
            raise ValueError(f"Target combination {combo!r} contains duplicate symbols.")
        canon_combo: list[str] = []
        for sym in cleaned:
            rec = validate_cart_target_candidate(sym, disease=disease, config_dir=config_dir)
            canon_combo.append(str(rec["gene_symbol"]))
        label = " + ".join(canon_combo)
        if label not in seen_labels:
            validated.append(tuple(canon_combo))
            seen_labels.add(label)
    return validated


def _iqr(series: pd.Series) -> float:
    vals = pd.to_numeric(series, errors="coerce").dropna().to_numpy(dtype=float)
    if vals.size == 0:
        return np.nan
    return float(np.percentile(vals, 75) - np.percentile(vals, 25))


def _format_stratum_label(subtype_val: str, treat_val: str) -> str:
    parts = [p for p in (subtype_val, treat_val) if p and p != "unspecified"]
    return " | ".join(parts) if parts else "all_cells"


def analyze_single_cell_rna_detection(
    disease: str,
    genes: Sequence[str] | None = None,
    *,
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    raw_counts_layer: str | None = None,
    detection_basis: str = "auto",
    modality: str = "single_cell",
    dataset_accession: str = "UNSPECIFIED_SC",
    donor_col: str = "donor_id",
    cell_id_col: str | None = None,
    sorting_col: str | None = "sorting_fraction",
    subtype_col: str | None = "subtype",
    treatment_col: str | None = "treatment_status",
    detection_threshold: float = 0.0,
    sensitivity_thresholds: Sequence[float] | None = None,
    allow_fraction_pooling: bool = False,
    pooling_justification: str | None = None,
    config_dir: Path | str | None = None,
    manifest_path: Path | str | None = None,
    require_manifest: bool = False,
) -> dict[str, Any]:
    """Quantify donor-level single-cell RNA transcript detection for CD19, MS4A1, and CD22.

    Separates sorting fractions by default, preserves raw counts where available,
    distinguishes true zero counts from unmeasured genes, and never interprets
    RNA detection as surface antigen positivity or non-detection as antigen loss.
    """
    _, disease_category = validate_approved_disease(disease, config_dir=config_dir)
    validate_cohort_dataset(
        dataset_accession,
        disease=disease,
        tme_only=False,
        manifest_path=manifest_path,
        require_manifest=require_manifest,
    )
    validated_genes = _validate_target_list(disease, genes, config_dir=config_dir)

    extracted = _extract_single_cell_matrices(
        adata=adata,
        h5ad_path=h5ad_path,
        expression_df=expression_df,
        metadata_df=metadata_df,
        layer=layer,
        raw_counts_layer=raw_counts_layer,
        genes=validated_genes,
        modality=modality,
        donor_col=donor_col,
        cell_id_col=cell_id_col,
        dataset_accession=dataset_accession,
        sorting_col=sorting_col,
        subtype_col=subtype_col,
        treatment_col=treatment_col,
        detection_basis=detection_basis,
        allow_fraction_pooling=allow_fraction_pooling,
        pooling_justification=pooling_justification,
    )
    meta = extracted["meta"]
    detect_df = extracted["detect_df"]
    norm_df = extracted["norm_df"]
    used_basis = extracted["detection_basis"]
    depth_source = extracted["depth_source"]

    thresholds = (
        [float(t) for t in sensitivity_thresholds]
        if sensitivity_thresholds is not None
        else [float(detection_threshold)]
    )
    if not thresholds:
        raise ValueError("sensitivity_thresholds cannot be empty.")

    limitations_str = ";".join(RNA_DETECTION_LIMITATIONS)
    donor_rows: list[dict[str, Any]] = []

    group_keys = [
        "_subtype",
        "_treatment_status",
        "_sorting_fraction",
        "_selection_bias_status",
        "_selection_bias_flags",
        donor_col,
    ]
    for keys, grp_meta in meta.groupby(group_keys, sort=False):
        subtype_val, treat_val, sort_frac, bias_status, bias_flags, donor_id = keys
        cell_ids = grp_meta.index
        total_cells = int(len(cell_ids))
        stratum_label = _format_stratum_label(str(subtype_val), str(treat_val))
        med_umi = float(np.median(grp_meta["_total_umi"].to_numpy(dtype=float)))

        for thresh in thresholds:
            for sym in validated_genes:
                if sym not in detect_df.columns:
                    donor_rows.append(
                        {
                            "disease": disease,
                            "disease_category": disease_category,
                            "dataset_accession": dataset_accession,
                            "modality": "single_cell",
                            "subtype": str(subtype_val),
                            "treatment_status": str(treat_val),
                            "sorting_fraction": str(sort_frac),
                            "selection_bias_status": str(bias_status),
                            "selection_bias_flags": str(bias_flags),
                            "stratum_label": stratum_label,
                            "donor_id": str(donor_id),
                            "gene_symbol": sym,
                            "target_name": TARGET_DISPLAY_NAMES[sym],
                            "gene_presence_status": "not_measured",
                            "detection_basis": used_basis,
                            "detection_threshold": float(thresh),
                            "slice_id": f"{used_basis}__gt_{float(thresh):g}",
                            "total_cells_aggregation_rule": "do_not_sum_across_slice_id_filter_to_one_slice_id_and_one_gene_symbol",
                            "depth_metric_source": depth_source,
                            "detected_cells": np.nan,
                            "total_cells": total_cells,
                            "fraction_cells_with_detected_transcript": np.nan,
                            "donor_level_detection_fraction": np.nan,
                            "mean_normalized_expression": np.nan,
                            "median_total_umi": med_umi,
                            "rna_detection_limitations": limitations_str,
                            "rna_proves_surface_antigen_positivity": False,
                            "rna_non_detection_proves_antigen_loss": False,
                        }
                    )
                    continue

                d_vals = detect_df.loc[cell_ids, sym].to_numpy(dtype=float)
                n_vals = norm_df.loc[cell_ids, sym].to_numpy(dtype=float)
                if np.isnan(d_vals).any() or np.isnan(n_vals).any():
                    raise ValueError(
                        f"Gene '{sym}' contains NaN values in donor '{donor_id}' ({stratum_label})."
                    )

                det_cells = int(np.sum(d_vals > float(thresh)))
                det_frac = float(det_cells / total_cells) if total_cells > 0 else np.nan
                mean_norm = float(np.mean(n_vals))

                donor_rows.append(
                    {
                        "disease": disease,
                        "disease_category": disease_category,
                        "dataset_accession": dataset_accession,
                        "modality": "single_cell",
                        "subtype": str(subtype_val),
                        "treatment_status": str(treat_val),
                        "sorting_fraction": str(sort_frac),
                        "selection_bias_status": str(bias_status),
                        "selection_bias_flags": str(bias_flags),
                        "stratum_label": stratum_label,
                        "donor_id": str(donor_id),
                        "gene_symbol": sym,
                        "target_name": TARGET_DISPLAY_NAMES[sym],
                        "gene_presence_status": "measured",
                        "detection_basis": used_basis,
                        "detection_threshold": float(thresh),
                        "slice_id": f"{used_basis}__gt_{float(thresh):g}",
                        "total_cells_aggregation_rule": "do_not_sum_across_slice_id_filter_to_one_slice_id_and_one_gene_symbol",
                        "depth_metric_source": depth_source,
                        "detected_cells": det_cells,
                        "total_cells": total_cells,
                        "fraction_cells_with_detected_transcript": det_frac,
                        "donor_level_detection_fraction": det_frac,
                        "mean_normalized_expression": mean_norm,
                        "median_total_umi": med_umi,
                        "rna_detection_limitations": limitations_str,
                        "rna_proves_surface_antigen_positivity": False,
                        "rna_non_detection_proves_antigen_loss": False,
                    }
                )

    donor_df = pd.DataFrame(donor_rows).sort_values(
        ["disease", "stratum_label", "sorting_fraction", "detection_threshold", "gene_symbol", "donor_id"],
        kind="mergesort",
    ).reset_index(drop=True)

    sum_group_cols = [
        "disease",
        "disease_category",
        "dataset_accession",
        "modality",
        "subtype",
        "treatment_status",
        "sorting_fraction",
        "selection_bias_status",
        "selection_bias_flags",
        "stratum_label",
        "gene_symbol",
        "target_name",
        "gene_presence_status",
        "detection_basis",
        "detection_threshold",
        "depth_metric_source",
    ]
    summary_rows: list[dict[str, Any]] = []
    for keys, grp in donor_df.groupby(sum_group_cols, sort=False):
        (
            dis,
            dis_cat,
            acc,
            mod,
            subt,
            treat,
            sort_frac,
            bias_status,
            bias_flags,
            stratum,
            sym,
            t_name,
            presence,
            basis,
            thresh,
            d_src,
        ) = keys
        frac_vals = pd.to_numeric(grp["donor_level_detection_fraction"], errors="coerce").dropna()
        norm_vals = pd.to_numeric(grp["mean_normalized_expression"], errors="coerce").dropna()
        det_vals = pd.to_numeric(grp["detected_cells"], errors="coerce").dropna()

        summary_rows.append(
            {
                "disease": dis,
                "disease_category": dis_cat,
                "dataset_accession": acc,
                "modality": mod,
                "subtype": subt,
                "treatment_status": treat,
                "sorting_fraction": sort_frac,
                "selection_bias_status": bias_status,
                "selection_bias_flags": bias_flags,
                "stratum_label": stratum,
                "gene_symbol": sym,
                "target_name": t_name,
                "gene_presence_status": presence,
                "detection_basis": basis,
                "detection_threshold": float(thresh),
                "slice_id": f"{basis}__gt_{float(thresh):g}",
                "total_cells_aggregation_rule": "do_not_sum_across_slice_id_filter_to_one_slice_id_and_one_gene_symbol",
                "depth_metric_source": d_src,
                "donor_count": int(grp["donor_id"].nunique()),
                "total_cells": int(grp["total_cells"].sum()),
                "detected_cells_total": int(det_vals.sum()) if presence == "measured" else np.nan,
                "donor_level_detection_fraction_mean": float(frac_vals.mean()) if not frac_vals.empty else np.nan,
                "donor_level_detection_fraction_median": float(frac_vals.median()) if not frac_vals.empty else np.nan,
                "donor_level_detection_fraction_iqr": _iqr(frac_vals) if not frac_vals.empty else np.nan,
                "mean_normalized_expression_mean": float(norm_vals.mean()) if not norm_vals.empty else np.nan,
                "median_total_umi_median": float(grp["median_total_umi"].median()),
                "rna_detection_limitations": limitations_str,
                "rna_proves_surface_antigen_positivity": False,
                "rna_non_detection_proves_antigen_loss": False,
            }
        )

    summary_df = pd.DataFrame(summary_rows).sort_values(
        ["disease", "stratum_label", "sorting_fraction", "detection_threshold", "gene_symbol"],
        kind="mergesort",
    ).reset_index(drop=True)

    return {
        "disease": disease,
        "disease_category": disease_category,
        "dataset_accession": dataset_accession,
        "detection_basis": used_basis,
        "donor_metrics_df": donor_df,
        "summary_df": summary_df,
        "rna_detection_limitations": list(RNA_DETECTION_LIMITATIONS),
    }


def analyze_sequencing_depth_sensitivity(
    disease: str,
    genes: Sequence[str] | None = None,
    *,
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    raw_counts_layer: str | None = None,
    detection_basis: str = "auto",
    modality: str = "single_cell",
    dataset_accession: str = "UNSPECIFIED_SC",
    donor_col: str = "donor_id",
    cell_id_col: str | None = None,
    sorting_col: str | None = "sorting_fraction",
    subtype_col: str | None = "subtype",
    treatment_col: str | None = "treatment_status",
    thresholds: Sequence[float] = (0.0, 1.0, 4.0),
    config_dir: Path | str | None = None,
    manifest_path: Path | str | None = None,
    require_manifest: bool = False,
) -> pd.DataFrame:
    """Evaluate sequencing-depth and detection-threshold sensitivity across single cells.

    Bins cells by total UMI sequencing depth within each (stratum_label, sorting_fraction)
    and computes Spearman correlation between cell sequencing depth and binary RNA detection.
    """
    _, disease_category = validate_approved_disease(disease, config_dir=config_dir)
    validate_cohort_dataset(
        dataset_accession,
        disease=disease,
        tme_only=False,
        manifest_path=manifest_path,
        require_manifest=require_manifest,
    )
    validated_genes = _validate_target_list(disease, genes, config_dir=config_dir)
    if not thresholds:
        raise ValueError("thresholds cannot be empty.")

    extracted = _extract_single_cell_matrices(
        adata=adata,
        h5ad_path=h5ad_path,
        expression_df=expression_df,
        metadata_df=metadata_df,
        layer=layer,
        raw_counts_layer=raw_counts_layer,
        genes=validated_genes,
        modality=modality,
        donor_col=donor_col,
        cell_id_col=cell_id_col,
        dataset_accession=dataset_accession,
        sorting_col=sorting_col,
        subtype_col=subtype_col,
        treatment_col=treatment_col,
        detection_basis=detection_basis,
    )
    meta = extracted["meta"]
    detect_df = extracted["detect_df"]
    used_basis = extracted["detection_basis"]
    depth_source = extracted["depth_source"]
    limitations_str = ";".join(RNA_DETECTION_LIMITATIONS)

    rows: list[dict[str, Any]] = []
    stratum_group_cols = [
        "_subtype",
        "_treatment_status",
        "_sorting_fraction",
        "_selection_bias_status",
        "_selection_bias_flags",
    ]
    for keys, s_meta in meta.groupby(stratum_group_cols, sort=False):
        subt, treat, sort_frac, bias_status, bias_flags = keys
        stratum_label = _format_stratum_label(str(subt), str(treat))
        depths = s_meta["_total_umi"].to_numpy(dtype=float)
        unique_depths = np.unique(depths[np.isfinite(depths)])

        if len(unique_depths) <= 1 or len(s_meta) < 4:
            depth_bins = np.array(["uniform_depth"] * len(s_meta), dtype=object)
        elif len(unique_depths) < 3 or len(s_meta) < 9:
            med_d = float(np.median(depths))
            depth_bins = np.where(depths <= med_d, "low_depth", "high_depth")
        else:
            q33, q67 = np.quantile(depths, [1.0 / 3.0, 2.0 / 3.0])
            if q33 == q67:
                depth_bins = np.where(depths <= q33, "low_depth", "high_depth")
            else:
                depth_bins = np.where(
                    depths <= q33,
                    "low_depth",
                    np.where(depths <= q67, "mid_depth", "high_depth"),
                )

        s_work = s_meta.copy()
        s_work["_depth_bin"] = depth_bins

        for thresh in thresholds:
            t_val = float(thresh)
            for sym in validated_genes:
                if sym not in detect_df.columns:
                    continue
                # Within-donor Spearman correlation only (avoids cell-level pseudoreplication across donors; HIGH-02)
                donor_rs: list[float] = []
                for _, d_meta in s_work.groupby(donor_col, sort=False):
                    d_depths = d_meta["_total_umi"].to_numpy(dtype=float)
                    d_vals = detect_df.loc[d_meta.index, sym].to_numpy(dtype=float)
                    d_det = (d_vals > t_val).astype(float)
                    if len(np.unique(d_depths[np.isfinite(d_depths)])) > 1 and not np.all(d_det == d_det[0]):
                        sp = stats.spearmanr(d_depths, d_det)
                        if np.isfinite(sp.statistic):
                            donor_rs.append(float(sp.statistic))
                sp_r = float(np.median(donor_rs)) if donor_rs else np.nan
                sp_p = np.nan
                n_donors_stratum = int(s_meta[donor_col].nunique())

                for bin_name, b_meta in s_work.groupby("_depth_bin", sort=False):
                    b_ids = b_meta.index
                    b_vals = detect_df.loc[b_ids, sym].to_numpy(dtype=float)
                    b_det = b_vals > t_val
                    b_depths = b_meta["_total_umi"].to_numpy(dtype=float)

                    # Donor-level detection fraction inside this depth bin
                    donor_fracs = []
                    for _, d_meta in b_meta.groupby(donor_col, sort=False):
                        dv = detect_df.loc[d_meta.index, sym].to_numpy(dtype=float)
                        donor_fracs.append(float(np.mean(dv > t_val)))

                    rows.append(
                        {
                            "disease": disease,
                            "disease_category": disease_category,
                            "dataset_accession": dataset_accession,
                            "stratum_label": stratum_label,
                            "sorting_fraction": str(sort_frac),
                            "selection_bias_status": str(bias_status),
                            "selection_bias_flags": str(bias_flags),
                            "gene_symbol": sym,
                            "target_name": TARGET_DISPLAY_NAMES[sym],
                            "detection_basis": used_basis,
                            "detection_threshold": t_val,
                            "depth_metric_source": depth_source,
                            "depth_bin": str(bin_name),
                            "donor_count": int(b_meta[donor_col].nunique()),
                            "total_cells": int(len(b_ids)),
                            "detected_cells": int(np.sum(b_det)),
                            "fraction_cells_with_detected_transcript": float(np.mean(b_det)),
                            "donor_level_detection_fraction_mean": float(np.mean(donor_fracs)),
                            "median_total_umi": float(np.median(b_depths)),
                            "min_total_umi": float(np.min(b_depths)),
                            "max_total_umi": float(np.max(b_depths)),
                            "depth_detection_spearman_r": sp_r,
                            "depth_detection_spearman_p": sp_p,
                            "p_value_status": "omitted_cell_level_pseudoreplication_avoided",
                            "biological_unit_of_observation": "donor",
                            "n_donors_in_stratum": n_donors_stratum,
                            "rna_detection_limitations": limitations_str,
                        }
                    )

    if not rows:
        return pd.DataFrame()
    return pd.DataFrame(rows).sort_values(
        ["disease", "stratum_label", "sorting_fraction", "gene_symbol", "detection_threshold", "median_total_umi"],
        kind="mergesort",
    ).reset_index(drop=True)


def analyze_target_coexpression(
    disease: str,
    combinations: Sequence[Sequence[str]] | None = None,
    *,
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    raw_counts_layer: str | None = None,
    detection_basis: str = "auto",
    modality: str = "single_cell",
    dataset_accession: str = "UNSPECIFIED_SC",
    donor_col: str = "donor_id",
    cell_id_col: str | None = None,
    sorting_col: str | None = "sorting_fraction",
    subtype_col: str | None = "subtype",
    treatment_col: str | None = "treatment_status",
    expr_threshold: float = 0.0,
    sensitivity_thresholds: Sequence[float] | None = None,
    allow_fraction_pooling: bool = False,
    pooling_justification: str | None = None,
    config_dir: Path | str | None = None,
    manifest_path: Path | str | None = None,
    require_manifest: bool = False,
) -> dict[str, Any]:
    """Quantify donor-aware same-cell RNA detection patterns across CD19, MS4A1, and CD22.

    Evaluates:
      - CD19 + MS4A1
      - CD19 + CD22
      - MS4A1 + CD22
      - CD19 + MS4A1 + CD22

    Preserves sorting fractions separately unless explicitly justified, uses raw counts for
    transcript detection when available, reports RNA detection fractions strictly in [0.0, 1.0],
    and excludes unsupported concepts (RNA union as tumor antigen coverage, escape reservoirs,
    or proven dual-target superiority).
    """
    _, disease_category = validate_approved_disease(disease, config_dir=config_dir)
    validate_cohort_dataset(
        dataset_accession,
        disease=disease,
        tme_only=False,
        manifest_path=manifest_path,
        require_manifest=require_manifest,
    )
    validated_combos = _validate_combinations(disease, combinations, config_dir=config_dir)
    combo_genes = sorted({g for combo in validated_combos for g in combo})

    extracted = _extract_single_cell_matrices(
        adata=adata,
        h5ad_path=h5ad_path,
        expression_df=expression_df,
        metadata_df=metadata_df,
        layer=layer,
        raw_counts_layer=raw_counts_layer,
        genes=combo_genes,
        modality=modality,
        donor_col=donor_col,
        cell_id_col=cell_id_col,
        dataset_accession=dataset_accession,
        sorting_col=sorting_col,
        subtype_col=subtype_col,
        treatment_col=treatment_col,
        detection_basis=detection_basis,
        allow_fraction_pooling=allow_fraction_pooling,
        pooling_justification=pooling_justification,
    )
    meta = extracted["meta"]
    detect_df = extracted["detect_df"]
    used_basis = extracted["detection_basis"]
    depth_source = extracted["depth_source"]

    thresholds = (
        [float(t) for t in sensitivity_thresholds]
        if sensitivity_thresholds is not None
        else [float(expr_threshold)]
    )
    if not thresholds:
        raise ValueError("sensitivity_thresholds cannot be empty.")

    limitations_joined = ";".join(RNA_DETECTION_LIMITATIONS)
    donor_rows: list[dict[str, Any]] = []

    group_keys = [
        "_subtype",
        "_treatment_status",
        "_sorting_fraction",
        "_selection_bias_status",
        "_selection_bias_flags",
        donor_col,
    ]
    for keys, grp_meta in meta.groupby(group_keys, sort=False):
        subtype_val, treat_val, sort_frac, bias_status, bias_flags, donor_id = keys
        cell_ids = grp_meta.index
        total_cells = int(len(cell_ids))
        stratum_label = _format_stratum_label(str(subtype_val), str(treat_val))
        med_umi = float(np.median(grp_meta["_total_umi"].to_numpy(dtype=float)))

        for thresh_val in thresholds:
            for combo in validated_combos:
                combo_label = " + ".join(combo)
                combo_size = len(combo)
                target_a = combo[0]
                target_b = combo[1] if combo_size == 2 else ""
                missing = [sym for sym in combo if sym not in detect_df.columns]

                if missing:
                    donor_rows.append(
                        {
                            "disease": disease,
                            "disease_category": disease_category,
                            "dataset_accession": dataset_accession,
                            "modality": "single_cell",
                            "subtype": str(subtype_val),
                            "treatment_status": str(treat_val),
                            "sorting_fraction": str(sort_frac),
                            "selection_bias_status": str(bias_status),
                            "selection_bias_flags": str(bias_flags),
                            "stratum_label": stratum_label,
                            "donor_id": str(donor_id),
                            "total_cells": total_cells,
                            "median_total_umi": med_umi,
                            "combination_label": combo_label,
                            "target_a": target_a,
                            "target_b": target_b,
                            "targets_json": json.dumps(list(combo)),
                            "combo_size": combo_size,
                            "detection_basis": used_basis,
                            "detection_threshold": thresh_val,
                            "depth_metric_source": depth_source,
                            "combination_measurement_status": "missing_target_in_dataset",
                            "missing_targets": ";".join(missing),
                            "all_targets_rna_detected_cells": np.nan,
                            "fraction_cells_all_targets_rna_detected": np.nan,
                            "both_targets_rna_detected_cells": np.nan,
                            "fraction_cells_both_targets_rna_detected": np.nan,
                            "target_a_only_rna_detected_cells": np.nan,
                            "fraction_cells_target_a_only_rna_detected": np.nan,
                            "target_b_only_rna_detected_cells": np.nan,
                            "fraction_cells_target_b_only_rna_detected": np.nan,
                            "partial_targets_rna_detected_cells": np.nan,
                            "fraction_cells_partial_targets_rna_detected": np.nan,
                            "single_target_rna_detected_cells": np.nan,
                            "fraction_cells_single_target_rna_detected": np.nan,
                            "no_target_rna_detected_cells": np.nan,
                            "fraction_cells_no_target_rna_detected": np.nan,
                            "any_target_rna_detected_cells": np.nan,
                            "fraction_cells_any_target_rna_detected": np.nan,
                            "rna_detection_limitations": limitations_joined,
                            "caveat_flags": limitations_joined,
                            "rna_proves_surface_antigen_positivity": False,
                            "rna_non_detection_proves_antigen_loss": False,
                            "surface_protein_coexpression_inferred": False,
                            "dual_target_superiority_proven": False,
                        }
                    )
                    continue

                det_map: dict[str, np.ndarray] = {}
                for sym in combo:
                    vals = detect_df.loc[cell_ids, sym].to_numpy(dtype=float)
                    if np.isnan(vals).any():
                        raise ValueError(
                            f"Gene '{sym}' contains NaN values in donor '{donor_id}' ({stratum_label})."
                        )
                    det_map[sym] = vals > thresh_val

                det_matrix = np.column_stack([det_map[sym] for sym in combo])
                det_sum = det_matrix.sum(axis=1)

                all_det_cnt = int((det_sum == combo_size).sum())
                no_det_cnt = int((det_sum == 0).sum())
                any_det_cnt = total_cells - no_det_cnt
                single_det_cnt = int((det_sum == 1).sum())

                all_det_frac = float(all_det_cnt / total_cells)
                no_det_frac = float(no_det_cnt / total_cells)
                any_det_frac = float(any_det_cnt / total_cells)
                single_det_frac = float(single_det_cnt / total_cells)

                if combo_size == 2:
                    both_det_cnt: Any = all_det_cnt
                    both_det_frac = all_det_frac
                    a_only_cnt: Any = int((det_map[target_a] & (~det_map[target_b])).sum())
                    b_only_cnt: Any = int(((~det_map[target_a]) & det_map[target_b]).sum())
                    a_only_frac = float(a_only_cnt / total_cells)
                    b_only_frac = float(b_only_cnt / total_cells)
                    partial_cnt = 0
                    partial_frac = 0.0
                else:
                    both_det_cnt = np.nan
                    both_det_frac = np.nan
                    a_only_cnt = np.nan
                    b_only_cnt = np.nan
                    a_only_frac = np.nan
                    b_only_frac = np.nan
                    partial_cnt = int(((det_sum >= 1) & (det_sum < combo_size)).sum())
                    partial_frac = float(partial_cnt / total_cells)

                donor_rows.append(
                    {
                        "disease": disease,
                        "disease_category": disease_category,
                        "dataset_accession": dataset_accession,
                        "modality": "single_cell",
                        "subtype": str(subtype_val),
                        "treatment_status": str(treat_val),
                        "sorting_fraction": str(sort_frac),
                        "selection_bias_status": str(bias_status),
                        "selection_bias_flags": str(bias_flags),
                        "stratum_label": stratum_label,
                        "donor_id": str(donor_id),
                        "total_cells": total_cells,
                        "median_total_umi": med_umi,
                        "combination_label": combo_label,
                        "target_a": target_a,
                        "target_b": target_b,
                        "targets_json": json.dumps(list(combo)),
                        "combo_size": combo_size,
                        "detection_basis": used_basis,
                        "detection_threshold": thresh_val,
                        "depth_metric_source": depth_source,
                        "combination_measurement_status": "measured",
                        "missing_targets": "",
                        "all_targets_rna_detected_cells": all_det_cnt,
                        "fraction_cells_all_targets_rna_detected": all_det_frac,
                        "both_targets_rna_detected_cells": both_det_cnt,
                        "fraction_cells_both_targets_rna_detected": both_det_frac,
                        "target_a_only_rna_detected_cells": a_only_cnt,
                        "fraction_cells_target_a_only_rna_detected": a_only_frac,
                        "target_b_only_rna_detected_cells": b_only_cnt,
                        "fraction_cells_target_b_only_rna_detected": b_only_frac,
                        "partial_targets_rna_detected_cells": partial_cnt,
                        "fraction_cells_partial_targets_rna_detected": partial_frac,
                        "single_target_rna_detected_cells": single_det_cnt,
                        "fraction_cells_single_target_rna_detected": single_det_frac,
                        "no_target_rna_detected_cells": no_det_cnt,
                        "fraction_cells_no_target_rna_detected": no_det_frac,
                        "any_target_rna_detected_cells": any_det_cnt,
                        "fraction_cells_any_target_rna_detected": any_det_frac,
                        "rna_detection_limitations": limitations_joined,
                        "caveat_flags": limitations_joined,
                        "rna_proves_surface_antigen_positivity": False,
                        "rna_non_detection_proves_antigen_loss": False,
                        "surface_protein_coexpression_inferred": False,
                        "dual_target_superiority_proven": False,
                    }
                )

    donor_metrics_df = pd.DataFrame(donor_rows).sort_values(
        [
            "disease",
            "stratum_label",
            "sorting_fraction",
            "detection_threshold",
            "combination_label",
            "donor_id",
        ],
        kind="mergesort",
    ).reset_index(drop=True)

    frac_metrics_to_aggregate = (
        "fraction_cells_all_targets_rna_detected",
        "fraction_cells_both_targets_rna_detected",
        "fraction_cells_target_a_only_rna_detected",
        "fraction_cells_target_b_only_rna_detected",
        "fraction_cells_partial_targets_rna_detected",
        "fraction_cells_single_target_rna_detected",
        "fraction_cells_no_target_rna_detected",
        "fraction_cells_any_target_rna_detected",
    )

    summary_group_cols = [
        "disease",
        "disease_category",
        "dataset_accession",
        "modality",
        "subtype",
        "treatment_status",
        "sorting_fraction",
        "selection_bias_status",
        "selection_bias_flags",
        "stratum_label",
        "combination_label",
        "target_a",
        "target_b",
        "targets_json",
        "combo_size",
        "detection_basis",
        "detection_threshold",
        "depth_metric_source",
        "combination_measurement_status",
    ]

    summary_rows: list[dict[str, Any]] = []
    for keys, grp in donor_metrics_df.groupby(summary_group_cols, sort=False):
        (
            dis,
            dis_cat,
            acc,
            mod,
            subt,
            treat,
            sort_frac,
            bias_status,
            bias_flags,
            stratum,
            combo_label,
            t_a,
            t_b,
            t_json,
            c_size,
            basis,
            thresh_val,
            d_src,
            meas_status,
        ) = keys

        row: dict[str, Any] = {
            "disease": dis,
            "disease_category": dis_cat,
            "dataset_accession": acc,
            "modality": mod,
            "subtype": subt,
            "treatment_status": treat,
            "sorting_fraction": sort_frac,
            "selection_bias_status": bias_status,
            "selection_bias_flags": bias_flags,
            "stratum_label": stratum,
            "combination_label": combo_label,
            "target_a": t_a,
            "target_b": t_b,
            "targets_json": t_json,
            "combo_size": int(c_size),
            "detection_basis": basis,
            "detection_threshold": float(thresh_val),
            "depth_metric_source": d_src,
            "combination_measurement_status": meas_status,
            "donor_count": int(grp["donor_id"].nunique()),
            "total_cells": int(grp["total_cells"].sum()),
            "median_total_umi_median": float(grp["median_total_umi"].median()),
        }

        for metric_col in frac_metrics_to_aggregate:
            vals = pd.to_numeric(grp[metric_col], errors="coerce").dropna()
            if meas_status == "measured" and not vals.empty:
                row[f"{metric_col}_mean"] = float(vals.mean())
                row[f"{metric_col}_median"] = float(vals.median())
                row[f"{metric_col}_iqr"] = _iqr(vals)
            else:
                row[f"{metric_col}_mean"] = np.nan
                row[f"{metric_col}_median"] = np.nan
                row[f"{metric_col}_iqr"] = np.nan

        row["rna_detection_limitations"] = limitations_joined
        row["caveat_flags"] = limitations_joined
        row["rna_proves_surface_antigen_positivity"] = False
        row["rna_non_detection_proves_antigen_loss"] = False
        row["surface_protein_coexpression_inferred"] = False
        row["dual_target_superiority_proven"] = False
        summary_rows.append(row)

    summary_df = pd.DataFrame(summary_rows).sort_values(
        [
            "disease",
            "stratum_label",
            "sorting_fraction",
            "detection_threshold",
            "combo_size",
            "combination_label",
        ],
        kind="mergesort",
    ).reset_index(drop=True)

    return {
        "disease": disease,
        "disease_category": disease_category,
        "dataset_accession": dataset_accession,
        "modality": "single_cell",
        "detection_basis": used_basis,
        "donor_metrics_df": donor_metrics_df,
        "summary_df": summary_df,
        "combinations_evaluated": [list(c) for c in validated_combos],
        "caveat_flags": list(RNA_DETECTION_LIMITATIONS),
        "rna_detection_limitations": list(RNA_DETECTION_LIMITATIONS),
    }


def save_coexpression_outputs(
    results: dict[str, Any] | Sequence[dict[str, Any]],
    output_tables_dir: Path | str = DEFAULT_TABLES_DIR,
    provenance_path: Path | str | None = None,
    input_files: Sequence[Path | str] | None = None,
    generate_figure: bool = False,
    figure_path: Path | str | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Export Phase 5 donor-level and summary co-expression CSVs, provenance JSON, and optional Figure 7."""
    result_list = [results] if isinstance(results, dict) else list(results)
    if not result_list:
        raise ValueError("At least one co-expression result dictionary is required.")

    donor_df = pd.concat([r["donor_metrics_df"] for r in result_list], ignore_index=True)
    summary_df = pd.concat([r["summary_df"] for r in result_list], ignore_index=True)

    tables_dir = Path(output_tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    donor_path = tables_dir / DEFAULT_DONOR_METRICS_FILENAME
    summary_path = tables_dir / DEFAULT_SUMMARY_FILENAME
    prov_out = (
        Path(provenance_path)
        if provenance_path is not None
        else tables_dir / DEFAULT_PROVENANCE_FILENAME
    )

    donor_df.to_csv(donor_path, index=False)
    summary_df.to_csv(summary_path, index=False)

    cfg_dir = Path(config_dir) if config_dir is not None else DEFAULT_CONFIG_DIR
    prov_record = record_analysis_provenance(
        analysis_name="single_cell_rna_detection_and_coexpression",
        output_path=prov_out,
        input_files=list(input_files or []),
        config_files=[
            cfg_dir / "target_panels.yaml",
            cfg_dir / "disease_panels.yaml",
            cfg_dir / "dataset_manifest.yaml",
        ],
        parameters={
            "modality": "single_cell",
            "approved_targets": list(APPROVED_TARGET_GENES),
            "diseases": sorted({r["disease"] for r in result_list}),
            "cross_cohort_pooling": False,
            "sorting_fraction_pooling": False,
        },
        datasets=[r["dataset_accession"] for r in result_list],
        disclaimers=list(RNA_DETECTION_LIMITATIONS),
        extra_metadata={
            "phase5_coexpression_donor_metrics_csv": str(donor_path),
            "phase5_coexpression_summary_csv": str(summary_path),
        },
    )

    rendered_figure: Path | None = None
    if generate_figure:
        from src.visualize import plot_target_coexpression

        fig_out = (
            Path(figure_path)
            if figure_path is not None
            else DEFAULT_FIGURES_DIR / DEFAULT_FIGURE_FILENAME
        )
        rendered_figure = plot_target_coexpression(summary_df, output_path=fig_out)

    return {
        "donor_metrics_df": donor_df,
        "summary_df": summary_df,
        "donor_metrics_path": donor_path,
        "summary_path": summary_path,
        "provenance_path": prov_out,
        "provenance_record": prov_record,
        "figure_path": rendered_figure,
    }


def generate_phase5_validated_outputs(
    *,
    processed_dir: Path | None = None,
    output_dir: Path | None = None,
    generate_figure: bool = False,
) -> dict[str, Path]:
    """Run full Phase 5 validation across GSE182434 (LBCL) and GSE130116 (R/R B-ALL)."""
    proc_dir = processed_dir or (PROJECT_ROOT / "data" / "processed")
    out_dir = output_dir or DEFAULT_TABLES_DIR
    out_dir.mkdir(parents=True, exist_ok=True)

    from src.qc.data_contract import validate_data_contract

    lbcl_path = proc_dir / "gse182434_lbcl_malignant_bcells_reconstructed.h5ad"
    ball_path = proc_dir / "gse130116_rr_ball_bcells_reconstructed.h5ad"
    if not lbcl_path.exists():
        raise FileNotFoundError(f"Missing reconstructed LBCL H5AD: {lbcl_path}")
    if not ball_path.exists():
        raise FileNotFoundError(f"Missing reconstructed B-ALL B-cell H5AD: {ball_path}")
    lbcl_adata = ad.read_h5ad(lbcl_path)
    ball_adata = ad.read_h5ad(ball_path)
    validate_data_contract(lbcl_adata, require_raw_counts=True)
    validate_data_contract(ball_adata, require_raw_counts=True)

    # A. Single-target RNA detection (raw counts > 0, 1, 4 UMIs; plus normalized log1p > 0.0, 0.5)
    det_results = [
        analyze_single_cell_rna_detection(
            "LBCL",
            adata=lbcl_adata,
            dataset_accession="GSE182434",
            subtype_col="published_coo",
            raw_counts_layer="raw_counts",
            detection_basis="raw_counts",
            sensitivity_thresholds=[0.0, 1.0, 4.0],
            require_manifest=True,
        ),
        analyze_single_cell_rna_detection(
            "LBCL",
            adata=lbcl_adata,
            dataset_accession="GSE182434",
            subtype_col="published_coo",
            raw_counts_layer="raw_counts",
            detection_basis="normalized_expression",
            sensitivity_thresholds=[0.0, 0.5],
            require_manifest=True,
        ),
        analyze_single_cell_rna_detection(
            "R/R B-ALL",
            adata=ball_adata,
            dataset_accession="GSE130116",
            raw_counts_layer="raw_counts",
            detection_basis="raw_counts",
            sensitivity_thresholds=[0.0, 1.0, 4.0],
            require_manifest=True,
        ),
        analyze_single_cell_rna_detection(
            "R/R B-ALL",
            adata=ball_adata,
            dataset_accession="GSE130116",
            raw_counts_layer="raw_counts",
            detection_basis="normalized_expression",
            sensitivity_thresholds=[0.0, 0.5],
            require_manifest=True,
        ),
    ]
    det_donor_df = pd.concat([r["donor_metrics_df"] for r in det_results], ignore_index=True)
    det_summary_df = pd.concat([r["summary_df"] for r in det_results], ignore_index=True)
    det_donor_path = out_dir / "phase5_rna_detection_donor_metrics.csv"
    det_summary_path = out_dir / "phase5_rna_detection_summary.csv"
    det_donor_df.to_csv(det_donor_path, index=False)
    det_summary_df.to_csv(det_summary_path, index=False)

    # B. Sequencing-depth & threshold sensitivity
    depth_df = pd.concat(
        [
            analyze_sequencing_depth_sensitivity(
                "LBCL",
                adata=lbcl_adata,
                dataset_accession="GSE182434",
                subtype_col="published_coo",
                raw_counts_layer="raw_counts",
                detection_basis="raw_counts",
                thresholds=(0.0, 1.0, 4.0),
                require_manifest=True,
            ),
            analyze_sequencing_depth_sensitivity(
                "R/R B-ALL",
                adata=ball_adata,
                dataset_accession="GSE130116",
                raw_counts_layer="raw_counts",
                detection_basis="raw_counts",
                thresholds=(0.0, 1.0, 4.0),
                require_manifest=True,
            ),
        ],
        ignore_index=True,
    )
    depth_path = out_dir / "phase5_depth_and_threshold_sensitivity.csv"
    depth_df.to_csv(depth_path, index=False)

    # C. Same-cell RNA co-detection patterns across CD19, MS4A1, CD22
    coexp_results = [
        analyze_target_coexpression(
            "LBCL",
            adata=lbcl_adata,
            dataset_accession="GSE182434",
            subtype_col="published_coo",
            raw_counts_layer="raw_counts",
            detection_basis="raw_counts",
            sensitivity_thresholds=[0.0, 1.0],
            require_manifest=True,
        ),
        analyze_target_coexpression(
            "R/R B-ALL",
            adata=ball_adata,
            dataset_accession="GSE130116",
            raw_counts_layer="raw_counts",
            detection_basis="raw_counts",
            sensitivity_thresholds=[0.0, 1.0],
            require_manifest=True,
        ),
    ]
    saved_coexp = save_coexpression_outputs(
        coexp_results,
        output_tables_dir=out_dir,
        provenance_path=out_dir / DEFAULT_PROVENANCE_FILENAME,
        input_files=[lbcl_path, ball_path],
        generate_figure=generate_figure,
    )

    # Enrich provenance JSON with all Phase 5 outputs
    prov_path = saved_coexp["provenance_path"]
    record_analysis_provenance(
        analysis_name="phase5_rna_detection_coexpression_and_selection_bias",
        output_path=prov_path,
        input_files=[lbcl_path, ball_path],
        config_files=[
            DEFAULT_CONFIG_DIR / "target_panels.yaml",
            DEFAULT_CONFIG_DIR / "disease_panels.yaml",
            DEFAULT_CONFIG_DIR / "dataset_manifest.yaml",
        ],
        parameters={
            "approved_targets": list(APPROVED_TARGET_GENES),
            "combinations": [list(c) for c in DEFAULT_COMBINATIONS_BY_DISEASE["LBCL"]],
            "raw_count_detection_thresholds": [0.0, 1.0, 4.0],
            "normalized_detection_thresholds": [0.0, 0.5],
            "sorting_fractions_separated": True,
        },
        datasets=["GSE182434", "GSE130116"],
        disclaimers=list(RNA_DETECTION_LIMITATIONS),
        extra_metadata={
            "phase5_rna_detection_donor_metrics_csv": str(det_donor_path),
            "phase5_rna_detection_summary_csv": str(det_summary_path),
            "phase5_coexpression_donor_metrics_csv": str(saved_coexp["donor_metrics_path"]),
            "phase5_coexpression_summary_csv": str(saved_coexp["summary_path"]),
            "phase5_depth_and_threshold_sensitivity_csv": str(depth_path),
        },
    )

    return {
        "rna_detection_donor": det_donor_path,
        "rna_detection_summary": det_summary_path,
        "coexpression_donor": saved_coexp["donor_metrics_path"],
        "coexpression_summary": saved_coexp["summary_path"],
        "depth_sensitivity": depth_path,
        "provenance": prov_path,
    }


def _parse_combo_arg(raw_combo: str) -> tuple[str, ...]:
    parts = [p.strip() for p in raw_combo.split("+") if p.strip()]
    return tuple(parts)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments for Phase 5 RNA detection and co-expression analysis."""
    parser = argparse.ArgumentParser(
        description="Analyze single-cell CAR-T RNA detection and co-expression (strictly CD19, MS4A1, CD22)."
    )
    parser.add_argument(
        "--run-phase5-validation",
        action="store_true",
        help="Run full Phase 5 validation across GSE182434 and GSE130116.",
    )
    parser.add_argument(
        "--disease",
        choices=["LBCL", "MCL", "R/R B-ALL"],
        help="Approved disease entity.",
    )
    parser.add_argument("--h5ad", help="Path to single-cell .h5ad input file.")
    parser.add_argument("--dataset-accession", help="Registered GEO dataset accession.")
    parser.add_argument(
        "--combinations",
        nargs="+",
        default=None,
        help="Optional target combinations formatted as A+B or A+B+C (e.g., CD19+CD22 CD19+MS4A1).",
    )
    parser.add_argument(
        "--thresholds",
        nargs="+",
        type=float,
        default=[0.0],
        help="RNA detection threshold(s) (default: 0.0).",
    )
    parser.add_argument("--donor-col", default="donor_id", help="Donor ID column in adata.obs.")
    parser.add_argument("--sorting-col", default="sorting_fraction", help="Sorting fraction column.")
    parser.add_argument("--subtype-col", default="subtype", help="Subtype column in adata.obs.")
    parser.add_argument("--treatment-col", default="treatment_status", help="Treatment column in adata.obs.")
    parser.add_argument(
        "--output-tables-dir",
        default=str(DEFAULT_TABLES_DIR),
        help="Directory for coexpression CSVs and provenance JSON.",
    )
    parser.add_argument("--generate-figure", action="store_true", help="Generate Figure 7 PNG.")
    parser.add_argument(
        "--figure-path",
        default=str(DEFAULT_FIGURES_DIR / DEFAULT_FIGURE_FILENAME),
        help="Output PNG path when --generate-figure is set.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    if args.run_phase5_validation:
        outputs = generate_phase5_validated_outputs(
            output_dir=Path(args.output_tables_dir),
            generate_figure=args.generate_figure,
        )
        for name, path in outputs.items():
            print(f"[OK] {name}: {path}")
        return

    if not args.disease or not args.h5ad or not args.dataset_accession:
        raise ValueError("Provide --run-phase5-validation OR all of --disease, --h5ad, and --dataset-accession.")

    combos = [_parse_combo_arg(raw) for raw in args.combinations] if args.combinations else None
    res = analyze_target_coexpression(
        args.disease,
        combinations=combos,
        h5ad_path=args.h5ad,
        modality="single_cell",
        dataset_accession=args.dataset_accession,
        donor_col=args.donor_col,
        sorting_col=args.sorting_col,
        subtype_col=args.subtype_col,
        treatment_col=args.treatment_col,
        sensitivity_thresholds=args.thresholds,
        require_manifest=True,
    )
    saved = save_coexpression_outputs(
        res,
        output_tables_dir=args.output_tables_dir,
        input_files=[args.h5ad],
        generate_figure=args.generate_figure,
        figure_path=args.figure_path,
    )
    print(f"[OK] Co-expression donor metrics saved: {saved['donor_metrics_path']}")
    print(f"[OK] Co-expression summary saved: {saved['summary_path']}")
    print(f"[OK] Co-expression provenance saved: {saved['provenance_path']}")
    if saved["figure_path"] is not None:
        print(f"[OK] Co-expression figure saved: {saved['figure_path']}")


if __name__ == "__main__":
    main()
