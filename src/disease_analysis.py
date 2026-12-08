"""Modular disease biology analyzers for LBCL, MCL, and R/R B-ALL in CARTAtlas."""

import argparse
from pathlib import Path
import sys
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.development_atlas import normalize_input_data  # noqa: E402
from src.panels import (  # noqa: E402
    DEFAULT_CONFIG_DIR,
    get_disease_panel,
    load_target_panels,
)
from src.provenance import (  # noqa: E402
    load_dataset_manifest,
    record_analysis_provenance,
    validate_dataset_for_role,
)


DEFAULT_TABLES_DIR = PROJECT_ROOT / "results" / "tables"
DEFAULT_FIGURES_DIR = PROJECT_ROOT / "results" / "figures"
DEFAULT_SUMMARY_FILENAME = "disease_expression_summary.csv"
DEFAULT_DONOR_METRICS_FILENAME = "disease_donor_metrics.csv"
DEFAULT_DIFF_STATS_FILENAME = "disease_differential_stats.csv"
DEFAULT_PROVENANCE_FILENAME = "disease_analysis_provenance.json"
DEFAULT_DISEASE_FIGURE_FILENAME = "05_disease_target_profiles.png"

DISEASE_CATEGORIES = {
    "LBCL": "B-cell lymphoma",
    "MCL": "B-cell lymphoma",
    "R/R B-ALL": "B-cell precursor acute lymphoblastic leukemia",
}

_DISEASE_BIOLOGY_MARKERS = {
    "LBCL": [
        ("IRF4", "coo_and_identity_marker"),
        ("BCL6", "coo_and_identity_marker"),
        ("BCL2", "coo_and_identity_marker"),
        ("MYC", "coo_and_identity_marker"),
        ("PAX5", "coo_and_identity_marker"),
        ("MME", "coo_and_identity_marker"),
        ("PRDM1", "coo_and_identity_marker"),
        ("CD79A", "bcr_signaling_marker"),
        ("SYK", "bcr_signaling_marker"),
        ("BTK", "bcr_signaling_marker"),
        ("BLNK", "bcr_signaling_marker"),
        ("CARD11", "bcr_signaling_marker"),
    ],
    "MCL": [
        ("CCND1", "mcl_biology_diagnostic_marker"),
        ("SOX11", "mcl_biology_diagnostic_marker"),
        ("CD5", "mcl_biology_diagnostic_marker"),
        ("PAX5", "mcl_biology_diagnostic_marker"),
        ("CD79A", "bcr_signaling_marker"),
        ("BTK", "bcr_signaling_marker"),
    ],
    "R/R B-ALL": [
        ("DNTT", "early_bcell_and_plasticity_marker"),
        ("MME", "early_bcell_and_plasticity_marker"),
        ("PAX5", "early_bcell_and_plasticity_marker"),
        ("EBF1", "early_bcell_and_plasticity_marker"),
        ("CD34", "early_bcell_and_plasticity_marker"),
        ("VPREB1", "early_bcell_and_plasticity_marker"),
        ("IGLL1", "early_bcell_and_plasticity_marker"),
        ("TCF3", "early_bcell_and_plasticity_marker"),
        ("IKZF1", "early_bcell_and_plasticity_marker"),
        ("RAG1", "early_bcell_and_plasticity_marker"),
        ("RAG2", "early_bcell_and_plasticity_marker"),
    ],
}

_BALL_TREATMENT_SYNONYMS = {
    "diagnosis": "pre_treatment",
    "pre_treatment": "pre_treatment",
    "pre_treatment_diagnosis": "pre_treatment",
    "baseline": "pre_treatment",
    "relapse": "relapse",
    "post_treatment": "relapse",
    "relapse_post_therapy": "relapse",
    "refractory": "relapse",
    "healthy_control": "healthy_control",
    "normal_b_cell": "healthy_control",
    "control": "healthy_control",
}


def validate_approved_disease(
    disease_code: str,
    config_dir: Path | str | None = None,
) -> tuple[dict[str, Any], str]:
    """Validate disease_code strictly against LBCL, MCL, and R/R B-ALL and return panel + category."""
    panel = get_disease_panel(disease_code, config_dir=config_dir)
    return panel, DISEASE_CATEGORIES[disease_code]


def validate_cohort_dataset(
    dataset_accession: str | None,
    disease: str,
    tme_only: bool = False,
    manifest_path: Path | str | None = None,
    require_manifest: bool = False,
) -> tuple[dict[str, Any] | None, str]:
    """
    Validate dataset accession against config/dataset_manifest.yaml.
    Blocks excluded datasets (e.g., GSE184031 with CD19+ depletion) from malignant B-cell
    quantification unless tme_only=True.
    """
    analytical_role = "microenvironment_only" if tme_only else "malignant_bcell_quantification"
    if dataset_accession is None or not str(dataset_accession).strip():
        if require_manifest:
            raise ValueError("dataset_accession is required when require_manifest=True.")
        return None, analytical_role

    acc = str(dataset_accession).strip()
    manifest = load_dataset_manifest(manifest_path=manifest_path)
    datasets = manifest.get("datasets", {})

    if acc not in datasets:
        if require_manifest:
            raise ValueError(f"Dataset '{acc}' is not registered in dataset_manifest.yaml.")
        return None, analytical_role

    entry = validate_dataset_for_role(
        acc,
        analytical_role=analytical_role,
        manifest=manifest,
    )
    if entry["disease_annotation"] != disease:
        raise ValueError(
            f"Dataset '{acc}' is annotated for disease '{entry['disease_annotation']}', "
            f"not '{disease}'."
        )
    return entry, analytical_role


def build_disease_gene_panel(
    disease: str,
    genes: Sequence[str] | None = None,
    config_dir: Path | str | None = None,
) -> list[dict[str, Any]]:
    """
    Build the disease-specific gene panel separating CAR-T surface targets from
    intracellular, signaling, plasticity, and diagnostic biology markers.
    """
    disease_panel, _ = validate_approved_disease(disease, config_dir=config_dir)
    target_panels = load_target_panels(config_dir=config_dir)

    primary_entries = target_panels["primary_reference_targets"]
    alt_entries = target_panels["alternative_surface_candidates"]
    non_target_entries = target_panels["non_target_markers"]

    primary_syms = list(disease_panel["primary_reference_targets"])
    alt_syms = list(disease_panel["disease_relevant_candidates"])
    excluded_syms = set(disease_panel.get("excluded_candidates", []))

    biology_pairs = _DISEASE_BIOLOGY_MARKERS[disease]
    biology_map = dict(biology_pairs)

    def _classify(symbol: str) -> dict[str, Any]:
        if symbol in primary_syms and symbol in primary_entries:
            return {
                "gene_symbol": symbol,
                "target_tier": "primary_reference",
                "marker_subgroup": "primary_surface_reference",
                "is_cart_surface_target": True,
                "safety_flag": primary_entries[symbol].get("safety_flag", ""),
            }
        if symbol in alt_syms and symbol in alt_entries and symbol not in excluded_syms:
            return {
                "gene_symbol": symbol,
                "target_tier": "alternative_surface_candidate",
                "marker_subgroup": "alternative_surface_candidate",
                "is_cart_surface_target": True,
                "safety_flag": alt_entries[symbol].get("safety_flag", ""),
            }
        if symbol in biology_map:
            return {
                "gene_symbol": symbol,
                "target_tier": "intracellular_or_diagnostic",
                "marker_subgroup": biology_map[symbol],
                "is_cart_surface_target": False,
                "safety_flag": "",
            }
        if symbol in non_target_entries:
            return {
                "gene_symbol": symbol,
                "target_tier": "intracellular_or_diagnostic",
                "marker_subgroup": non_target_entries[symbol].get(
                    "marker_category", "non_target_marker"
                ),
                "is_cart_surface_target": False,
                "safety_flag": "",
            }
        if symbol in excluded_syms or symbol in alt_entries:
            restriction = alt_entries.get(symbol, {}).get("disease_restriction", "")
            return {
                "gene_symbol": symbol,
                "target_tier": "intracellular_or_diagnostic",
                "marker_subgroup": (
                    f"restricted_outside_{disease}"
                    if restriction
                    else "excluded_surface_candidate"
                ),
                "is_cart_surface_target": False,
                "safety_flag": alt_entries.get(symbol, {}).get("safety_flag", ""),
            }
        return {
            "gene_symbol": symbol,
            "target_tier": "intracellular_or_diagnostic",
            "marker_subgroup": "custom_biology_marker",
            "is_cart_surface_target": False,
            "safety_flag": "",
        }

    if genes is not None:
        ordered: list[str] = []
        seen: set[str] = set()
        for gene in genes:
            cleaned = str(gene).strip()
            if not cleaned:
                raise ValueError("Gene panel cannot contain empty gene symbols.")
            if cleaned not in seen:
                ordered.append(cleaned)
                seen.add(cleaned)
        if not ordered:
            raise ValueError("Requested gene list is empty.")
        return [_classify(sym) for sym in ordered]

    default_order = primary_syms + alt_syms + [sym for sym, _ in biology_pairs]
    deduped: list[str] = []
    seen_default: set[str] = set()
    for sym in default_order:
        if sym not in seen_default:
            deduped.append(sym)
            seen_default.add(sym)
    return [_classify(sym) for sym in deduped]


def benjamini_hochberg_fdr(p_values: Sequence[float]) -> np.ndarray:
    """Compute Benjamini-Hochberg FDR adjusted p-values while preserving NaN entries."""
    arr = np.asarray(p_values, dtype=float)
    adjusted = np.full(arr.shape, np.nan, dtype=float)
    valid_mask = np.isfinite(arr)
    m = int(valid_mask.sum())
    if m == 0:
        return adjusted

    valid_p = arr[valid_mask]
    order = np.argsort(valid_p)
    sorted_p = valid_p[order]
    ranks = np.arange(1, m + 1, dtype=float)

    raw_adj = sorted_p * (m / ranks)
    monotone_adj = np.minimum.accumulate(raw_adj[::-1])[::-1]
    monotone_adj = np.clip(monotone_adj, 0.0, 1.0)

    unsorted_adj = np.empty(m, dtype=float)
    unsorted_adj[order] = monotone_adj
    adjusted[valid_mask] = unsorted_adj
    return adjusted


def compute_group_differential_stats(
    donor_metrics_df: pd.DataFrame,
    group_col: str,
    group_a: str,
    group_b: str,
    disease: str,
    disease_category: str,
    dataset_accession: str,
    platform_type: str,
    test_method: str = "welch_t",
) -> pd.DataFrame:
    """
    Compare donor-level RNA summaries between group_a and group_b with Benjamini-Hochberg FDR.
    Never treats single cells from the same donor as independent replicates.
    """
    if test_method not in {"welch_t", "mann_whitney"}:
        raise ValueError(f"Unsupported test_method '{test_method}'; expected 'welch_t' or 'mann_whitney'.")

    sub = donor_metrics_df[
        (donor_metrics_df[group_col].isin([group_a, group_b]))
        & (donor_metrics_df["gene_presence_status"] == "measured")
    ].copy()
    if sub.empty:
        return pd.DataFrame()

    # Collapse per donor within each comparison group if a donor spans multiple sub-strata
    per_donor = (
        sub.groupby(
            ["gene_symbol", "target_tier", "is_cart_surface_target", group_col, "donor_id"],
            as_index=False,
        )["rna_mean_expression"]
        .mean()
    )

    rows: list[dict[str, Any]] = []
    for (gene, target_tier, is_surface), gene_df in per_donor.groupby(
        ["gene_symbol", "target_tier", "is_cart_surface_target"], sort=False
    ):
        vals_a = (
            gene_df[gene_df[group_col] == group_a]["rna_mean_expression"]
            .dropna()
            .to_numpy(dtype=float)
        )
        vals_b = (
            gene_df[gene_df[group_col] == group_b]["rna_mean_expression"]
            .dropna()
            .to_numpy(dtype=float)
        )
        if len(vals_a) < 2 or len(vals_b) < 2:
            continue

        mean_a = float(np.mean(vals_a))
        mean_b = float(np.mean(vals_b))
        median_a = float(np.median(vals_a))
        median_b = float(np.median(vals_b))
        diff_mean = mean_a - mean_b
        log2_fc = float(np.log2((max(mean_a, 0.0) + 1e-6) / (max(mean_b, 0.0) + 1e-6)))

        if np.allclose(vals_a, vals_a[0]) and np.allclose(vals_b, vals_b[0]):
            p_val = 1.0 if np.isclose(vals_a[0], vals_b[0]) else 0.0
        elif test_method == "welch_t":
            _, p_val = stats.ttest_ind(vals_a, vals_b, equal_var=False)
            p_val = float(p_val)
        else:
            _, p_val = stats.mannwhitneyu(vals_a, vals_b, alternative="two-sided")
            p_val = float(p_val)

        rows.append(
            {
                "disease": disease,
                "disease_category": disease_category,
                "dataset_accession": dataset_accession,
                "platform_type": platform_type,
                "comparison_column": group_col,
                "group_a": group_a,
                "group_b": group_b,
                "gene_symbol": gene,
                "target_tier": target_tier,
                "is_cart_surface_target": bool(is_surface),
                "n_donors_a": int(len(vals_a)),
                "n_donors_b": int(len(vals_b)),
                "mean_a": mean_a,
                "mean_b": mean_b,
                "median_a": median_a,
                "median_b": median_b,
                "diff_mean": diff_mean,
                "log2_fold_change": log2_fc,
                "test_method": test_method,
                "p_value": p_val,
            }
        )

    diff_df = pd.DataFrame(rows)
    if diff_df.empty:
        return diff_df
    diff_df["fdr_bh"] = benjamini_hochberg_fdr(diff_df["p_value"].to_numpy(dtype=float))
    return diff_df.sort_values(["fdr_bh", "p_value", "gene_symbol"], kind="mergesort").reset_index(drop=True)


def _check_single_cohort_integrity(
    meta: pd.DataFrame,
    cohort_col: str | None = "cohort_id",
    platform_col: str | None = "platform",
) -> None:
    """Reject inputs that mix distinct cohorts or platforms in a single analysis call."""
    for col_name in (cohort_col, platform_col):
        if col_name and col_name in meta.columns:
            unique_vals = meta[col_name].dropna().astype(str).str.strip()
            unique_vals = unique_vals[unique_vals != ""].unique().tolist()
            if len(unique_vals) > 1:
                raise ValueError(
                    f"Refusing to pool distinct '{col_name}' values ({unique_vals}) in one cohort analysis. "
                    "Analyze each cohort separately and combine via combine_cohort_summaries()."
                )


def _quantify_cohort_strata(
    *,
    disease: str,
    disease_category: str,
    dataset_accession: str,
    analytical_role: str,
    platform_type: str,
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    donor_col: str = "donor_id",
    subtype_series_name: str = "_subtype",
    treatment_series_name: str = "_treatment_status",
    condition_series_name: str = "_condition",
    gene_panel: list[dict[str, Any]],
    expr_threshold: float = 0.0,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute donor-aware, stratum-stratified metrics for a single cohort."""
    if platform_type not in {"scrna_seq", "bulk"}:
        raise ValueError(
            f"Invalid platform_type '{platform_type}'; expected 'scrna_seq' or 'bulk'."
        )

    expr_df, meta_raw, _ = normalize_input_data(
        adata=adata,
        h5ad_path=h5ad_path,
        expression_df=expression_df,
        metadata_df=metadata_df,
        layer=layer,
        genes=[g["gene_symbol"] for g in gene_panel],
    )
    _check_single_cohort_integrity(meta_raw)

    if donor_col not in meta_raw.columns:
        raise ValueError(
            f"Required donor/sample column '{donor_col}' missing from metadata. "
            f"Available columns: {list(meta_raw.columns)}."
        )
    donor_vals = meta_raw[donor_col]
    missing_donors = donor_vals.isna() | (donor_vals.astype(str).str.strip() == "")
    if missing_donors.any():
        raise ValueError(
            f"Column '{donor_col}' contains {int(missing_donors.sum())} missing or empty values."
        )

    meta = meta_raw.copy()
    meta[donor_col] = meta[donor_col].astype(str).str.strip()

    donor_rows: list[dict[str, Any]] = []
    stratum_cols = [subtype_series_name, treatment_series_name, condition_series_name, donor_col]

    for keys, grp_meta in meta.groupby(stratum_cols, sort=False):
        subtype_val, treat_val, cond_val, donor_id = keys
        obs_ids = grp_meta.index
        n_obs = int(len(obs_ids))

        stratum_parts = [p for p in (subtype_val, treat_val, cond_val) if p and p != "unspecified"]
        stratum_label = " | ".join(stratum_parts) if stratum_parts else "all_samples"

        for gene_meta in gene_panel:
            gene = gene_meta["gene_symbol"]
            if gene in expr_df.columns:
                vals = pd.to_numeric(expr_df.loc[obs_ids, gene], errors="coerce").to_numpy(dtype=float)
                if np.isnan(vals).any():
                    raise ValueError(
                        f"[{disease} | {dataset_accession}] Gene '{gene}' contains NaN values "
                        f"in donor '{donor_id}' ({stratum_label})."
                    )
                gene_status = "measured"
                rna_mean = float(np.mean(vals))
                rna_pct = float(np.mean(vals > expr_threshold) * 100.0) if platform_type == "scrna_seq" else np.nan
            else:
                gene_status = "not_measured"
                rna_mean = np.nan
                rna_pct = np.nan

            donor_rows.append(
                {
                    "disease": disease,
                    "disease_category": disease_category,
                    "dataset_accession": dataset_accession,
                    "platform_type": platform_type,
                    "analytical_role": analytical_role,
                    "subtype": subtype_val,
                    "treatment_status": treat_val,
                    "condition": cond_val,
                    "stratum_label": stratum_label,
                    "donor_id": donor_id,
                    "gene_symbol": gene,
                    "target_tier": gene_meta["target_tier"],
                    "marker_subgroup": gene_meta["marker_subgroup"],
                    "is_cart_surface_target": gene_meta["is_cart_surface_target"],
                    "safety_flag": gene_meta["safety_flag"],
                    "gene_presence_status": gene_status,
                    "cell_count": n_obs if platform_type == "scrna_seq" else 0,
                    "sample_count": n_obs if platform_type == "bulk" else 1,
                    "rna_mean_expression": rna_mean,
                    "rna_pct_expressing": rna_pct,
                }
            )

    donor_metrics_df = pd.DataFrame(donor_rows)
    donor_metrics_df = donor_metrics_df.sort_values(
        ["disease", "dataset_accession", "stratum_label", "donor_id", "gene_symbol"],
        kind="mergesort",
    ).reset_index(drop=True)

    summary_rows: list[dict[str, Any]] = []
    group_cols = [
        "disease",
        "disease_category",
        "dataset_accession",
        "platform_type",
        "analytical_role",
        "subtype",
        "treatment_status",
        "condition",
        "stratum_label",
        "gene_symbol",
        "target_tier",
        "marker_subgroup",
        "is_cart_surface_target",
        "safety_flag",
        "gene_presence_status",
    ]
    for keys, grp in donor_metrics_df.groupby(group_cols, sort=False):
        (
            dis,
            dis_cat,
            acc,
            plat,
            role,
            subt,
            treat,
            cond,
            stratum,
            gene,
            tier,
            subgroup,
            is_surf,
            safety,
            gene_status,
        ) = keys

        if gene_status == "measured":
            mean_expr = float(grp["rna_mean_expression"].mean())
            median_expr = float(grp["rna_mean_expression"].median())
            if plat == "scrna_seq":
                mean_pct = float(grp["rna_pct_expressing"].mean())
                median_pct = float(grp["rna_pct_expressing"].median())
            else:
                mean_pct = np.nan
                median_pct = np.nan
        else:
            mean_expr = np.nan
            median_expr = np.nan
            mean_pct = np.nan
            median_pct = np.nan

        summary_rows.append(
            {
                "disease": dis,
                "disease_category": dis_cat,
                "dataset_accession": acc,
                "platform_type": plat,
                "analytical_role": role,
                "subtype": subt,
                "treatment_status": treat,
                "condition": cond,
                "stratum_label": stratum,
                "gene_symbol": gene,
                "target_tier": tier,
                "marker_subgroup": subgroup,
                "is_cart_surface_target": bool(is_surf),
                "safety_flag": safety,
                "gene_presence_status": gene_status,
                "donor_count": int(grp["donor_id"].nunique()),
                "cell_count": int(grp["cell_count"].sum()),
                "rna_mean_expression": mean_expr,
                "rna_median_expression": median_expr,
                "rna_pct_expressing": mean_pct,
                "rna_median_pct_expressing": median_pct,
            }
        )

    summary_df = pd.DataFrame(summary_rows)
    summary_df = summary_df.sort_values(
        ["disease", "dataset_accession", "stratum_label", "target_tier", "gene_symbol"],
        kind="mergesort",
    ).reset_index(drop=True)
    return summary_df, donor_metrics_df


def _inject_stratum_columns(
    metadata_df: pd.DataFrame | None,
    adata: Any,
    subtype_vals: pd.Series,
    treatment_vals: pd.Series,
    condition_vals: pd.Series,
) -> tuple[Any, pd.DataFrame | None]:
    if adata is not None:
        adata_copy = adata.copy()
        adata_copy.obs["_subtype"] = subtype_vals.values
        adata_copy.obs["_treatment_status"] = treatment_vals.values
        adata_copy.obs["_condition"] = condition_vals.values
        return adata_copy, None
    meta_copy = metadata_df.copy()
    meta_copy["_subtype"] = subtype_vals.values
    meta_copy["_treatment_status"] = treatment_vals.values
    meta_copy["_condition"] = condition_vals.values
    return None, meta_copy


def _get_obs_metadata(
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    metadata_df: pd.DataFrame | None = None,
    expression_df: pd.DataFrame | None = None,
    layer: str | None = None,
    genes: Sequence[str] | None = None,
) -> tuple[Any, pd.DataFrame, pd.DataFrame | None]:
    if h5ad_path is not None:
        expr_df, meta_df, _ = normalize_input_data(
            h5ad_path=h5ad_path, layer=layer, genes=genes
        )
        return None, meta_df, expr_df
    if adata is not None:
        return adata, adata.obs.copy(), None
    if expression_df is None or metadata_df is None:
        raise ValueError("Provide 'adata', 'h5ad_path', or both 'expression_df' and 'metadata_df'.")
    return None, metadata_df.copy(), expression_df


def analyze_lbcl(
    *,
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    dataset_accession: str = "UNSPECIFIED_LBCL",
    platform_type: str = "scrna_seq",
    donor_col: str = "donor_id",
    subtype_col: str = "subtype",
    treatment_col: str = "treatment_status",
    condition_col: str | None = None,
    genes: Sequence[str] | None = None,
    expr_threshold: float = 0.0,
    test_method: str = "welch_t",
    config_dir: Path | str | None = None,
    manifest_path: Path | str | None = None,
    require_manifest: bool = False,
) -> dict[str, Any]:
    """
    Module A: Analyze Large B-Cell Lymphoma (LBCL) preserving GCB/ABC/unclassified subtypes
    and pre- vs. post-treatment strata.
    """
    disease = "LBCL"
    _, disease_category = validate_approved_disease(disease, config_dir=config_dir)
    _, analytical_role = validate_cohort_dataset(
        dataset_accession,
        disease=disease,
        tme_only=False,
        manifest_path=manifest_path,
        require_manifest=require_manifest,
    )
    gene_panel = build_disease_gene_panel(disease, genes=genes, config_dir=config_dir)

    adata_obj, obs_df, expr_resolved = _get_obs_metadata(
        adata=adata,
        h5ad_path=h5ad_path,
        metadata_df=metadata_df,
        expression_df=expression_df,
        layer=layer,
        genes=[g["gene_symbol"] for g in gene_panel],
    )
    if subtype_col not in obs_df.columns:
        raise ValueError(
            f"LBCL analysis requires explicit subtype column '{subtype_col}' "
            "(e.g., GCB, ABC, unclassified) and never treats LBCL as homogeneous."
        )

    subtype_series = (
        obs_df[subtype_col].astype("object").fillna("unclassified").astype(str).str.strip()
    )
    subtype_series = subtype_series.replace("", "unclassified")

    if treatment_col in obs_df.columns:
        treatment_series = (
            obs_df[treatment_col].astype("object").fillna("unspecified").astype(str).str.strip()
        )
        treatment_series = treatment_series.replace("", "unspecified")
    else:
        treatment_series = pd.Series("unspecified", index=obs_df.index)

    if condition_col and condition_col in obs_df.columns:
        condition_series = (
            obs_df[condition_col].astype("object").fillna("malignant").astype(str).str.strip()
        )
    else:
        condition_series = pd.Series("malignant", index=obs_df.index)

    adata_mod, meta_mod = _inject_stratum_columns(
        obs_df, adata_obj, subtype_series, treatment_series, condition_series
    )

    summary_df, donor_metrics_df = _quantify_cohort_strata(
        disease=disease,
        disease_category=disease_category,
        dataset_accession=dataset_accession,
        analytical_role=analytical_role,
        platform_type=platform_type,
        adata=adata_mod,
        expression_df=expr_resolved if adata_mod is None else None,
        metadata_df=meta_mod,
        layer=layer if adata_mod is not None else None,
        donor_col=donor_col,
        gene_panel=gene_panel,
        expr_threshold=expr_threshold,
    )

    diff_df = pd.DataFrame()
    subtypes_present = set(donor_metrics_df["subtype"].unique())
    if {"GCB", "ABC"}.issubset(subtypes_present):
        diff_df = compute_group_differential_stats(
            donor_metrics_df,
            group_col="subtype",
            group_a="GCB",
            group_b="ABC",
            disease=disease,
            disease_category=disease_category,
            dataset_accession=dataset_accession,
            platform_type=platform_type,
            test_method=test_method,
        )

    return {
        "disease": disease,
        "disease_category": disease_category,
        "dataset_accession": dataset_accession,
        "platform_type": platform_type,
        "analytical_role": analytical_role,
        "summary_df": summary_df,
        "donor_metrics_df": donor_metrics_df,
        "differential_df": diff_df,
        "subtypes_observed": sorted(subtypes_present),
        "lineage_plasticity_df": pd.DataFrame(),
    }


def analyze_mcl(
    *,
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    dataset_accession: str = "UNSPECIFIED_MCL",
    platform_type: str = "scrna_seq",
    donor_col: str = "donor_id",
    subtype_col: str | None = "subtype",
    treatment_col: str | None = "treatment_status",
    condition_col: str = "condition",
    malignant_label: str = "malignant",
    control_label: str = "normal_b_cell",
    tme_only: bool = False,
    genes: Sequence[str] | None = None,
    expr_threshold: float = 0.0,
    test_method: str = "welch_t",
    config_dir: Path | str | None = None,
    manifest_path: Path | str | None = None,
    require_manifest: bool = False,
) -> dict[str, Any]:
    """
    Module B: Analyze Mantle Cell Lymphoma (MCL), separating CAR-T surface targets
    from intracellular/diagnostic markers (CCND1, SOX11, CD5) and blocking CD19-depleted
    datasets such as GSE184031 unless tme_only=True.
    """
    disease = "MCL"
    _, disease_category = validate_approved_disease(disease, config_dir=config_dir)
    _, analytical_role = validate_cohort_dataset(
        dataset_accession,
        disease=disease,
        tme_only=tme_only,
        manifest_path=manifest_path,
        require_manifest=require_manifest,
    )
    gene_panel = build_disease_gene_panel(disease, genes=genes, config_dir=config_dir)

    adata_obj, obs_df, expr_resolved = _get_obs_metadata(
        adata=adata,
        h5ad_path=h5ad_path,
        metadata_df=metadata_df,
        expression_df=expression_df,
        layer=layer,
        genes=[g["gene_symbol"] for g in gene_panel],
    )

    if subtype_col and subtype_col in obs_df.columns:
        subtype_series = (
            obs_df[subtype_col].astype("object").fillna("unspecified").astype(str).str.strip()
        )
        subtype_series = subtype_series.replace("", "unspecified")
    else:
        subtype_series = pd.Series("unspecified", index=obs_df.index)

    if treatment_col and treatment_col in obs_df.columns:
        treatment_series = (
            obs_df[treatment_col].astype("object").fillna("unspecified").astype(str).str.strip()
        )
        treatment_series = treatment_series.replace("", "unspecified")
    else:
        treatment_series = pd.Series("unspecified", index=obs_df.index)

    if condition_col in obs_df.columns:
        condition_series = (
            obs_df[condition_col].astype("object").fillna(malignant_label).astype(str).str.strip()
        )
    else:
        condition_series = pd.Series(malignant_label, index=obs_df.index)

    adata_mod, meta_mod = _inject_stratum_columns(
        obs_df, adata_obj, subtype_series, treatment_series, condition_series
    )

    summary_df, donor_metrics_df = _quantify_cohort_strata(
        disease=disease,
        disease_category=disease_category,
        dataset_accession=dataset_accession,
        analytical_role=analytical_role,
        platform_type=platform_type,
        adata=adata_mod,
        expression_df=expr_resolved if adata_mod is None else None,
        metadata_df=meta_mod,
        layer=layer if adata_mod is not None else None,
        donor_col=donor_col,
        gene_panel=gene_panel,
        expr_threshold=expr_threshold,
    )

    diff_df = pd.DataFrame()
    conds_present = set(donor_metrics_df["condition"].unique())
    if {malignant_label, control_label}.issubset(conds_present):
        diff_df = compute_group_differential_stats(
            donor_metrics_df,
            group_col="condition",
            group_a=malignant_label,
            group_b=control_label,
            disease=disease,
            disease_category=disease_category,
            dataset_accession=dataset_accession,
            platform_type=platform_type,
            test_method=test_method,
        )

    return {
        "disease": disease,
        "disease_category": disease_category,
        "dataset_accession": dataset_accession,
        "platform_type": platform_type,
        "analytical_role": analytical_role,
        "summary_df": summary_df,
        "donor_metrics_df": donor_metrics_df,
        "differential_df": diff_df,
        "subtypes_observed": sorted(donor_metrics_df["subtype"].unique().tolist()),
        "lineage_plasticity_df": pd.DataFrame(),
    }


def _normalize_ball_treatment_status(raw_val: Any) -> str:
    if pd.isna(raw_val) or not str(raw_val).strip():
        raise ValueError("R/R B-ALL requires explicit sample-level treatment_status annotations.")
    cleaned = str(raw_val).strip().lower().replace(" ", "_").replace("-", "_")
    return _BALL_TREATMENT_SYNONYMS.get(cleaned, cleaned)


def _compute_ball_lineage_plasticity_summary(
    donor_metrics_df: pd.DataFrame,
    disease_category: str,
    dataset_accession: str,
) -> pd.DataFrame:
    tracked_genes = ["CD19", "CD22", "MS4A1", "CD24", "PAX5", "EBF1", "CD34", "DNTT", "MME", "VPREB1", "IGLL1"]
    sub = donor_metrics_df[
        (donor_metrics_df["gene_symbol"].isin(tracked_genes))
        & (donor_metrics_df["treatment_status"].isin(["pre_treatment", "relapse"]))
    ]
    if sub.empty:
        return pd.DataFrame()

    per_donor = (
        sub.groupby(["treatment_status", "gene_symbol", "donor_id"], as_index=False)["rna_mean_expression"]
        .mean()
    )
    piv = per_donor.groupby(["gene_symbol", "treatment_status"])["rna_mean_expression"].mean().unstack()
    if "pre_treatment" not in piv.columns or "relapse" not in piv.columns:
        return pd.DataFrame()

    rows = []
    for gene in tracked_genes:
        if gene not in piv.index:
            continue
        pre_val = float(piv.loc[gene, "pre_treatment"]) if pd.notna(piv.loc[gene, "pre_treatment"]) else np.nan
        rel_val = float(piv.loc[gene, "relapse"]) if pd.notna(piv.loc[gene, "relapse"]) else np.nan
        delta = (rel_val - pre_val) if (np.isfinite(pre_val) and np.isfinite(rel_val)) else np.nan
        rows.append(
            {
                "disease": "R/R B-ALL",
                "disease_category": disease_category,
                "dataset_accession": dataset_accession,
                "gene_symbol": gene,
                "pre_treatment_donor_mean": pre_val,
                "relapse_donor_mean": rel_val,
                "relapse_minus_pre_treatment": delta,
            }
        )

    df_out = pd.DataFrame(rows)
    if df_out.empty:
        return df_out

    delta_map = dict(zip(df_out["gene_symbol"], df_out["relapse_minus_pre_treatment"]))
    coordinated_loss = all(
        np.isfinite(delta_map.get(g, np.nan)) and delta_map[g] < 0.0
        for g in ("CD19", "PAX5", "EBF1")
    )
    df_out["coordinated_cd19_pax5_ebf1_downregulation"] = bool(coordinated_loss)
    return df_out


def analyze_rr_ball(
    *,
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    dataset_accession: str = "UNSPECIFIED_RR_BALL",
    platform_type: str = "scrna_seq",
    donor_col: str = "donor_id",
    subtype_col: str | None = "subtype",
    treatment_col: str = "treatment_status",
    condition_col: str | None = "condition",
    genes: Sequence[str] | None = None,
    expr_threshold: float = 0.0,
    test_method: str = "welch_t",
    config_dir: Path | str | None = None,
    manifest_path: Path | str | None = None,
    require_manifest: bool = False,
) -> dict[str, Any]:
    """
    Module C: Analyze Relapsed/Refractory B-Cell Precursor Acute Lymphoblastic Leukemia (R/R B-ALL),
    strictly stratified by diagnosis/pre_treatment vs. relapse vs. healthy_control and never labeled lymphoma.
    """
    disease = "R/R B-ALL"
    _, disease_category = validate_approved_disease(disease, config_dir=config_dir)
    _, analytical_role = validate_cohort_dataset(
        dataset_accession,
        disease=disease,
        tme_only=False,
        manifest_path=manifest_path,
        require_manifest=require_manifest,
    )
    gene_panel = build_disease_gene_panel(disease, genes=genes, config_dir=config_dir)

    adata_obj, obs_df, expr_resolved = _get_obs_metadata(
        adata=adata,
        h5ad_path=h5ad_path,
        metadata_df=metadata_df,
        expression_df=expression_df,
        layer=layer,
        genes=[g["gene_symbol"] for g in gene_panel],
    )
    if treatment_col not in obs_df.columns:
        raise ValueError(
            f"R/R B-ALL analysis requires explicit treatment timepoint column '{treatment_col}' "
            "(e.g., pre_treatment/diagnosis, relapse, healthy_control)."
        )

    treatment_series = obs_df[treatment_col].map(_normalize_ball_treatment_status)

    if subtype_col and subtype_col in obs_df.columns:
        subtype_series = (
            obs_df[subtype_col].astype("object").fillna("precursor_b_all").astype(str).str.strip()
        )
        subtype_series = subtype_series.replace("", "precursor_b_all")
    else:
        subtype_series = pd.Series("precursor_b_all", index=obs_df.index)

    if condition_col and condition_col in obs_df.columns:
        condition_series = (
            obs_df[condition_col].astype("object").fillna("leukemia").astype(str).str.strip()
        )
    else:
        condition_series = pd.Series("leukemia", index=obs_df.index)

    adata_mod, meta_mod = _inject_stratum_columns(
        obs_df, adata_obj, subtype_series, treatment_series, condition_series
    )

    summary_df, donor_metrics_df = _quantify_cohort_strata(
        disease=disease,
        disease_category=disease_category,
        dataset_accession=dataset_accession,
        analytical_role=analytical_role,
        platform_type=platform_type,
        adata=adata_mod,
        expression_df=expr_resolved if adata_mod is None else None,
        metadata_df=meta_mod,
        layer=layer if adata_mod is not None else None,
        donor_col=donor_col,
        gene_panel=gene_panel,
        expr_threshold=expr_threshold,
    )

    diff_df = pd.DataFrame()
    treats_present = set(donor_metrics_df["treatment_status"].unique())
    if {"relapse", "pre_treatment"}.issubset(treats_present):
        diff_df = compute_group_differential_stats(
            donor_metrics_df,
            group_col="treatment_status",
            group_a="relapse",
            group_b="pre_treatment",
            disease=disease,
            disease_category=disease_category,
            dataset_accession=dataset_accession,
            platform_type=platform_type,
            test_method=test_method,
        )

    plasticity_df = _compute_ball_lineage_plasticity_summary(
        donor_metrics_df,
        disease_category=disease_category,
        dataset_accession=dataset_accession,
    )

    return {
        "disease": disease,
        "disease_category": disease_category,
        "dataset_accession": dataset_accession,
        "platform_type": platform_type,
        "analytical_role": analytical_role,
        "summary_df": summary_df,
        "donor_metrics_df": donor_metrics_df,
        "differential_df": diff_df,
        "subtypes_observed": sorted(donor_metrics_df["subtype"].unique().tolist()),
        "lineage_plasticity_df": plasticity_df,
    }


def run_disease_analysis(disease: str, **kwargs: Any) -> dict[str, Any]:
    """Dispatch strictly to LBCL, MCL, or R/R B-ALL analyzer; fail fast for any other disease."""
    validate_approved_disease(disease, config_dir=kwargs.get("config_dir"))
    if disease == "LBCL":
        return analyze_lbcl(**kwargs)
    if disease == "MCL":
        return analyze_mcl(**kwargs)
    return analyze_rr_ball(**kwargs)


def combine_cohort_summaries(results_list: Sequence[dict[str, Any]]) -> dict[str, Any]:
    """
    Combine outputs from multiple disease/cohort runs strictly as stratified summaries
    (preserving dataset_accession and platform_type; never pooling across cohorts).
    """
    if not results_list:
        raise ValueError("results_list must contain at least one cohort analysis result.")

    summary_dfs = [r["summary_df"] for r in results_list if not r["summary_df"].empty]
    donor_dfs = [r["donor_metrics_df"] for r in results_list if not r["donor_metrics_df"].empty]
    diff_dfs = [r["differential_df"] for r in results_list if not r["differential_df"].empty]
    plast_dfs = [r["lineage_plasticity_df"] for r in results_list if not r["lineage_plasticity_df"].empty]

    return {
        "summary_df": pd.concat(summary_dfs, ignore_index=True) if summary_dfs else pd.DataFrame(),
        "donor_metrics_df": pd.concat(donor_dfs, ignore_index=True) if donor_dfs else pd.DataFrame(),
        "differential_df": pd.concat(diff_dfs, ignore_index=True) if diff_dfs else pd.DataFrame(),
        "lineage_plasticity_df": pd.concat(plast_dfs, ignore_index=True) if plast_dfs else pd.DataFrame(),
        "datasets": [r["dataset_accession"] for r in results_list],
        "diseases": sorted({r["disease"] for r in results_list}),
        "platform_types": sorted({r["platform_type"] for r in results_list}),
    }


def save_disease_analysis_outputs(
    results: dict[str, Any] | Sequence[dict[str, Any]],
    output_tables_dir: Path | str = DEFAULT_TABLES_DIR,
    provenance_path: Path | str | None = None,
    input_files: Sequence[Path | str] | None = None,
    generate_figure: bool = False,
    figure_path: Path | str | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Write stratified disease CSV tables, provenance JSON, and optional Figure 5 PNG."""
    if isinstance(results, dict):
        combined = combine_cohort_summaries([results])
    else:
        combined = combine_cohort_summaries(results)

    tables_dir = Path(output_tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    summary_path = tables_dir / DEFAULT_SUMMARY_FILENAME
    donor_path = tables_dir / DEFAULT_DONOR_METRICS_FILENAME
    diff_path = tables_dir / DEFAULT_DIFF_STATS_FILENAME
    prov_out = Path(provenance_path) if provenance_path is not None else tables_dir / DEFAULT_PROVENANCE_FILENAME

    combined["summary_df"].to_csv(summary_path, index=False)
    combined["donor_metrics_df"].to_csv(donor_path, index=False)
    written_diff_path: Path | None = None
    if not combined["differential_df"].empty:
        combined["differential_df"].to_csv(diff_path, index=False)
        written_diff_path = diff_path

    cfg_dir = Path(config_dir) if config_dir is not None else DEFAULT_CONFIG_DIR
    prov_record = record_analysis_provenance(
        analysis_name="disease_biology_target_analysis",
        output_path=prov_out,
        input_files=list(input_files or []),
        config_files=[
            cfg_dir / "target_panels.yaml",
            cfg_dir / "disease_panels.yaml",
            cfg_dir / "dataset_manifest.yaml",
        ],
        parameters={
            "diseases": combined["diseases"],
            "platform_types": combined["platform_types"],
            "cross_cohort_pooling": False,
        },
        datasets=combined["datasets"],
        extra_metadata={
            "summary_csv": str(summary_path),
            "donor_metrics_csv": str(donor_path),
            "differential_stats_csv": str(written_diff_path) if written_diff_path else None,
        },
    )

    rendered_figure_path: Path | None = None
    if generate_figure:
        from src.visualize import plot_disease_target_profiles

        fig_out = (
            Path(figure_path)
            if figure_path is not None
            else DEFAULT_FIGURES_DIR / DEFAULT_DISEASE_FIGURE_FILENAME
        )
        rendered_figure_path = plot_disease_target_profiles(
            combined["summary_df"],
            output_path=fig_out,
        )

    return {
        **combined,
        "summary_path": summary_path,
        "donor_metrics_path": donor_path,
        "differential_path": written_diff_path,
        "provenance_path": prov_out,
        "provenance_record": prov_record,
        "figure_path": rendered_figure_path,
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments for Phase 3 disease biology analysis."""
    parser = argparse.ArgumentParser(
        description="Run stratified disease biology target profiling for LBCL, MCL, or R/R B-ALL."
    )
    parser.add_argument(
        "--disease",
        required=True,
        choices=["LBCL", "MCL", "R/R B-ALL"],
        help="Approved disease entity (LBCL, MCL, or R/R B-ALL).",
    )
    parser.add_argument("--h5ad", required=True, help="Path to single-cell .h5ad input file.")
    parser.add_argument(
        "--dataset-accession",
        required=True,
        help="GEO dataset accession validated against config/dataset_manifest.yaml.",
    )
    parser.add_argument(
        "--platform-type",
        choices=["scrna_seq", "bulk"],
        default="scrna_seq",
        help="Assay platform type (default: scrna_seq).",
    )
    parser.add_argument("--donor-col", default="donor_id", help="Donor/sample ID column.")
    parser.add_argument("--subtype-col", default="subtype", help="Subtype column (required for LBCL).")
    parser.add_argument(
        "--treatment-col",
        default="treatment_status",
        help="Treatment timepoint column (required for R/R B-ALL).",
    )
    parser.add_argument("--condition-col", default="condition", help="Malignant vs. control condition column.")
    parser.add_argument(
        "--tme-only",
        action="store_true",
        help="Explicitly run in microenvironment-only mode (required to inspect CD19-depleted datasets).",
    )
    parser.add_argument(
        "--output-tables-dir",
        default=str(DEFAULT_TABLES_DIR),
        help="Output directory for summary CSVs and provenance JSON.",
    )
    parser.add_argument("--generate-figure", action="store_true", help="Generate Figure 5 PNG.")
    parser.add_argument(
        "--figure-path",
        default=str(DEFAULT_FIGURES_DIR / DEFAULT_DISEASE_FIGURE_FILENAME),
        help="Output PNG path when --generate-figure is set.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    kwargs: dict[str, Any] = {
        "h5ad_path": args.h5ad,
        "dataset_accession": args.dataset_accession,
        "platform_type": args.platform_type,
        "donor_col": args.donor_col,
        "subtype_col": args.subtype_col,
        "treatment_col": args.treatment_col,
        "condition_col": args.condition_col,
        "require_manifest": True,
    }
    if args.disease == "MCL":
        kwargs["tme_only"] = args.tme_only

    res = run_disease_analysis(args.disease, **kwargs)
    saved = save_disease_analysis_outputs(
        res,
        output_tables_dir=args.output_tables_dir,
        input_files=[args.h5ad],
        generate_figure=args.generate_figure,
        figure_path=args.figure_path,
    )
    print(f"[OK] Disease summary saved: {saved['summary_path']}")
    print(f"[OK] Disease donor metrics saved: {saved['donor_metrics_path']}")
    print(f"[OK] Disease provenance saved: {saved['provenance_path']}")
    if saved["figure_path"] is not None:
        print(f"[OK] Disease figure saved: {saved['figure_path']}")


if __name__ == "__main__":
    main()
