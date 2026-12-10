"""Statistically corrected differential, paired pseudobulk, and empirical Bayes engine for CARTAtlas.

Enforces strict Phase 4 methodological standards across the three approved targets
(CD19, MS4A1 [CD20], CD22):
1. Scale-aware contrasts (no zero-clipping of negative log2-ratio values).
2. Smyth (2004) empirical Bayes moderated t-statistics for MCL bulk Agilent log2-ratio data
   with control-tissue sensitivity analyses (normal_lymph_node vs reactive_tonsil).
3. Matched-patient raw-count pseudobulk GLM (~ patient_id + timepoint) via PyDESeq2 for
   R/R B-ALL diagnosis-vs-relapse comparisons, plus explicitly labeled exploratory paired
   analyses when only processed log-expression matrices are available.
4. Explicit undefined_zero_variance handling instead of fabricated p = 0.0 on constant groups.
5. Guard against underpowered inferential tests (e.g., LBCL n_GCB = 1 vs n_ABC = 3).
6. Predefined testing-family Benjamini-Hochberg FDR adjustment strictly within the 3 targets.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Sequence

import anndata as ad
import numpy as np
import pandas as pd
from scipy import optimize, special, stats

from src.panels import (
    APPROVED_TARGET_GENES,
    validate_cart_target_candidate,
)
from src.provenance import PROJECT_ROOT, record_analysis_provenance


TARGET_DISPLAY_NAMES = {
    "CD19": "CD19",
    "MS4A1": "CD20",
    "CD22": "CD22",
}


SUPPORTED_VALUE_SCALES = frozenset(
    {
        "log2_ratio_normalized",
        "log2_normalized",
        "log1p_cpm_normalized",
        "log1p_normalized",
        "raw_counts",
    }
)

VALID_STATISTICS_COLUMNS = [
    "testing_family",
    "disease",
    "disease_category",
    "dataset_accession",
    "platform_type",
    "value_scale",
    "comparison_column",
    "group_a",
    "group_b",
    "gene_symbol",
    "target_name",
    "target_tier",
    "is_cart_surface_target",
    "n_biological_a",
    "n_biological_b",
    "n_biological_total",
    "paired_sample_size",
    "n_donors_a",
    "n_donors_b",
    "group_a_mean",
    "group_b_mean",
    "mean_a",
    "mean_b",
    "median_a",
    "median_b",
    "group_contrast",
    "diff_mean",
    "contrast_scale",
    "log2_fold_change",
    "effect_size",
    "effect_size_metric",
    "ci_95_lower",
    "ci_95_upper",
    "statistic",
    "df_residual",
    "df_prior",
    "df_total",
    "p_value",
    "fdr_bh",
    "statistical_method",
    "test_method",
    "estimation_status",
    "note",
]


def _validate_target_genes(target_genes: Sequence[str] | None) -> tuple[str, ...]:
    genes = tuple(target_genes) if target_genes is not None else APPROVED_TARGET_GENES
    if not genes:
        raise ValueError("target_genes cannot be empty.")
    validated: list[str] = []
    seen: set[str] = set()
    for gene in genes:
        rec = validate_cart_target_candidate(str(gene))
        canonical = str(rec["gene_symbol"])
        if canonical not in seen:
            validated.append(canonical)
            seen.add(canonical)
    return tuple(validated)


def _validate_value_scale(value_scale: str | None) -> str:
    if not value_scale or not str(value_scale).strip():
        raise ValueError(
            "Explicit value_scale is required by Phase 3/4 data contract "
            "(fail-fast: never infer expression scale from numeric values)."
        )
    scale = str(value_scale).strip()
    if scale not in SUPPORTED_VALUE_SCALES:
        raise ValueError(
            f"Unsupported value_scale '{scale}'. Allowed scales: {sorted(SUPPORTED_VALUE_SCALES)}"
        )
    return scale


def _resolve_adata_value_scale(
    adata: ad.AnnData,
    explicit_value_scale: str | None = None,
) -> str:
    """Resolve expression scale strictly from explicit metadata/contract keys (never infer from numerics)."""
    if explicit_value_scale:
        return _validate_value_scale(explicit_value_scale)
    uns = getattr(adata, "uns", {}) or {}
    if uns.get("value_scale"):
        return _validate_value_scale(str(uns["value_scale"]))
    contract = uns.get("data_contract")
    if isinstance(contract, dict) and contract.get("value_scale"):
        return _validate_value_scale(str(contract["value_scale"]))
    val_type = str(uns.get("value_type", "")).strip()
    if val_type == "normalized_log_ratio_microarray_intensity":
        return "log2_ratio_normalized"
    norm_str = str(uns.get("normalization", "")).strip()
    if "log1p" in uns or "log1p" in norm_str:
        return "log1p_cpm_normalized"
    return _validate_value_scale(None)


def benjamini_hochberg_fdr(p_values: Sequence[float] | np.ndarray) -> np.ndarray:
    """Compute Benjamini-Hochberg adjusted p-values while preserving NaN entries."""
    p_arr = np.asarray(p_values, dtype=float)
    fdr = np.full(p_arr.shape, np.nan, dtype=float)
    finite_mask = np.isfinite(p_arr)
    n_valid = int(np.sum(finite_mask))
    if n_valid == 0:
        return fdr

    valid_p = np.clip(p_arr[finite_mask], 0.0, 1.0)
    order = np.argsort(valid_p, kind="mergesort")
    ranked_p = valid_p[order]
    ranks = np.arange(1, n_valid + 1, dtype=float)
    raw_adj = ranked_p * (n_valid / ranks)
    # Enforce monotonicity from largest p-value to smallest
    monotone_adj = np.minimum.accumulate(raw_adj[::-1])[::-1]
    monotone_adj = np.clip(monotone_adj, 0.0, 1.0)

    unpacked = np.empty(n_valid, dtype=float)
    unpacked[order] = monotone_adj
    fdr[finite_mask] = unpacked
    return fdr


def apply_family_bh_fdr(
    df: pd.DataFrame,
    *,
    family_col: str = "testing_family",
    p_col: str = "p_value",
    fdr_col: str = "fdr_bh",
) -> pd.DataFrame:
    """Apply Benjamini-Hochberg FDR within each predefined testing_family (<= 3 targets)."""
    out = df.copy()
    if out.empty:
        out[fdr_col] = pd.Series(dtype=float)
        return out
    if family_col not in out.columns:
        raise ValueError(f"Missing required family column '{family_col}' for BH-FDR adjustment.")
    out[fdr_col] = np.nan
    for family_name, idx in out.groupby(family_col, sort=False).groups.items():
        fam_genes = out.loc[idx, "gene_symbol"].tolist() if "gene_symbol" in out.columns else []
        for g in fam_genes:
            validate_cart_target_candidate(str(g))
        if len(fam_genes) > len(APPROVED_TARGET_GENES):
            raise ValueError(
                f"Testing family '{family_name}' contains {len(fam_genes)} rows (> {len(APPROVED_TARGET_GENES)}); "
                "BH-FDR must be strictly scoped within the 3 approved targets per family."
            )
        adj = benjamini_hochberg_fdr(out.loc[idx, p_col].to_numpy(dtype=float))
        out.loc[idx, fdr_col] = adj
    return out


def compute_scale_aware_contrast(
    mean_a: float,
    mean_b: float,
    value_scale: str,
) -> tuple[float, str, float]:
    """Compute contrast (group_a - group_b) strictly honoring declared value_scale.

    Returns
    -------
    group_contrast : float
        Direct difference mean_a - mean_b on the declared scale (no zero clipping).
    contrast_scale : str
        Scale unit of group_contrast.
    log2_fc_estimate : float
        Log2 fold-change estimate compatible with the scale (exact mean_a - mean_b for log2 scales;
        (mean_a - mean_b) / ln(2) for log1p scales; NaN for unnormalized raw counts without GLM).
    """
    scale = _validate_value_scale(value_scale)
    diff = float(mean_a) - float(mean_b)
    if scale in {"log2_ratio_normalized", "log2_normalized"}:
        return diff, "log2_ratio_difference", diff
    if scale in {"log1p_cpm_normalized", "log1p_normalized"}:
        return diff, "log1p_difference", float(diff / math.log(2.0))
    return diff, "raw_count_difference", float("nan")


def _hedges_g(vals_a: np.ndarray, vals_b: np.ndarray) -> float:
    n_a, n_b = len(vals_a), len(vals_b)
    if n_a < 2 or n_b < 2:
        return float("nan")
    var_a = float(np.var(vals_a, ddof=1))
    var_b = float(np.var(vals_b, ddof=1))
    pooled_denom = n_a + n_b - 2
    if pooled_denom <= 0:
        return float("nan")
    s_pooled = math.sqrt(((n_a - 1) * var_a + (n_b - 1) * var_b) / pooled_denom)
    if s_pooled <= 1e-12:
        return float("nan")
    d = (float(np.mean(vals_a)) - float(np.mean(vals_b))) / s_pooled
    # Small-sample Hedges correction factor J
    correction = 1.0 - (3.0 / (4.0 * (n_a + n_b) - 9.0)) if (n_a + n_b) > 3 else 1.0
    return float(d * correction)


def _welch_df(var_a: float, n_a: int, var_b: float, n_b: int) -> float:
    se_a = var_a / n_a
    se_b = var_b / n_b
    denom = (se_a ** 2) / max(n_a - 1, 1) + (se_b ** 2) / max(n_b - 1, 1)
    if denom <= 1e-18:
        return float(max(n_a + n_b - 2, 1))
    return float(((se_a + se_b) ** 2) / denom)


def _rank_biserial(vals_a: np.ndarray, vals_b: np.ndarray, u_stat_a: float) -> float:
    n_a, n_b = len(vals_a), len(vals_b)
    if n_a == 0 or n_b == 0:
        return float("nan")
    return float((2.0 * u_stat_a) / (n_a * n_b) - 1.0)


def fit_smyth_ebayes_prior(
    s2_array: np.ndarray,
    df_residual: int,
) -> tuple[float, float]:
    """Estimate empirical Bayes prior (d0, s0_squared) per Smyth (2004) / limma::fitFDist.

    Parameters
    ----------
    s2_array : np.ndarray
        Per-gene residual sample variances across all measured features.
    df_residual : int
        Residual degrees of freedom (n_samples - design_rank).

    Returns
    -------
    d0 : float
        Estimated prior degrees of freedom (may be np.inf when residual variance dispersion is <= 0).
    s0_squared : float
        Estimated prior variance scale parameter.
    """
    if df_residual <= 0:
        raise ValueError(f"df_residual must be > 0 for Smyth eBayes prior estimation; got {df_residual}.")
    s2 = np.asarray(s2_array, dtype=float)
    valid = s2[np.isfinite(s2) & (s2 > 1e-12)]
    if len(valid) < 3:
        raise ValueError(
            f"At least 3 finite positive feature variances required for Smyth eBayes prior; got {len(valid)}."
        )

    half_d = 0.5 * float(df_residual)
    z = np.log(valid)
    e = z - float(special.digamma(half_d)) + math.log(half_d)
    emean = float(np.mean(e))
    evar = float(np.var(e, ddof=1)) - float(special.polygamma(1, half_d))

    if evar <= 1e-10:
        return float("inf"), float(math.exp(emean))

    # Solve trigamma(d0 / 2) = evar
    def _obj(half_d0: float) -> float:
        return float(special.polygamma(1, half_d0)) - evar

    low, high = 1e-6, 1e6
    f_low = _obj(low)
    f_high = _obj(high)
    if f_low <= 0:
        d0 = 1e4
    elif f_high >= 0:
        d0 = 2.0 * high
    else:
        half_d0 = float(optimize.brentq(_obj, low, high, xtol=1e-10, maxiter=200))
        d0 = 2.0 * half_d0

    log_s02 = emean + float(special.digamma(0.5 * d0)) - math.log(0.5 * d0)
    s0_squared = float(math.exp(log_s02))
    return float(d0), s0_squared


def run_mcl_microarray_ebayes(
    adata: ad.AnnData,
    *,
    group_col: str = "condition",
    group_a: str = "malignant",
    group_b: str = "normal_b_cell",
    target_genes: Sequence[str] | None = None,
    testing_family: str = "mcl_primary_malignant_vs_normal",
    covariate_col: str | None = None,
    value_scale: str | None = None,
    disease: str = "MCL",
    disease_category: str = "adult_lymphoma",
    dataset_accession: str = "GSE32018",
    platform_type: str = "bulk_microarray",
) -> pd.DataFrame:
    """Fit transcriptome-wide OLS + Smyth (2004) empirical Bayes moderated t-test on log2-ratio microarray data.

    Note: Native R/limma is unavailable in this environment; this implements the exact
    Smyth (2004) closed-form empirical Bayes F-distribution prior (fitFDist / eBayes).
    """
    validated_targets = _validate_target_genes(target_genes)
    value_scale = _resolve_adata_value_scale(adata, value_scale)
    if value_scale not in {"log2_ratio_normalized", "log2_normalized"}:
        raise ValueError(
            f"run_mcl_microarray_ebayes expects log2 normalized microarray data; got '{value_scale}'."
        )
    if group_col not in adata.obs.columns:
        raise KeyError(f"Grouping column '{group_col}' not found in adata.obs.")

    groups = adata.obs[group_col].astype(str)
    mask_ab = groups.isin([group_a, group_b]).to_numpy()
    sub = adata[mask_ab]
    if sub.n_obs < 4:
        raise ValueError(
            f"Insufficient samples ({sub.n_obs}) for empirical Bayes contrast {group_a} vs {group_b}."
        )

    sub_groups = sub.obs[group_col].astype(str).to_numpy()
    idx_a = sub_groups == group_a
    idx_b = sub_groups == group_b
    n_a = int(np.sum(idx_a))
    n_b = int(np.sum(idx_b))
    if n_a < 2 or n_b < 2:
        raise ValueError(
            f"Both groups need >= 2 biological samples for empirical Bayes; got {group_a}={n_a}, {group_b}={n_b}."
        )

    # Design matrix: [intercept, indicator(group == group_a), optional covariate dummies]
    design_cols = [np.ones(sub.n_obs, dtype=float), idx_a.astype(float)]
    if covariate_col is not None:
        if covariate_col not in sub.obs.columns:
            raise KeyError(f"Covariate column '{covariate_col}' missing from adata.obs.")
        cov_dummies = pd.get_dummies(sub.obs[covariate_col].astype(str), drop_first=True, dtype=float)
        for col in cov_dummies.columns:
            arr = cov_dummies[col].to_numpy(dtype=float)
            # Only add if linearly independent of existing columns
            candidate = np.column_stack(design_cols + [arr])
            if np.linalg.matrix_rank(candidate) > np.linalg.matrix_rank(np.column_stack(design_cols)):
                design_cols.append(arr)

    X_design = np.column_stack(design_cols)
    rank_x = int(np.linalg.matrix_rank(X_design))
    df_res = sub.n_obs - rank_x
    if df_res <= 1:
        raise ValueError(f"Residual degrees of freedom ({df_res}) too small for eBayes model.")

    XtX_inv = np.linalg.pinv(X_design.T @ X_design)
    v_contrast = float(XtX_inv[1, 1])

    Y = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X, dtype=float)
    Y = np.asarray(Y, dtype=float)
    # Solve vectorized OLS across all genes (samples x genes)
    beta_hat, _, _, _ = np.linalg.lstsq(X_design, Y, rcond=None)
    residuals = Y - (X_design @ beta_hat)
    s2_all = np.sum(residuals ** 2, axis=0) / float(df_res)

    d0, s0_sq = fit_smyth_ebayes_prior(s2_all, df_res)
    if math.isinf(d0):
        s2_post = np.full_like(s2_all, s0_sq)
        df_total = float("inf")
    else:
        s2_post = (df_res * s2_all + d0 * s0_sq) / (df_res + d0)
        df_total = float(df_res + d0)

    var_names = list(map(str, sub.var_names))
    var_to_idx = {name: i for i, name in enumerate(var_names)}

    rows: list[dict[str, Any]] = []
    for gene in validated_targets:
        if gene not in var_to_idx:
            raise KeyError(f"Approved target gene '{gene}' not found in {dataset_accession} matrix.")
        g_idx = var_to_idx[gene]
        vals_a = Y[idx_a, g_idx]
        vals_b = Y[idx_b, g_idx]
        mean_a = float(np.mean(vals_a))
        mean_b = float(np.mean(vals_b))
        median_a = float(np.median(vals_a))
        median_b = float(np.median(vals_b))
        contrast = float(beta_hat[1, g_idx]) if covariate_col is not None else (mean_a - mean_b)
        _, contrast_scale, _ = compute_scale_aware_contrast(mean_a, mean_b, value_scale)
        if covariate_col is not None:
            contrast_scale = f"{contrast_scale}_covariate_adjusted"
        log2_fc = contrast
        hedges = _hedges_g(vals_a, vals_b)

        const_both = bool(np.allclose(vals_a, vals_a[0]) and np.allclose(vals_b, vals_b[0]))
        post_var = float(s2_post[g_idx])
        se_contrast = math.sqrt(max(post_var * v_contrast, 0.0))

        if const_both and float(s2_all[g_idx]) <= 1e-12:
            t_stat = float("nan")
            p_val = float("nan")
            ci_lo, ci_hi = float("nan"), float("nan")
            status = "undefined_zero_variance"
        elif se_contrast <= 1e-12:
            t_stat = float("nan")
            p_val = float("nan")
            ci_lo, ci_hi = float("nan"), float("nan")
            status = "undefined_zero_variance"
        else:
            t_stat = float(contrast / se_contrast)
            if math.isinf(df_total):
                p_val = float(2.0 * stats.norm.sf(abs(t_stat)))
                t_crit = float(stats.norm.ppf(0.975))
            else:
                p_val = float(2.0 * stats.t.sf(abs(t_stat), df=df_total))
                t_crit = float(stats.t.ppf(0.975, df=df_total))
            ci_lo = float(contrast - t_crit * se_contrast)
            ci_hi = float(contrast + t_crit * se_contrast)
            status = "estimated"

        note_text = (
            f"Smyth empirical Bayes prior d0={d0:.2f}, s0^2={s0_sq:.4f} across {sub.n_vars} genes"
            + (f"; adjusted for {covariate_col}" if covariate_col else "")
        )
        rows.append(
            {
                "testing_family": testing_family,
                "disease": disease,
                "disease_category": disease_category,
                "dataset_accession": dataset_accession,
                "platform_type": platform_type,
                "value_scale": value_scale,
                "comparison_column": group_col,
                "group_a": group_a,
                "group_b": group_b,
                "gene_symbol": gene,
                "target_name": TARGET_DISPLAY_NAMES[gene],
                "target_tier": "approved_cart_target",
                "is_cart_surface_target": True,
                "n_biological_a": n_a,
                "n_biological_b": n_b,
                "n_biological_total": n_a + n_b,
                "paired_sample_size": 0,
                "n_donors_a": n_a,
                "n_donors_b": n_b,
                "group_a_mean": mean_a,
                "group_b_mean": mean_b,
                "mean_a": mean_a,
                "mean_b": mean_b,
                "median_a": median_a,
                "median_b": median_b,
                "group_contrast": contrast,
                "diff_mean": contrast,
                "contrast_scale": contrast_scale,
                "log2_fold_change": log2_fc,
                "effect_size": hedges,
                "effect_size_metric": "hedges_g_plus_log2_ratio_diff",
                "ci_95_lower": ci_lo,
                "ci_95_upper": ci_hi,
                "statistic": t_stat,
                "df_residual": float(df_res),
                "df_prior": float(d0),
                "df_total": float(df_total),
                "p_value": p_val,
                "fdr_bh": float("nan"),
                "statistical_method": "python_smyth2004_ebayes_unbenchmarked_against_r_limma",
                "test_method": "smyth_ebayes_moderated_t",
                "estimation_status": status,
                "note": note_text,
            }
        )

    out_df = pd.DataFrame(rows)
    return apply_family_bh_fdr(out_df)


def run_mcl_control_sensitivity_suite(
    adata: ad.AnnData,
    *,
    target_genes: Sequence[str] | None = None,
) -> pd.DataFrame:
    """Run MCL (GSE32018) primary and control-tissue-origin sensitivity contrasts.

    Preserves lymph-node vs tonsil control tissue provenance by evaluating:
    1. malignant vs normal_b_cell (pooled controls)
    2. MCL vs normal_lymph_node
    3. MCL vs reactive_tonsil
    4. normal_lymph_node vs reactive_tonsil (control heterogeneity check)
    """
    frames: list[pd.DataFrame] = []
    specs = [
        ("mcl_vs_all_normal_controls", "condition", "malignant", "normal_b_cell"),
        ("mcl_vs_normal_lymph_node", "subtype", "MCL", "normal_lymph_node"),
        ("mcl_vs_reactive_tonsil", "subtype", "MCL", "reactive_tonsil"),
        ("normal_lymph_node_vs_reactive_tonsil", "subtype", "normal_lymph_node", "reactive_tonsil"),
    ]
    for fam, col, ga, gb in specs:
        if col not in adata.obs.columns:
            continue
        present = set(adata.obs[col].astype(str).unique())
        if {ga, gb}.issubset(present):
            frames.append(
                run_mcl_microarray_ebayes(
                    adata,
                    group_col=col,
                    group_a=ga,
                    group_b=gb,
                    target_genes=target_genes,
                    testing_family=fam,
                )
            )
    if not frames:
        return pd.DataFrame(columns=VALID_STATISTICS_COLUMNS)
    return pd.concat(frames, ignore_index=True)


def identify_matched_patients(
    obs_df: pd.DataFrame,
    *,
    donor_col: str = "donor_id",
    group_col: str = "treatment_status",
    group_a: str = "relapse",
    group_b: str = "diagnosis",
) -> list[str]:
    """Deterministically identify matched patient IDs present in both groups from sample metadata."""
    if donor_col not in obs_df.columns or group_col not in obs_df.columns:
        return []
    donors_a = set(obs_df.loc[obs_df[group_col].astype(str) == group_a, donor_col].astype(str))
    donors_b = set(obs_df.loc[obs_df[group_col].astype(str) == group_b, donor_col].astype(str))
    return sorted(donors_a & donors_b)


def aggregate_pseudobulk_raw_counts(
    adata: ad.AnnData,
    *,
    donor_col: str = "donor_id",
    timepoint_col: str = "treatment_status",
    cell_pop_col: str = "cell_type",
    sorting_col: str = "sorting_fraction",
    default_sorting_fraction: str = "1:5_CD19+_to_CD19-CD45+",
    layer: str | None = None,
    timepoints: Sequence[str] | None = ("diagnosis", "relapse"),
    collapse_to_patient_timepoint: bool = False,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Aggregate original raw UMI counts by patient_id, timepoint, cell_population, and sorting_fraction.

    Returns
    -------
    counts_df : pd.DataFrame
        Integer raw counts (pseudobulk samples x genes) indexed by sample_id.
    meta_df : pd.DataFrame
        Pseudobulk sample metadata containing patient_id, timepoint, cell_population,
        sorting_fraction, n_cells, and library_size.
    """
    if layer is None:
        layer = "raw_counts" if "raw_counts" in adata.layers else "counts"
    if layer not in adata.layers:
        raise ValueError(
            f"Raw count layer '{layer}' is missing from AnnData; cannot build pseudobulk count model."
        )
    if donor_col not in adata.obs.columns or timepoint_col not in adata.obs.columns:
        raise KeyError(
            f"Required metadata columns '{donor_col}' and '{timepoint_col}' must exist in adata.obs."
        )

    obs = adata.obs.copy()
    if timepoints is not None:
        tp_mask = obs[timepoint_col].astype(str).isin(list(timepoints)).to_numpy()
        sub = adata[tp_mask]
    else:
        sub = adata

    if sub.n_obs == 0:
        raise ValueError("No cells remain after filtering to requested timepoints.")

    raw_mat = sub.layers[layer]
    raw_dense = raw_mat.toarray() if hasattr(raw_mat, "toarray") else np.asarray(raw_mat)
    if np.any(raw_dense < 0):
        raise ValueError("Raw count layer contains negative values.")
    if not np.all(np.isclose(raw_dense, np.round(raw_dense), atol=1e-6)):
        raise ValueError("Raw count layer contains non-integer values; cannot fit count GLM.")
    raw_int = np.round(raw_dense).astype(np.int64)

    sub_obs = sub.obs
    patient_vals = sub_obs[donor_col].astype(str).to_numpy()
    timepoint_vals = sub_obs[timepoint_col].astype(str).to_numpy()
    if collapse_to_patient_timepoint:
        cell_pop_vals = np.array(["all_b_lineage_pooled"] * len(patient_vals), dtype=object)
    elif cell_pop_col in sub_obs.columns:
        cell_pop_vals = sub_obs[cell_pop_col].astype(str).to_numpy()
    else:
        cell_pop_vals = np.array(["unspecified_b_cell"] * len(patient_vals), dtype=object)

    if sorting_col in sub_obs.columns:
        sorting_vals = sub_obs[sorting_col].astype(str).to_numpy()
        sorting_src = f"obs.{sorting_col}"
    else:
        sorting_vals = np.array([default_sorting_fraction] * len(patient_vals), dtype=object)
        sorting_src = "gse130116_protocol_default"

    strata_df = pd.DataFrame(
        {
            "patient_id": patient_vals,
            "timepoint": timepoint_vals,
            "cell_population": cell_pop_vals,
            "sorting_fraction": sorting_vals,
        }
    )

    sample_ids: list[str] = []
    meta_rows: list[dict[str, Any]] = []
    summed_rows: list[np.ndarray] = []

    group_cols = ["patient_id", "timepoint", "cell_population", "sorting_fraction"]
    for keys, group_df in strata_df.groupby(group_cols, sort=True):
        pid, tp, pop, frac = keys  # type: ignore[misc]
        idx = group_df.index.to_numpy()
        pb_counts = raw_int[idx, :].sum(axis=0)
        sid = f"{pid}__{tp}__{pop}__{frac}"
        sample_ids.append(sid)
        summed_rows.append(pb_counts)
        meta_rows.append(
            {
                "sample_id": sid,
                "patient_id": str(pid),
                "timepoint": str(tp),
                "cell_population": str(pop),
                "sorting_fraction": str(frac),
                "sorting_fraction_source": sorting_src,
                "n_cells": int(len(idx)),
                "library_size": int(pb_counts.sum()),
            }
        )

    counts_df = pd.DataFrame(
        np.vstack(summed_rows),
        index=sample_ids,
        columns=list(map(str, sub.var_names)),
    )
    meta_df = pd.DataFrame(meta_rows).set_index("sample_id")
    return counts_df, meta_df


def run_paired_pseudobulk_deseq2(
    adata: ad.AnnData,
    *,
    donor_col: str = "donor_id",
    timepoint_col: str = "treatment_status",
    group_a: str = "relapse",
    group_b: str = "diagnosis",
    cell_pop_col: str = "cell_type",
    sorting_col: str = "sorting_fraction",
    layer: str = "counts",
    target_genes: Sequence[str] | None = None,
    testing_family: str = "rr_ball_paired_pseudobulk_deseq2",
    disease: str = "R/R B-ALL",
    disease_category: str = "pediatric_leukemia",
    dataset_accession: str = "GSE130116",
    platform_type: str = "scRNA-seq",
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Run paired pseudobulk DESeq2 model (~ patient_id + timepoint) on original raw integer counts.

    Returns
    -------
    stats_df : pd.DataFrame
        Validated Phase 4 differential table for the 3 approved targets.
    granular_meta_df : pd.DataFrame
        Sample-stratum metadata aggregated by (patient_id, timepoint, cell_population, sorting_fraction).
    target_pseudobulk_counts_df : pd.DataFrame
        Granular pseudobulk raw counts for the 3 approved targets joined with granular_meta_df.
    """
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    validated_targets = _validate_target_genes(target_genes)
    matched_patients = identify_matched_patients(
        adata.obs,
        donor_col=donor_col,
        group_col=timepoint_col,
        group_a=group_a,
        group_b=group_b,
    )
    if len(matched_patients) < 2:
        raise ValueError(
            f"At least 2 matched patients are required for ~ patient_id + timepoint GLM; "
            f"found {len(matched_patients)} ({matched_patients})."
        )

    matched_mask = (
        adata.obs[donor_col].astype(str).isin(matched_patients)
        & adata.obs[timepoint_col].astype(str).isin([group_a, group_b])
    ).to_numpy()
    sub = adata[matched_mask]

    # 1. Granular export by (patient_id, timepoint, cell_population, sorting_fraction)
    gran_counts_df, gran_meta_df = aggregate_pseudobulk_raw_counts(
        sub,
        donor_col=donor_col,
        timepoint_col=timepoint_col,
        cell_pop_col=cell_pop_col,
        sorting_col=sorting_col,
        layer=layer,
        timepoints=(group_a, group_b),
        collapse_to_patient_timepoint=False,
    )
    target_cols = [g for g in validated_targets if g in gran_counts_df.columns]
    if len(target_cols) != len(validated_targets):
        missing = set(validated_targets) - set(target_cols)
        raise KeyError(f"Approved target genes missing from count matrix: {sorted(missing)}")

    granular_export_df = gran_meta_df.join(
        gran_counts_df[list(validated_targets)].add_prefix("raw_count_")
    ).reset_index()

    # 2. Patient-by-timepoint collapsed raw count matrix for ~ patient_id + timepoint GLM
    pb_counts_df, pb_meta_df = aggregate_pseudobulk_raw_counts(
        sub,
        donor_col=donor_col,
        timepoint_col=timepoint_col,
        cell_pop_col=cell_pop_col,
        sorting_col=sorting_col,
        layer=layer,
        timepoints=(group_a, group_b),
        collapse_to_patient_timepoint=True,
    )

    # Filter genes with positive counts (always keep validated targets)
    gene_sums = pb_counts_df.sum(axis=0)
    keep_genes = gene_sums[gene_sums >= 10].index.tolist()
    for g in validated_targets:
        if g not in keep_genes:
            keep_genes.append(g)
    pb_filtered = pb_counts_df[keep_genes].copy()

    # Ensure categorical ordering with group_b as reference
    pb_meta_fit = pb_meta_df[["patient_id", "timepoint"]].copy()
    pb_meta_fit["patient_id"] = pd.Categorical(pb_meta_fit["patient_id"], categories=matched_patients)
    pb_meta_fit["timepoint"] = pd.Categorical(pb_meta_fit["timepoint"], categories=[group_b, group_a])

    dds = DeseqDataSet(
        counts=pb_filtered,
        metadata=pb_meta_fit,
        design="~patient_id + timepoint",
        refit_cooks=False,
        quiet=True,
        n_cpus=1,
    )
    dds.deseq2()

    ds = DeseqStats(
        dds,
        contrast=["timepoint", group_a, group_b],
        cooks_filter=False,
        independent_filter=False,
        quiet=True,
        n_cpus=1,
    )
    ds.summary()
    res_df = ds.results_df

    norm_counts = pd.DataFrame(
        dds.layers["normed_counts"],
        index=pb_filtered.index,
        columns=pb_filtered.columns,
    )
    idx_a = pb_meta_fit["timepoint"] == group_a
    idx_b = pb_meta_fit["timepoint"] == group_b
    n_pairs = len(matched_patients)
    df_res = float(max(pb_filtered.shape[0] - (n_pairs + 1), 1))
    z_crit = float(stats.norm.ppf(0.975))

    rows: list[dict[str, Any]] = []
    for gene in validated_targets:
        vals_a = norm_counts.loc[idx_a, gene].to_numpy(dtype=float)
        vals_b = norm_counts.loc[idx_b, gene].to_numpy(dtype=float)
        mean_a = float(np.mean(vals_a))
        mean_b = float(np.mean(vals_b))
        median_a = float(np.median(vals_a))
        median_b = float(np.median(vals_b))

        row_deseq = res_df.loc[gene]
        lfc = float(row_deseq["log2FoldChange"])
        lfc_se = float(row_deseq["lfcSE"])
        stat_val = float(row_deseq["stat"])
        p_val = float(row_deseq["pvalue"])
        gw_padj = float(row_deseq["padj"]) if np.isfinite(row_deseq["padj"]) else float("nan")

        if not np.isfinite(p_val) or not np.isfinite(lfc_se) or lfc_se <= 1e-12:
            status = "undefined_zero_variance"
            p_val = float("nan")
            ci_lo, ci_hi = float("nan"), float("nan")
        else:
            status = "estimated"
            ci_lo = float(lfc - z_crit * lfc_se)
            ci_hi = float(lfc + z_crit * lfc_se)

        rows.append(
            {
                "testing_family": testing_family,
                "disease": disease,
                "disease_category": disease_category,
                "dataset_accession": dataset_accession,
                "platform_type": platform_type,
                "value_scale": "raw_counts_pseudobulk_deseq2",
                "comparison_column": timepoint_col,
                "group_a": group_a,
                "group_b": group_b,
                "gene_symbol": gene,
                "target_name": TARGET_DISPLAY_NAMES[gene],
                "target_tier": "approved_cart_target",
                "is_cart_surface_target": True,
                "n_biological_a": n_pairs,
                "n_biological_b": n_pairs,
                "n_biological_total": n_pairs,
                "paired_sample_size": n_pairs,
                "n_donors_a": n_pairs,
                "n_donors_b": n_pairs,
                "group_a_mean": mean_a,
                "group_b_mean": mean_b,
                "mean_a": mean_a,
                "mean_b": mean_b,
                "median_a": median_a,
                "median_b": median_b,
                "group_contrast": lfc,
                "diff_mean": mean_a - mean_b,
                "contrast_scale": "deseq2_mle_log2_fold_change",
                "log2_fold_change": lfc,
                "effect_size": lfc,
                "effect_size_metric": "deseq2_paired_log2_fold_change",
                "ci_95_lower": ci_lo,
                "ci_95_upper": ci_hi,
                "statistic": stat_val,
                "df_residual": df_res,
                "df_prior": float("nan"),
                "df_total": df_res,
                "p_value": p_val,
                "fdr_bh": float("nan"),
                "statistical_method": "pydeseq2_paired_pseudobulk_wald",
                "test_method": "deseq2_paired_patient_plus_timepoint",
                "estimation_status": status,
                "note": (
                    f"Matched patients n={n_pairs} ({', '.join(matched_patients)}); "
                    f"design=~patient_id + timepoint; lfcSE={lfc_se:.4f}; "
                    f"genomewide_padj={gw_padj:.4f}"
                ),
            }
        )

    stats_df = apply_family_bh_fdr(pd.DataFrame(rows))
    return stats_df, gran_meta_df.reset_index(), granular_export_df


def run_exploratory_paired_log_expression(
    donor_metrics_df: pd.DataFrame,
    *,
    donor_col: str = "donor_id",
    group_col: str = "treatment_status",
    group_a: str = "relapse",
    group_b: str = "diagnosis",
    value_col: str = "rna_mean_expression",
    value_scale: str,
    target_genes: Sequence[str] | None = None,
    testing_family: str = "exploratory_paired_log_expression",
    disease: str = "R/R B-ALL",
    disease_category: str = "pediatric_leukemia",
    dataset_accession: str = "GSE130116",
    platform_type: str = "scRNA-seq",
) -> pd.DataFrame:
    """Explicitly labeled exploratory paired analysis on processed donor-level log expression.

    Never misrepresented as a raw-count pseudobulk GLM.
    """
    validated_scale = _validate_value_scale(value_scale)
    validated_targets = _validate_target_genes(target_genes)

    matched = identify_matched_patients(
        donor_metrics_df,
        donor_col=donor_col,
        group_col=group_col,
        group_a=group_a,
        group_b=group_b,
    )
    if len(matched) < 2:
        raise ValueError(
            f"Exploratory paired test requires >= 2 matched donors across {group_a} and {group_b}; "
            f"found {len(matched)}."
        )

    rows: list[dict[str, Any]] = []
    for gene in validated_targets:
        sub_g = donor_metrics_df[donor_metrics_df["gene_symbol"] == gene]
        sub_a = (
            sub_g[sub_g[group_col].astype(str) == group_a]
            .set_index(donor_col)[value_col]
            .astype(float)
        )
        sub_b = (
            sub_g[sub_g[group_col].astype(str) == group_b]
            .set_index(donor_col)[value_col]
            .astype(float)
        )
        common_donors = [d for d in matched if d in sub_a.index and d in sub_b.index]
        if len(common_donors) < 2:
            continue

        vals_a = sub_a.loc[common_donors].to_numpy(dtype=float)
        vals_b = sub_b.loc[common_donors].to_numpy(dtype=float)
        diffs = vals_a - vals_b
        n_pairs = len(common_donors)

        mean_a = float(np.mean(vals_a))
        mean_b = float(np.mean(vals_b))
        median_a = float(np.median(vals_a))
        median_b = float(np.median(vals_b))
        group_contrast, contrast_scale, log2_fc = compute_scale_aware_contrast(
            mean_a, mean_b, validated_scale
        )

        sd_diff = float(np.std(diffs, ddof=1))
        if np.allclose(diffs, diffs[0]) or sd_diff <= 1e-12:
            t_stat = float("nan")
            p_val = float("nan")
            cohens_dz = float("nan")
            ci_lo, ci_hi = float("nan"), float("nan")
            status = "undefined_zero_variance"
        else:
            res_t = stats.ttest_rel(vals_a, vals_b)
            t_stat = float(res_t.statistic)
            p_val = float(res_t.pvalue)
            cohens_dz = float(np.mean(diffs) / sd_diff)
            se_diff = sd_diff / math.sqrt(n_pairs)
            t_crit = float(stats.t.ppf(0.975, df=n_pairs - 1))
            ci_lo = float(np.mean(diffs) - t_crit * se_diff)
            ci_hi = float(np.mean(diffs) + t_crit * se_diff)
            status = "estimated"

        rows.append(
            {
                "testing_family": testing_family,
                "disease": disease,
                "disease_category": disease_category,
                "dataset_accession": dataset_accession,
                "platform_type": platform_type,
                "value_scale": validated_scale,
                "comparison_column": group_col,
                "group_a": group_a,
                "group_b": group_b,
                "gene_symbol": gene,
                "target_name": TARGET_DISPLAY_NAMES[gene],
                "target_tier": "approved_cart_target",
                "is_cart_surface_target": True,
                "n_biological_a": n_pairs,
                "n_biological_b": n_pairs,
                "n_biological_total": n_pairs,
                "paired_sample_size": n_pairs,
                "n_donors_a": n_pairs,
                "n_donors_b": n_pairs,
                "group_a_mean": mean_a,
                "group_b_mean": mean_b,
                "mean_a": mean_a,
                "mean_b": mean_b,
                "median_a": median_a,
                "median_b": median_b,
                "group_contrast": group_contrast,
                "diff_mean": group_contrast,
                "contrast_scale": contrast_scale,
                "log2_fold_change": log2_fc,
                "effect_size": cohens_dz,
                "effect_size_metric": "paired_cohens_dz",
                "ci_95_lower": ci_lo,
                "ci_95_upper": ci_hi,
                "statistic": t_stat,
                "df_residual": float(n_pairs - 1),
                "df_prior": float("nan"),
                "df_total": float(n_pairs - 1),
                "p_value": p_val,
                "fdr_bh": float("nan"),
                "statistical_method": "exploratory_paired_t_log_expr",
                "test_method": "exploratory_paired_t_log_expr",
                "estimation_status": status,
                "note": (
                    f"EXPLORATORY processed log-expression paired analysis (n_pairs={n_pairs}); "
                    "not a raw-count pseudobulk GLM."
                ),
            }
        )

    return apply_family_bh_fdr(pd.DataFrame(rows))


def run_unpaired_two_group_contrast(
    donor_metrics_df: pd.DataFrame,
    *,
    donor_col: str = "donor_id",
    group_col: str,
    group_a: str,
    group_b: str,
    value_col: str = "rna_mean_expression",
    value_scale: str,
    disease: str,
    disease_category: str,
    dataset_accession: str,
    platform_type: str,
    test_method: str = "welch_t",
    testing_family: str | None = None,
    allow_paired_override: bool = False,
) -> pd.DataFrame:
    """Compare two independent donor groups with scale-aware contrasts and constant-data guards.

    If matched patients (>= 2) are detected across group_a and group_b and allow_paired_override is False,
    automatically routes to run_exploratory_paired_log_expression so an unpaired Welch test is never
    silently used on matched longitudinal patients.
    """
    validated_scale = _validate_value_scale(value_scale)
    fam = testing_family or f"{dataset_accession}_{group_col}_{group_a}_vs_{group_b}"

    if not allow_paired_override and donor_col in donor_metrics_df.columns:
        matched = identify_matched_patients(
            donor_metrics_df,
            donor_col=donor_col,
            group_col=group_col,
            group_a=group_a,
            group_b=group_b,
        )
        if len(matched) >= 2:
            return run_exploratory_paired_log_expression(
                donor_metrics_df,
                donor_col=donor_col,
                group_col=group_col,
                group_a=group_a,
                group_b=group_b,
                value_col=value_col,
                value_scale=validated_scale,
                testing_family=fam,
                disease=disease,
                disease_category=disease_category,
                dataset_accession=dataset_accession,
                platform_type=platform_type,
            )

    normalized_test_method = "mannwhitney" if test_method == "mann_whitney" else test_method
    if normalized_test_method not in {"welch_t", "mannwhitney"}:
        raise ValueError(
            f"Unsupported test_method '{test_method}'. Choose 'welch_t' or 'mann_whitney'/'mannwhitney'."
        )

    rows: list[dict[str, Any]] = []
    for gene in APPROVED_TARGET_GENES:
        sub = donor_metrics_df[donor_metrics_df["gene_symbol"] == gene]
        if sub.empty:
            continue
        vals_a = sub.loc[sub[group_col].astype(str) == group_a, value_col].dropna().to_numpy(dtype=float)
        vals_b = sub.loc[sub[group_col].astype(str) == group_b, value_col].dropna().to_numpy(dtype=float)
        if len(vals_a) == 0 or len(vals_b) == 0:
            continue

        n_a, n_b = len(vals_a), len(vals_b)
        mean_a = float(np.mean(vals_a))
        mean_b = float(np.mean(vals_b))
        median_a = float(np.median(vals_a))
        median_b = float(np.median(vals_b))
        group_contrast, contrast_scale, log2_fc = compute_scale_aware_contrast(
            mean_a, mean_b, validated_scale
        )

        var_a = float(np.var(vals_a, ddof=1)) if n_a >= 2 else 0.0
        var_b = float(np.var(vals_b, ddof=1)) if n_b >= 2 else 0.0
        const_both = bool(np.allclose(vals_a, vals_a[0]) and np.allclose(vals_b, vals_b[0]))

        if n_a < 2 or n_b < 2:
            stat_val = float("nan")
            p_val = float("nan")
            eff = float("nan")
            eff_metric = "insufficient_sample_size"
            ci_lo, ci_hi = float("nan"), float("nan")
            df_val = float("nan")
            status = "undefined_insufficient_n"
        elif const_both or (var_a <= 1e-12 and var_b <= 1e-12):
            stat_val = float("nan")
            p_val = float("nan")
            eff = float("nan")
            eff_metric = "undefined_zero_variance"
            ci_lo, ci_hi = float("nan"), float("nan")
            df_val = float(n_a + n_b - 2)
            status = "undefined_zero_variance"
        elif normalized_test_method == "welch_t":
            t_res = stats.ttest_ind(vals_a, vals_b, equal_var=False)
            stat_val = float(t_res.statistic)
            p_val = float(t_res.pvalue)
            eff = _hedges_g(vals_a, vals_b)
            eff_metric = "hedges_g"
            df_val = _welch_df(var_a, n_a, var_b, n_b)
            se_diff = math.sqrt(var_a / n_a + var_b / n_b)
            t_crit = float(stats.t.ppf(0.975, df=df_val))
            ci_lo = float(group_contrast - t_crit * se_diff)
            ci_hi = float(group_contrast + t_crit * se_diff)
            status = "estimated"
        else:
            mw_res = stats.mannwhitneyu(vals_a, vals_b, alternative="two-sided")
            stat_val = float(mw_res.statistic)
            p_val = float(mw_res.pvalue)
            eff = _rank_biserial(vals_a, vals_b, stat_val)
            eff_metric = "rank_biserial_r"
            df_val = float("nan")
            se_diff = math.sqrt(var_a / n_a + var_b / n_b)
            welch_df = _welch_df(var_a, n_a, var_b, n_b)
            t_crit = float(stats.t.ppf(0.975, df=welch_df))
            ci_lo = float(group_contrast - t_crit * se_diff)
            ci_hi = float(group_contrast + t_crit * se_diff)
            status = "estimated"

        rows.append(
            {
                "testing_family": fam,
                "disease": disease,
                "disease_category": disease_category,
                "dataset_accession": dataset_accession,
                "platform_type": platform_type,
                "value_scale": validated_scale,
                "comparison_column": group_col,
                "group_a": group_a,
                "group_b": group_b,
                "gene_symbol": gene,
                "target_name": TARGET_DISPLAY_NAMES[gene],
                "target_tier": "approved_cart_target",
                "is_cart_surface_target": True,
                "n_biological_a": int(n_a),
                "n_biological_b": int(n_b),
                "n_biological_total": int(n_a + n_b),
                "paired_sample_size": 0,
                "n_donors_a": int(n_a),
                "n_donors_b": int(n_b),
                "group_a_mean": mean_a,
                "group_b_mean": mean_b,
                "mean_a": mean_a,
                "mean_b": mean_b,
                "median_a": median_a,
                "median_b": median_b,
                "group_contrast": group_contrast,
                "diff_mean": group_contrast,
                "contrast_scale": contrast_scale,
                "log2_fold_change": log2_fc,
                "effect_size": eff,
                "effect_size_metric": eff_metric,
                "ci_95_lower": ci_lo,
                "ci_95_upper": ci_hi,
                "statistic": stat_val,
                "df_residual": df_val,
                "df_prior": float("nan"),
                "df_total": df_val,
                "p_value": p_val,
                "fdr_bh": float("nan"),
                "statistical_method": test_method,
                "test_method": test_method,
                "estimation_status": status,
                "note": "Scale-aware two-group contrast on donor-level biological replicates.",
            }
        )

    out_df = apply_family_bh_fdr(pd.DataFrame(rows))
    if out_df.empty:
        return out_df
    return out_df.sort_values(["fdr_bh", "p_value", "gene_symbol"], kind="mergesort", na_position="last").reset_index(
        drop=True
    )


def summarize_lbcl_descriptive_only(
    donor_metrics_df: pd.DataFrame,
    *,
    dataset_accession: str = "GSE182434",
) -> dict[str, Any]:
    """Summarize LBCL donor-level target expression without running underpowered inferential tests."""
    donor_counts = (
        donor_metrics_df[["donor_id", "subtype"]]
        .drop_duplicates()
        .groupby("subtype", sort=True)["donor_id"]
        .nunique()
        .to_dict()
    )
    return {
        "inferential_status": "descriptive_only_insufficient_sample_size",
        "subtype_donor_counts": {str(k): int(v) for k, v in donor_counts.items()},
        "limitation_note": (
            f"{dataset_accession} DLBCL malignant B-cell cohort lacks balanced subtype sample size "
            f"({donor_counts}); ABC-vs-GCB inferential hypothesis testing is withheld."
        ),
    }


def generate_phase4_validated_outputs(
    *,
    processed_dir: Path | None = None,
    output_dir: Path | None = None,
) -> dict[str, Path]:
    """Regenerate validated Phase 4 outputs cleanly from reconstructed H5ADs with Data Contract validation."""
    from src.qc.data_contract import validate_data_contract

    proc_dir = processed_dir or (PROJECT_ROOT / "data" / "processed")
    out_dir = output_dir or (PROJECT_ROOT / "results" / "tables")
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. MCL Microarray (GSE32018) Smyth eBayes + control-tissue sensitivity suite
    mcl_path = proc_dir / "gse32018_mcl_bulk_reconstructed.h5ad"
    mcl_adata = ad.read_h5ad(mcl_path)
    validate_data_contract(mcl_adata)
    mcl_stats_df = run_mcl_control_sensitivity_suite(mcl_adata)
    mcl_out = out_dir / "phase4_mcl_microarray_ebayes.csv"
    mcl_stats_df.to_csv(mcl_out, index=False)

    # 2. R/R B-ALL (GSE130116) Paired Pseudobulk DESeq2 + granular pseudobulk raw counts
    ball_path = proc_dir / "gse130116_rr_ball_bcells_reconstructed.h5ad"
    ball_adata = ad.read_h5ad(ball_path)
    validate_data_contract(ball_adata)
    ball_stats_df, _, gran_counts_df = run_paired_pseudobulk_deseq2(ball_adata, layer="raw_counts")
    ball_out = out_dir / "phase4_rr_ball_paired_pseudobulk_stats.csv"
    ball_counts_out = out_dir / "phase4_rr_ball_pseudobulk_counts.csv"
    ball_stats_df.to_csv(ball_out, index=False)
    gran_counts_df.to_csv(ball_counts_out, index=False)

    # 3. Exploratory paired log-expression summary & LBCL descriptive summary + relapse-associated shifts
    from src.antigen_escape import analyze_treatment_escape_shifts
    from src.disease_analysis import analyze_lbcl, analyze_rr_ball

    lbcl_path = proc_dir / "gse182434_lbcl_malignant_bcells_reconstructed.h5ad"
    lbcl_adata = ad.read_h5ad(lbcl_path)
    validate_data_contract(lbcl_adata)
    lbcl_res = analyze_lbcl(
        adata=lbcl_adata,
        dataset_accession="GSE182434",
        subtype_col="published_coo",
        min_donors_per_group=3,
    )
    lbcl_out = out_dir / "phase4_lbcl_descriptive_summary.csv"
    lbcl_res["summary_df"].to_csv(lbcl_out, index=False)

    ball_exploratory_res = analyze_rr_ball(
        adata=ball_adata,
        dataset_accession="GSE130116",
    )
    exploratory_df = ball_exploratory_res["differential_df"]
    combined_df = pd.concat(
        [mcl_stats_df, ball_stats_df, exploratory_df],
        ignore_index=True,
    )
    combined_out = out_dir / "phase4_disease_differential_stats.csv"
    combined_df.to_csv(combined_out, index=False)

    escape_res = analyze_treatment_escape_shifts(
        "R/R B-ALL",
        adata=ball_adata,
        dataset_accession="GSE130116",
    )
    escape_out = out_dir / "phase4_antigen_escape_treatment_shifts.csv"
    escape_res["shifts_df"].to_csv(escape_out, index=False)

    # 4. Record provenance
    prov_path = out_dir / "phase4_statistics_provenance.json"
    record_analysis_provenance(
        analysis_name="phase4_statistical_engine_validation",
        output_path=prov_path,
        input_files=[
            mcl_path,
            ball_path,
            lbcl_path,
        ],
        parameters={
            "approved_targets": list(APPROVED_TARGET_GENES),
            "mcl_method": "python_smyth2004_ebayes_unbenchmarked_against_r_limma",
            "rr_ball_primary_method": "pydeseq2_paired_pseudobulk_wald (~ patient_id + timepoint)",
            "rr_ball_matched_patients": identify_matched_patients(
                ball_adata.obs, donor_col="donor_id", group_col="treatment_status"
            ),
            "lbcl_inferential_status": lbcl_res.get("inferential_status"),
            "fdr_scope": "predefined_testing_family_within_3_approved_targets",
        },
        disclaimers=[
            "Native R/limma and R/edgeR are not installed in this environment; Smyth (2004) empirical Bayes variance moderation is implemented in pure Python (unbenchmarked against R limma) and paired count modeling uses PyDESeq2 0.5.4.",
            "GSE182434 DLBCL cohort has GCB n=1 vs ABC n=3; subtype inferential testing is withheld and only descriptive summaries are reported.",
            "MCL Agilent log2-ratio means are never compared directly against scRNA-seq mean expression.",
        ],
    )

    return {
        "mcl_ebayes": mcl_out,
        "rr_ball_pseudobulk_stats": ball_out,
        "rr_ball_pseudobulk_counts": ball_counts_out,
        "lbcl_descriptive_summary": lbcl_out,
        "phase4_differential_stats": combined_out,
        "phase4_antigen_escape_shifts": escape_out,
        "provenance": prov_path,
    }


if __name__ == "__main__":
    outputs = generate_phase4_validated_outputs()
    for name, path in outputs.items():
        print(f"{name}: {path}")
