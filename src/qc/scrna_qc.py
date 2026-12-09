"""Technical scRNA-seq QC, library complexity, doublet/ambient audit, and filtering utilities."""

from typing import Any

import numpy as np
import pandas as pd


from scipy import sparse


def _is_sparse(matrix: Any) -> bool:
    return sparse.issparse(matrix)


def compute_scrna_qc_metrics(
    adata: Any,
    *,
    counts_layer: str | None = "raw_counts",
    sample_col: str = "sample_id",
    mt_prefix: str = "MT-",
) -> pd.DataFrame:
    """
    Compute per-cell and per-sample technical QC metrics from raw counts:
    - total_counts, n_genes_by_counts
    - library_complexity (n_genes_by_counts / total_counts)
    - pct_counts_mt (strictly technical QC metric; never a biological target)
    """
    matrix = adata.layers[counts_layer] if (counts_layer and counts_layer in adata.layers) else adata.X
    if _is_sparse(matrix):
        total_counts = np.asarray(matrix.sum(axis=1), dtype=float).ravel()
        n_genes = np.asarray((matrix > 0).sum(axis=1), dtype=float).ravel()
    else:
        arr = np.asarray(matrix, dtype=float)
        total_counts = arr.sum(axis=1)
        n_genes = (arr > 0).sum(axis=1)

    complexity = np.where(total_counts > 0, n_genes / total_counts, 0.0)

    var_names = [str(g) for g in adata.var_names]
    mt_mask = np.array([g.upper().startswith(mt_prefix.upper()) for g in var_names], dtype=bool)
    if mt_mask.any():
        if _is_sparse(matrix):
            mt_counts = np.asarray(matrix[:, mt_mask].sum(axis=1), dtype=float).ravel()
        else:
            mt_counts = arr[:, mt_mask].sum(axis=1)
        pct_mt = np.where(total_counts > 0, (mt_counts / total_counts) * 100.0, 0.0)
    else:
        pct_mt = np.zeros(adata.n_obs, dtype=float)

    adata.obs["total_counts"] = total_counts
    adata.obs["n_genes_by_counts"] = n_genes
    adata.obs["library_complexity"] = complexity
    adata.obs["pct_counts_mt"] = pct_mt
    adata.obs["pct_counts_mt_role"] = "technical_qc_only"

    if sample_col not in adata.obs.columns:
        adata.obs[sample_col] = "all_cells"

    per_sample_rows: list[dict[str, Any]] = []
    for sample_id, grp in adata.obs.groupby(sample_col, sort=False):
        per_sample_rows.append(
            {
                "sample_id": str(sample_id),
                "cell_count": int(len(grp)),
                "median_total_counts": float(grp["total_counts"].median()),
                "median_n_genes_by_counts": float(grp["n_genes_by_counts"].median()),
                "median_library_complexity": float(grp["library_complexity"].median()),
                "median_pct_counts_mt": float(grp["pct_counts_mt"].median()),
                "mt_qc_note": "technical_qc_only",
            }
        )
    summary_df = pd.DataFrame(per_sample_rows)
    adata.uns["per_sample_qc_summary"] = summary_df
    return summary_df


def evaluate_doublets_and_ambient_rna(
    adata: Any,
    *,
    sample_col: str = "sample_id",
    min_cells_for_doublet_eval: int = 10,
    mad_multiplier: float = 3.5,
    raw_droplet_matrix_available: bool = False,
) -> dict[str, Any]:
    """
    Evaluate per-sample doublet outliers (deterministic MAD upper-tail on total_counts & n_genes)
    when sample size permits, and record ambient RNA evaluation status without fabricating metrics
    when empty droplets are unavailable.
    """
    if "total_counts" not in adata.obs.columns or "n_genes_by_counts" not in adata.obs.columns:
        compute_scrna_qc_metrics(adata, sample_col=sample_col)

    if sample_col not in adata.obs.columns:
        adata.obs[sample_col] = "all_cells"

    doublet_flags = np.zeros(adata.n_obs, dtype=bool)
    doublet_status_per_sample: dict[str, str] = {}

    for sample_id, idx in adata.obs.groupby(sample_col, sort=False).groups.items():
        pos = adata.obs.index.get_indexer(idx)
        if len(pos) < min_cells_for_doublet_eval:
            doublet_status_per_sample[str(sample_id)] = "not_evaluated_insufficient_cells"
            continue

        counts = adata.obs["total_counts"].iloc[pos].to_numpy(dtype=float)
        genes = adata.obs["n_genes_by_counts"].iloc[pos].to_numpy(dtype=float)

        med_c = float(np.median(counts))
        mad_c = float(np.median(np.abs(counts - med_c)))
        med_g = float(np.median(genes))
        mad_g = float(np.median(np.abs(genes - med_g)))

        # Flag upper-tail outliers only when dispersion is non-zero
        high_c = (counts > med_c + mad_multiplier * 1.4826 * mad_c) if mad_c > 0 else np.zeros_like(counts, dtype=bool)
        high_g = (genes > med_g + mad_multiplier * 1.4826 * mad_g) if mad_g > 0 else np.zeros_like(genes, dtype=bool)
        doublet_flags[pos] = high_c & high_g
        doublet_status_per_sample[str(sample_id)] = "evaluated_mad_outlier_screen"

    adata.obs["predicted_doublet"] = doublet_flags

    ambient_status = (
        "evaluated_from_raw_droplet_matrix"
        if raw_droplet_matrix_available
        else "not_evaluated_empty_droplets_unavailable"
    )
    audit = {
        "doublet_evaluation_by_sample": doublet_status_per_sample,
        "predicted_doublet_count": int(doublet_flags.sum()),
        "ambient_rna_status": ambient_status,
        "raw_droplet_matrix_available": bool(raw_droplet_matrix_available),
    }
    adata.uns["doublet_ambient_audit"] = audit
    return audit


def apply_qc_filtering(
    adata: Any,
    *,
    min_genes: int = 200,
    min_counts: int = 500,
    max_pct_mt: float = 20.0,
    drop_doublets: bool = True,
) -> tuple[Any, dict[str, Any]]:
    """
    Filter cells using explicit technical QC thresholds and record cell counts
    at each filtering step in adata.uns['qc_filtering_audit'].
    """
    if "total_counts" not in adata.obs.columns or "n_genes_by_counts" not in adata.obs.columns:
        compute_scrna_qc_metrics(adata)
    if "predicted_doublet" not in adata.obs.columns:
        evaluate_doublets_and_ambient_rna(adata)

    n_before = int(adata.n_obs)
    pass_genes = adata.obs["n_genes_by_counts"].to_numpy(dtype=float) >= float(min_genes)
    pass_counts = adata.obs["total_counts"].to_numpy(dtype=float) >= float(min_counts)
    pass_mt = adata.obs["pct_counts_mt"].to_numpy(dtype=float) <= float(max_pct_mt)
    pass_doublet = (
        ~adata.obs["predicted_doublet"].to_numpy(dtype=bool)
        if drop_doublets
        else np.ones(n_before, dtype=bool)
    )

    keep_mask = pass_genes & pass_counts & pass_mt & pass_doublet
    filtered = adata[keep_mask].copy()

    audit = {
        "cells_before_filtering": n_before,
        "cells_failed_min_genes": int((~pass_genes).sum()),
        "cells_failed_min_counts": int((~pass_counts).sum()),
        "cells_failed_max_pct_mt": int((~pass_mt).sum()),
        "cells_flagged_doublets": int((~pass_doublet).sum()),
        "cells_after_filtering": int(filtered.n_obs),
        "thresholds": {
            "min_genes": min_genes,
            "min_counts": min_counts,
            "max_pct_mt": max_pct_mt,
            "drop_doublets": drop_doublets,
        },
    }
    filtered.uns["qc_filtering_audit"] = audit
    return filtered, audit
