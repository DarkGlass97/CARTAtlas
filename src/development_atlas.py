"""Branched 12-stage normal human B-cell developmental reference profiler for CARTAtlas."""

import argparse
from pathlib import Path
import sys
from typing import Any, Sequence

import numpy as np
import pandas as pd

try:
    import anndata as ad
except ImportError:  # pragma: no cover - optional fallback for DataFrame-only environments
    ad = None

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.panels import (  # noqa: E402
    CANONICAL_BCELL_STAGES,
    DEFAULT_CONFIG_DIR,
    load_bcell_atlas,
    load_target_panels,
    validate_bcell_atlas_graph,
)
from src.provenance import record_analysis_provenance  # noqa: E402


DEFAULT_TABLES_DIR = PROJECT_ROOT / "results" / "tables"
DEFAULT_FIGURES_DIR = PROJECT_ROOT / "results" / "figures"
DEFAULT_SUMMARY_FILENAME = "bcell_development_atlas_summary.csv"
DEFAULT_DONOR_METRICS_FILENAME = "bcell_development_donor_metrics.csv"
DEFAULT_PROVENANCE_FILENAME = "bcell_development_atlas_provenance.json"
DEFAULT_ATLAS_FIGURE_FILENAME = "04_bcell_development_atlas.png"

UNAVAILABLE_SURFACE_PROTEIN = "unavailable_in_dataset"
NOT_SAMPLED_STATUS = "not_sampled_in_dataset"

TISSUE_TO_COMPARTMENT = {
    "bone_marrow": "bone_marrow",
    "bm": "bone_marrow",
    "peripheral_blood": "peripheral_blood",
    "pbmc": "peripheral_blood",
    "blood": "peripheral_blood",
    "tonsil": "secondary_lymphoid",
    "lymph_node": "secondary_lymphoid",
    "spleen": "secondary_lymphoid",
    "secondary_lymphoid": "secondary_lymphoid",
    "secondary_lymphoid_organ": "secondary_lymphoid",
    "mucosa": "mucosa",
    "gut": "mucosa",
    "mucosal": "mucosa",
}


def normalize_tissue_name(tissue: Any) -> str:
    """Normalize explicit tissue labels to lowercase snake_case strings."""
    return str(tissue).strip().lower().replace(" ", "_").replace("-", "_")


def map_tissue_to_compartment(tissue: str) -> str:
    """Map an explicit tissue origin label to an anatomical compartment."""
    norm = normalize_tissue_name(tissue)
    return TISSUE_TO_COMPARTMENT.get(norm, norm)


def build_atlas_gene_panel(
    genes: list[str] | None = None,
    config_dir: Path | str | None = None,
) -> list[dict[str, Any]]:
    """
    Assemble the ordered gene panel across primary reference targets,
    alternative surface candidates, and canonical B-cell developmental markers.
    """
    target_panels = load_target_panels(config_dir=config_dir)
    atlas_data = load_bcell_atlas(config_dir=config_dir)

    primary_syms = list(target_panels["primary_reference_targets"].keys())
    alt_syms = list(target_panels["alternative_surface_candidates"].keys())
    primary_set = set(primary_syms)
    alt_set = set(alt_syms)

    canonical_markers: list[str] = []
    seen_markers = set(primary_syms) | set(alt_syms)
    for stage_name in CANONICAL_BCELL_STAGES:
        pos_markers = atlas_data["stages"][stage_name]["canonical_markers"].get("positive", [])
        for marker in pos_markers:
            if marker not in seen_markers:
                canonical_markers.append(marker)
                seen_markers.add(marker)

    def _classify_gene(symbol: str) -> dict[str, Any]:
        if symbol in primary_set:
            return {
                "gene_symbol": symbol,
                "target_tier": "primary_reference",
                "is_cart_surface_target": True,
            }
        if symbol in alt_set:
            return {
                "gene_symbol": symbol,
                "target_tier": "alternative_surface_candidate",
                "is_cart_surface_target": True,
            }
        if symbol in seen_markers:
            return {
                "gene_symbol": symbol,
                "target_tier": "canonical_developmental_marker",
                "is_cart_surface_target": False,
            }
        return {
            "gene_symbol": symbol,
            "target_tier": "custom_marker",
            "is_cart_surface_target": False,
        }

    if genes is not None:
        deduped_custom: list[str] = []
        seen_custom: set[str] = set()
        for gene in genes:
            cleaned = str(gene).strip()
            if not cleaned:
                raise ValueError("Gene panel cannot contain empty gene symbols.")
            if cleaned not in seen_custom:
                deduped_custom.append(cleaned)
                seen_custom.add(cleaned)
        if not deduped_custom:
            raise ValueError("Requested gene list is empty.")
        return [_classify_gene(sym) for sym in deduped_custom]

    ordered = primary_syms + alt_syms + canonical_markers
    return [_classify_gene(sym) for sym in ordered]


def _extract_matrix_array(matrix: Any) -> np.ndarray:
    """Convert dense or scipy.sparse matrices to a 2D float numpy array."""
    if hasattr(matrix, "toarray"):
        return np.asarray(matrix.toarray(), dtype=float)
    return np.asarray(matrix, dtype=float)


def normalize_input_data(
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    genes: Sequence[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame | None]:
    """
    Normalize either an AnnData object, an .h5ad file path, or an (expression_df, metadata_df)
    pair into aligned (expression_df, metadata_df, embedded_surface_df).
    """
    has_adata = adata is not None
    has_h5ad = h5ad_path is not None
    has_dfs = (expression_df is not None) or (metadata_df is not None)

    mode_count = int(has_adata) + int(has_h5ad) + int(has_dfs)
    if mode_count != 1:
        raise ValueError(
            "Provide exactly one input mode: 'adata', 'h5ad_path', or both 'expression_df' and 'metadata_df'."
        )

    embedded_surface_df: pd.DataFrame | None = None

    if has_h5ad:
        if ad is None:
            raise ImportError(
                "anndata is required to load .h5ad files; install anndata or pass DataFrames."
            )
        h5ad = Path(h5ad_path)
        if not h5ad.exists():
            raise FileNotFoundError(f"Input .h5ad file not found: {h5ad}")
        adata = ad.read_h5ad(h5ad)
        has_adata = True

    if has_adata:
        if adata.n_obs == 0 or adata.n_vars == 0:
            raise ValueError("Input AnnData object has zero cells or zero genes.")
        if layer is not None:
            if layer not in adata.layers:
                raise ValueError(f"Requested layer '{layer}' not found in AnnData.layers.")
            raw_mat = adata.layers[layer]
        else:
            raw_mat = adata.X
        var_names = pd.Index(adata.var_names.astype(str))
        if genes is not None:
            requested_set = {str(g).strip() for g in genes if str(g).strip()}
            keep_indices = [idx for idx, name in enumerate(var_names) if name in requested_set]
            keep_cols = var_names[keep_indices]
            raw_mat = (
                raw_mat[:, keep_indices]
                if keep_indices
                else np.empty((adata.n_obs, 0), dtype=float)
            )
        else:
            keep_cols = var_names
        arr = _extract_matrix_array(raw_mat)
        expr = pd.DataFrame(
            arr,
            index=pd.Index(adata.obs_names.astype(str)),
            columns=keep_cols,
        )
        meta = adata.obs.copy()
        meta.index = meta.index.astype(str)

        if "protein" in adata.obsm and isinstance(adata.obsm["protein"], pd.DataFrame):
            embedded_surface_df = adata.obsm["protein"].copy()
            embedded_surface_df.index = embedded_surface_df.index.astype(str)
        return expr, meta, embedded_surface_df

    if expression_df is None or metadata_df is None:
        raise ValueError("Both 'expression_df' and 'metadata_df' must be provided together.")
    if expression_df.empty or metadata_df.empty:
        raise ValueError("Input 'expression_df' and 'metadata_df' must be non-empty.")

    expr = expression_df.copy()
    meta = metadata_df.copy()
    expr.index = expr.index.astype(str)
    meta.index = meta.index.astype(str)

    if not expr.index.equals(meta.index):
        if set(expr.index) != set(meta.index) or len(expr.index) != len(meta.index):
            raise ValueError(
                "Cell indices of expression_df and metadata_df do not match."
            )
        meta = meta.loc[expr.index]

    return expr, meta, None


def validate_and_filter_metadata(
    metadata_df: pd.DataFrame,
    stage_col: str = "bcell_stage",
    donor_col: str = "donor_id",
    tissue_col: str = "tissue_origin",
    unknown_stage_policy: str = "raise",
    config_dir: Path | str | None = None,
) -> tuple[pd.DataFrame, dict[str, Any], list[str]]:
    """
    Validate explicit published stage annotations, donor IDs, and tissue origins against
    config/bcell_atlas_markers.yaml. Never invents or infers missing stage labels.
    """
    if unknown_stage_policy not in {"raise", "exclude"}:
        raise ValueError(
            f"Invalid unknown_stage_policy '{unknown_stage_policy}'; expected 'raise' or 'exclude'."
        )

    atlas_data = load_bcell_atlas(config_dir=config_dir)
    topo_order = validate_bcell_atlas_graph(atlas_data=atlas_data, config_dir=config_dir)
    valid_stages = set(CANONICAL_BCELL_STAGES)

    for required_col in (stage_col, donor_col, tissue_col):
        if required_col not in metadata_df.columns:
            raise ValueError(
                f"Required metadata column '{required_col}' is missing. "
                f"Available columns: {list(metadata_df.columns)}."
            )

    meta = metadata_df.copy()
    for required_meta_col in (donor_col, tissue_col):
        col_vals = meta[required_meta_col]
        is_missing = col_vals.isna() | (col_vals.astype(str).str.strip() == "")
        if is_missing.any():
            raise ValueError(
                f"Metadata column '{required_meta_col}' contains {int(is_missing.sum())} "
                "missing or empty values; explicit donor and tissue annotations are mandatory."
            )

    stage_raw = meta[stage_col]
    stage_is_missing = stage_raw.isna() | (stage_raw.astype(str).str.strip() == "")
    stage_clean = stage_raw.where(~stage_is_missing, other="<MISSING>").astype(str).str.strip()
    is_valid_stage = (~stage_is_missing) & stage_clean.isin(valid_stages)

    excluded_counts: dict[str, int] = {}
    if not is_valid_stage.all():
        invalid_labels = stage_clean.loc[~is_valid_stage]
        excluded_counts = {
            str(label): int(cnt) for label, cnt in invalid_labels.value_counts().items()
        }
        if unknown_stage_policy == "raise":
            raise ValueError(
                f"Unrecognized or missing B-cell stage annotations in '{stage_col}': "
                f"{excluded_counts}. Stage labels are never invented; fix annotations or pass "
                "unknown_stage_policy='exclude'."
            )
        meta = meta.loc[is_valid_stage].copy()

    if meta.empty:
        raise ValueError("Zero cells remain after validating B-cell stage annotations.")

    meta[stage_col] = meta[stage_col].astype(str).str.strip()
    meta[donor_col] = meta[donor_col].astype(str).str.strip()
    meta[tissue_col] = meta[tissue_col].astype(str).map(normalize_tissue_name)

    excluded_log = {
        "excluded_cell_count": int(sum(excluded_counts.values())),
        "excluded_stage_counts": excluded_counts,
    }
    return meta, excluded_log, topo_order


def _align_surface_protein_df(
    surface_protein_df: pd.DataFrame | None,
    cell_index: pd.Index,
) -> pd.DataFrame | None:
    if surface_protein_df is None:
        return None
    surf = surface_protein_df.copy()
    surf.index = surf.index.astype(str)
    missing_cells = set(cell_index.astype(str)) - set(surf.index)
    if missing_cells:
        raise ValueError(
            f"surface_protein_df is missing {len(missing_cells)} cell IDs present in expression data."
        )
    return surf.loc[cell_index.astype(str)]


def profile_bcell_development(
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    stage_col: str = "bcell_stage",
    donor_col: str = "donor_id",
    tissue_col: str = "tissue_origin",
    layer: str | None = None,
    genes: list[str] | None = None,
    expr_threshold: float = 0.0,
    unknown_stage_policy: str = "raise",
    surface_protein_df: pd.DataFrame | None = None,
    surface_protein_annotations: dict[str, Any] | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """
    Compute donor-aware, tissue-stratified RNA expression metrics across the 12 normal
    human B-cell developmental stages while keeping surface protein measurements strictly separate.
    """
    atlas_data = load_bcell_atlas(config_dir=config_dir)
    gene_panel = build_atlas_gene_panel(genes=genes, config_dir=config_dir)
    panel_symbols = [g["gene_symbol"] for g in gene_panel]

    expr_df, meta_raw, embedded_surface_df = normalize_input_data(
        adata=adata,
        h5ad_path=h5ad_path,
        expression_df=expression_df,
        metadata_df=metadata_df,
        layer=layer,
        genes=panel_symbols,
    )

    valid_meta, excluded_log, topo_order = validate_and_filter_metadata(
        meta_raw,
        stage_col=stage_col,
        donor_col=donor_col,
        tissue_col=tissue_col,
        unknown_stage_policy=unknown_stage_policy,
        config_dir=config_dir,
    )

    expr_filtered = expr_df.loc[valid_meta.index]
    resolved_surface = surface_protein_df if surface_protein_df is not None else embedded_surface_df
    aligned_surface = _align_surface_protein_df(resolved_surface, valid_meta.index)

    stage_order_map = {stage: idx for idx, stage in enumerate(CANONICAL_BCELL_STAGES, start=1)}

    annotations_map = surface_protein_annotations or {}
    donor_rows: list[dict[str, Any]] = []

    grouped_meta = valid_meta.groupby([tissue_col, stage_col, donor_col], sort=False)
    for (tissue_name, stage_name, donor_id), group_df in grouped_meta:
        cell_ids = group_df.index
        compartment = map_tissue_to_compartment(tissue_name)
        n_cells = int(len(cell_ids))
        stage_order = stage_order_map[stage_name]

        for gene_meta in gene_panel:
            gene = gene_meta["gene_symbol"]
            if gene in expr_filtered.columns:
                vals = pd.to_numeric(expr_filtered.loc[cell_ids, gene], errors="coerce").to_numpy(dtype=float)
                if np.isnan(vals).any():
                    raise ValueError(
                        f"Gene '{gene}' contains NaN expression values in stage '{stage_name}', donor '{donor_id}'."
                    )
                gene_status = "measured"
                rna_mean = float(np.mean(vals))
                rna_pct = float(np.mean(vals > expr_threshold) * 100.0)
            else:
                gene_status = "missing_in_dataset"
                rna_mean = np.nan
                rna_pct = np.nan

            if aligned_surface is not None and gene in aligned_surface.columns:
                surf_vals = pd.to_numeric(
                    aligned_surface.loc[cell_ids, gene], errors="coerce"
                ).to_numpy(dtype=float)
                surf_val: Any = float(np.nanmean(surf_vals))
                surf_source = "cite_seq_adt"
            elif gene in annotations_map:
                surf_val = annotations_map[gene]
                surf_source = "curated_annotation"
            else:
                surf_val = UNAVAILABLE_SURFACE_PROTEIN
                surf_source = UNAVAILABLE_SURFACE_PROTEIN

            donor_rows.append(
                {
                    "tissue_origin": tissue_name,
                    "anatomical_compartment": compartment,
                    "stage": stage_name,
                    "stage_order": stage_order,
                    "donor_id": donor_id,
                    "gene_symbol": gene,
                    "target_tier": gene_meta["target_tier"],
                    "is_cart_surface_target": gene_meta["is_cart_surface_target"],
                    "cell_count": n_cells,
                    "gene_presence_status": gene_status,
                    "rna_mean_expression": rna_mean,
                    "rna_pct_expressing": rna_pct,
                    "surface_protein_abundance": surf_val,
                    "surface_protein_source": surf_source,
                }
            )

    donor_metrics_df = pd.DataFrame(donor_rows)
    donor_metrics_df = donor_metrics_df.sort_values(
        ["anatomical_compartment", "tissue_origin", "stage_order", "donor_id", "gene_symbol"],
        kind="mergesort",
    ).reset_index(drop=True)

    # Aggregate at the donor level (equal weight per donor, never cell-pooled)
    summary_rows: list[dict[str, Any]] = []
    summary_group_cols = [
        "tissue_origin",
        "anatomical_compartment",
        "stage",
        "stage_order",
        "gene_symbol",
        "target_tier",
        "is_cart_surface_target",
        "gene_presence_status",
        "surface_protein_source",
    ]
    for keys, grp in donor_metrics_df.groupby(summary_group_cols, sort=False):
        (
            tissue_name,
            compartment,
            stage_name,
            stage_order,
            gene,
            target_tier,
            is_cart_target,
            gene_status,
            surf_source,
        ) = keys

        if gene_status == "measured":
            mean_expr = float(grp["rna_mean_expression"].mean())
            median_expr = float(grp["rna_mean_expression"].median())
            mean_pct = float(grp["rna_pct_expressing"].mean())
            median_pct = float(grp["rna_pct_expressing"].median())
        else:
            mean_expr = np.nan
            median_expr = np.nan
            mean_pct = np.nan
            median_pct = np.nan

        if surf_source == "cite_seq_adt":
            surf_summary: Any = float(
                pd.to_numeric(grp["surface_protein_abundance"], errors="coerce").mean()
            )
        elif surf_source == "curated_annotation":
            surf_summary = grp["surface_protein_abundance"].iloc[0]
        else:
            surf_summary = UNAVAILABLE_SURFACE_PROTEIN

        summary_rows.append(
            {
                "tissue_origin": tissue_name,
                "anatomical_compartment": compartment,
                "stage": stage_name,
                "stage_order": int(stage_order),
                "sampling_status": "sampled",
                "gene_symbol": gene,
                "target_tier": target_tier,
                "is_cart_surface_target": bool(is_cart_target),
                "gene_presence_status": gene_status,
                "donor_count": int(grp["donor_id"].nunique()),
                "cell_count": int(grp["cell_count"].sum()),
                "rna_mean_expression": mean_expr,
                "rna_median_expression": median_expr,
                "rna_pct_expressing": mean_pct,
                "rna_median_pct_expressing": median_pct,
                "surface_protein_abundance": surf_summary,
                "surface_protein_source": surf_source,
            }
        )

    sampled_stages_set = set(valid_meta[stage_col].unique())
    sampled_stages = [s for s in CANONICAL_BCELL_STAGES if s in sampled_stages_set]
    unsampled_stages = [s for s in CANONICAL_BCELL_STAGES if s not in sampled_stages_set]

    for stage_name in unsampled_stages:
        stage_compartment = map_tissue_to_compartment(
            atlas_data["stages"][stage_name]["compartment"]
        )
        for gene_meta in gene_panel:
            summary_rows.append(
                {
                    "tissue_origin": NOT_SAMPLED_STATUS,
                    "anatomical_compartment": stage_compartment,
                    "stage": stage_name,
                    "stage_order": stage_order_map[stage_name],
                    "sampling_status": NOT_SAMPLED_STATUS,
                    "gene_symbol": gene_meta["gene_symbol"],
                    "target_tier": gene_meta["target_tier"],
                    "is_cart_surface_target": gene_meta["is_cart_surface_target"],
                    "gene_presence_status": "not_evaluated_unsampled_stage",
                    "donor_count": 0,
                    "cell_count": 0,
                    "rna_mean_expression": np.nan,
                    "rna_median_expression": np.nan,
                    "rna_pct_expressing": np.nan,
                    "rna_median_pct_expressing": np.nan,
                    "surface_protein_abundance": UNAVAILABLE_SURFACE_PROTEIN,
                    "surface_protein_source": UNAVAILABLE_SURFACE_PROTEIN,
                }
            )

    summary_df = pd.DataFrame(summary_rows)
    summary_df = summary_df.sort_values(
        ["stage_order", "anatomical_compartment", "tissue_origin", "gene_symbol"],
        kind="mergesort",
    ).reset_index(drop=True)

    return {
        "summary_df": summary_df,
        "donor_metrics_df": donor_metrics_df,
        "sampled_stages": sampled_stages,
        "unsampled_stages": unsampled_stages,
        "excluded_cells": excluded_log,
        "tissues_sampled": sorted(valid_meta[tissue_col].unique().tolist()),
        "atlas_topo_order": topo_order,
    }


def run_bcell_development_atlas(
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    stage_col: str = "bcell_stage",
    donor_col: str = "donor_id",
    tissue_col: str = "tissue_origin",
    layer: str | None = None,
    genes: list[str] | None = None,
    expr_threshold: float = 0.0,
    unknown_stage_policy: str = "raise",
    surface_protein_df: pd.DataFrame | None = None,
    surface_protein_annotations: dict[str, Any] | None = None,
    config_dir: Path | str | None = None,
    output_tables_dir: Path | str = DEFAULT_TABLES_DIR,
    provenance_path: Path | str | None = None,
    dataset_accessions: list[str] | None = None,
    input_files: list[Path | str] | None = None,
    generate_figure: bool = False,
    figure_path: Path | str | None = None,
) -> dict[str, Any]:
    """
    Execute the full Phase 2 normal human B-cell developmental reference profiler,
    write CSV tables and provenance logs, and optionally generate Figure 4.
    """
    results = profile_bcell_development(
        adata=adata,
        h5ad_path=h5ad_path,
        expression_df=expression_df,
        metadata_df=metadata_df,
        stage_col=stage_col,
        donor_col=donor_col,
        tissue_col=tissue_col,
        layer=layer,
        genes=genes,
        expr_threshold=expr_threshold,
        unknown_stage_policy=unknown_stage_policy,
        surface_protein_df=surface_protein_df,
        surface_protein_annotations=surface_protein_annotations,
        config_dir=config_dir,
    )

    tables_dir = Path(output_tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    summary_path = tables_dir / DEFAULT_SUMMARY_FILENAME
    donor_metrics_path = tables_dir / DEFAULT_DONOR_METRICS_FILENAME
    prov_out = Path(provenance_path) if provenance_path is not None else tables_dir / DEFAULT_PROVENANCE_FILENAME

    results["summary_df"].to_csv(summary_path, index=False)
    results["donor_metrics_df"].to_csv(donor_metrics_path, index=False)

    cfg_dir = Path(config_dir) if config_dir is not None else DEFAULT_CONFIG_DIR
    resolved_inputs = list(input_files or [])
    if h5ad_path is not None and str(h5ad_path) not in {str(p) for p in resolved_inputs}:
        resolved_inputs.append(h5ad_path)

    provenance_record = record_analysis_provenance(
        analysis_name="bcell_development_reference_atlas",
        output_path=prov_out,
        input_files=resolved_inputs,
        config_files=[
            cfg_dir / "target_panels.yaml",
            cfg_dir / "bcell_atlas_markers.yaml",
        ],
        parameters={
            "stage_col": stage_col,
            "donor_col": donor_col,
            "tissue_col": tissue_col,
            "layer": layer,
            "expr_threshold": expr_threshold,
            "unknown_stage_policy": unknown_stage_policy,
            "tissues_sampled": results["tissues_sampled"],
        },
        datasets=dataset_accessions or [],
        extra_metadata={
            "sampled_stages": results["sampled_stages"],
            "unsampled_stages": results["unsampled_stages"],
            "excluded_cells": results["excluded_cells"],
            "summary_csv": str(summary_path),
            "donor_metrics_csv": str(donor_metrics_path),
        },
    )

    rendered_figure_path: Path | None = None
    if generate_figure:
        from src.visualize import plot_bcell_development_atlas

        fig_out = (
            Path(figure_path)
            if figure_path is not None
            else DEFAULT_FIGURES_DIR / DEFAULT_ATLAS_FIGURE_FILENAME
        )
        rendered_figure_path = plot_bcell_development_atlas(
            results["summary_df"],
            output_path=fig_out,
            genes=genes,
        )

    return {
        **results,
        "summary_path": summary_path,
        "donor_metrics_path": donor_metrics_path,
        "provenance_path": prov_out,
        "provenance_record": provenance_record,
        "figure_path": rendered_figure_path,
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments for the Phase 2 normal human B-cell developmental atlas."""
    parser = argparse.ArgumentParser(
        description="Profile normal human B-cell developmental stages (12-stage branched atlas) from .h5ad."
    )
    parser.add_argument(
        "--h5ad",
        required=True,
        help="Path to input single-cell .h5ad file containing published B-cell stage annotations.",
    )
    parser.add_argument(
        "--stage-col",
        default="bcell_stage",
        help="adata.obs column containing canonical B-cell stage annotations (default: bcell_stage).",
    )
    parser.add_argument(
        "--donor-col",
        default="donor_id",
        help="adata.obs column containing donor identifiers (default: donor_id).",
    )
    parser.add_argument(
        "--tissue-col",
        default="tissue_origin",
        help="adata.obs column containing tissue origin labels (default: tissue_origin).",
    )
    parser.add_argument(
        "--layer",
        default=None,
        help="Optional AnnData layer name to quantify instead of adata.X.",
    )
    parser.add_argument(
        "--expr-threshold",
        type=float,
        default=0.0,
        help="Minimum expression threshold to count a cell as expressing a gene (default: 0.0).",
    )
    parser.add_argument(
        "--unknown-stage-policy",
        choices=["raise", "exclude"],
        default="raise",
        help="Policy for unrecognized or missing stage labels (default: raise).",
    )
    parser.add_argument(
        "--dataset-accession",
        action="append",
        dest="dataset_accessions",
        default=[],
        help="Dataset accession ID(s) recorded in provenance metadata (repeatable).",
    )
    parser.add_argument(
        "--output-tables-dir",
        default=str(DEFAULT_TABLES_DIR),
        help="Directory for output CSV tables and provenance JSON.",
    )
    parser.add_argument(
        "--generate-figure",
        action="store_true",
        help="Render the 300 DPI branched B-cell development atlas dotplot.",
    )
    parser.add_argument(
        "--figure-path",
        default=str(DEFAULT_FIGURES_DIR / DEFAULT_ATLAS_FIGURE_FILENAME),
        help="Output path for the atlas dotplot PNG when --generate-figure is set.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    res = run_bcell_development_atlas(
        h5ad_path=args.h5ad,
        stage_col=args.stage_col,
        donor_col=args.donor_col,
        tissue_col=args.tissue_col,
        layer=args.layer,
        expr_threshold=args.expr_threshold,
        unknown_stage_policy=args.unknown_stage_policy,
        dataset_accessions=args.dataset_accessions,
        output_tables_dir=args.output_tables_dir,
        generate_figure=args.generate_figure,
        figure_path=args.figure_path,
    )
    print(f"[OK] Atlas summary saved: {res['summary_path']}")
    print(f"[OK] Donor metrics saved: {res['donor_metrics_path']}")
    print(f"[OK] Provenance saved: {res['provenance_path']}")
    if res["figure_path"] is not None:
        print(f"[OK] Atlas figure saved: {res['figure_path']}")


if __name__ == "__main__":
    main()
