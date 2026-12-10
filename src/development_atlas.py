"""Branched 12-stage normal human B-cell developmental reference profiler for CARTAtlas.

Strictly scoped to CD19, MS4A1 (CD20), and CD22.
Separates developmental profiles by source_dataset, developmental stage, tissue_origin,
donor_id, and age_group; never pools fetal bone marrow and tonsil into one unqualified trajectory;
never treats a single or pooled donor as a population-level statistical estimate; and keeps
measured CITE-seq surface protein strictly separate from RNA expression and curated literature notes.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys
from typing import Any, Sequence

import numpy as np
import pandas as pd
import yaml

try:
    import anndata as ad
except ImportError:  # pragma: no cover - optional fallback for DataFrame-only environments
    ad = None

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.panels import (  # noqa: E402
    APPROVED_TARGET_GENES,
    CANONICAL_BCELL_STAGES,
    DEFAULT_CONFIG_DIR,
    load_bcell_atlas,
    load_target_panels,
    validate_bcell_atlas_graph,
    validate_cart_target_candidate,
)
from src.provenance import load_dataset_manifest, record_analysis_provenance  # noqa: E402
from src.qc.data_contract import validate_data_contract  # noqa: E402


DEFAULT_TABLES_DIR = PROJECT_ROOT / "results" / "tables"
DEFAULT_FIGURES_DIR = PROJECT_ROOT / "results" / "figures"
DEFAULT_SUMMARY_FILENAME = "bcell_development_atlas_summary.csv"
DEFAULT_DONOR_METRICS_FILENAME = "bcell_development_donor_metrics.csv"
DEFAULT_PROVENANCE_FILENAME = "bcell_development_atlas_provenance.json"
DEFAULT_ATLAS_FIGURE_FILENAME = "04_bcell_development_atlas.png"
DEFAULT_NORMAL_ATLAS_MANIFEST_PATH = PROJECT_ROOT / "config" / "normal_bcell_atlas_manifest.yaml"
DEFAULT_PHASE9C_OUTPUT_DIR = PROJECT_ROOT / "results" / "phase9c_normal_bcell_atlas"
APPROVED_ADT_TARGETS = ("CD19", "CD20", "CD22")

UNAVAILABLE_SURFACE_PROTEIN = "unavailable_in_dataset"
NOT_SAMPLED_STATUS = "not_sampled_in_dataset"
ADT_NOT_MEASURED_STATUS = "not_measured_in_dataset"

JARDINE_STAGE_MAP: dict[str, str] = {
    "pre pro B progenitor": "Pre-Pro-B",
    "pro B progenitor": "Pro-B",
    "pre B progenitor": "Pre-B (unsplit)",
    "immature B cell": "Immature B",
    "naive B cell": "Mature Naive B",
}

KING_STAGE_MAP: dict[str, str] = {
    "Naive": "Mature Naive B",
    "Activated": "Activated B",
    "preGC": "Pre-GC",
    "GC": "Germinal Center B",
    "DZ GC": "Germinal Center B",
    "LZ GC": "Germinal Center B",
    "Cycling": "Germinal Center B",
    "FCRL2/3high GC": "Germinal Center B",
    "MBC": "Memory B",
    "MBC FCRL4+": "Memory B",
    "prePB": "Pre-PB",
    "Plasmablast": "Plasmablast",
}

JARDINE_STAGE_CROSSWALK: dict[str, dict[str, Any]] = {
    "pre pro B progenitor": {
        "canonical_stage": "Pre-Pro-B",
        "stage_order": 1,
        "mapping_status": "dataset_specific",
        "mapping_confidence": "high",
        "rationale": "Earliest fetal BM B-lineage progenitor; retained as dataset-specific Pre-Pro-B rather than dropping.",
    },
    "pro B progenitor": {
        "canonical_stage": "Pro-B",
        "stage_order": 2,
        "mapping_status": "canonical_mapped",
        "mapping_confidence": "high",
        "rationale": "Direct 1:1 source label mapping to canonical Pro-B.",
    },
    "pre B progenitor": {
        "canonical_stage": "Pre-B (unsplit)",
        "stage_order": 3,
        "mapping_status": "dataset_specific_unsplit",
        "mapping_confidence": "medium",
        "rationale": "Source does not split Large vs. Small Pre-B; preserved as unsplit Pre-B.",
    },
    "immature B cell": {
        "canonical_stage": "Immature B",
        "stage_order": 4,
        "mapping_status": "canonical_mapped",
        "mapping_confidence": "high",
        "rationale": "Direct 1:1 source label mapping to canonical Immature B.",
    },
    "naive B cell": {
        "canonical_stage": "Mature Naive B",
        "stage_order": 5,
        "mapping_status": "canonical_mapped_cross_tissue",
        "mapping_confidence": "medium",
        "rationale": "Maps conceptually to Mature Naive B; fetal BM context must remain separated from pediatric tonsil.",
    },
}

KING_STAGE_CROSSWALK: dict[str, dict[str, Any]] = {
    "Naive": {
        "canonical_stage": "Mature Naive B",
        "stage_order": 1,
        "mapping_status": "canonical_mapped",
        "mapping_confidence": "high",
        "rationale": "Direct pediatric tonsil naive B-cell label.",
    },
    "Activated": {
        "canonical_stage": "Activated B",
        "stage_order": 2,
        "mapping_status": "canonical_mapped",
        "mapping_confidence": "high",
        "rationale": "Direct tonsil activated B-cell label.",
    },
    "preGC": {
        "canonical_stage": "Pre-GC",
        "stage_order": 3,
        "mapping_status": "dataset_specific",
        "mapping_confidence": "high",
        "rationale": "Distinct tonsillar pre-germinal center transition; preserved rather than dropping.",
    },
    "GC": {
        "canonical_stage": "Germinal Center B",
        "stage_order": 4,
        "mapping_status": "canonical_mapped_grouped",
        "mapping_confidence": "high",
        "rationale": "Tonsil germinal center B cell grouped under Germinal Center B with original label preserved.",
    },
    "DZ GC": {
        "canonical_stage": "Germinal Center B",
        "stage_order": 4,
        "mapping_status": "canonical_mapped_grouped",
        "mapping_confidence": "high",
        "rationale": "Dark-zone germinal center B cell grouped under Germinal Center B with original label preserved.",
    },
    "LZ GC": {
        "canonical_stage": "Germinal Center B",
        "stage_order": 4,
        "mapping_status": "canonical_mapped_grouped",
        "mapping_confidence": "high",
        "rationale": "Light-zone germinal center B cell grouped under Germinal Center B with original label preserved.",
    },
    "Cycling": {
        "canonical_stage": "Germinal Center B",
        "stage_order": 4,
        "mapping_status": "canonical_mapped_grouped",
        "mapping_confidence": "high",
        "rationale": "Cycling germinal center B cell grouped under Germinal Center B with original label preserved.",
    },
    "FCRL2/3high GC": {
        "canonical_stage": "Germinal Center B",
        "stage_order": 4,
        "mapping_status": "canonical_mapped_grouped",
        "mapping_confidence": "high",
        "rationale": "FCRL2/3high germinal center B cell grouped under Germinal Center B with original label preserved.",
    },
    "MBC": {
        "canonical_stage": "Memory B",
        "stage_order": 5,
        "mapping_status": "canonical_mapped_grouped",
        "mapping_confidence": "high",
        "rationale": "Memory B cell grouped under Memory B with original label preserved.",
    },
    "MBC FCRL4+": {
        "canonical_stage": "Memory B",
        "stage_order": 5,
        "mapping_status": "canonical_mapped_grouped",
        "mapping_confidence": "high",
        "rationale": "FCRL4+ memory B cell grouped under Memory B with original label preserved.",
    },
    "prePB": {
        "canonical_stage": "Pre-PB",
        "stage_order": 6,
        "mapping_status": "dataset_specific",
        "mapping_confidence": "high",
        "rationale": "Distinct tonsillar pre-plasmablast transition; preserved rather than dropping.",
    },
    "Plasmablast": {
        "canonical_stage": "Plasmablast",
        "stage_order": 7,
        "mapping_status": "canonical_mapped",
        "mapping_confidence": "high",
        "rationale": "Direct tonsil plasmablast label.",
    },
}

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
    """Assemble the ordered gene panel strictly across CD19, MS4A1, and CD22."""
    load_target_panels(config_dir=config_dir)
    load_bcell_atlas(config_dir=config_dir)

    if genes is not None:
        deduped_custom: list[str] = []
        seen_custom: set[str] = set()
        for gene in genes:
            cleaned = str(gene).strip()
            if not cleaned:
                raise ValueError("Gene panel cannot contain empty gene symbols.")
            rec = validate_cart_target_candidate(cleaned, config_dir=config_dir)
            canon = str(rec["gene_symbol"])
            if canon not in seen_custom:
                deduped_custom.append(canon)
                seen_custom.add(canon)
        if not deduped_custom:
            raise ValueError("Requested gene list is empty.")
        return [
            {
                "gene_symbol": sym,
                "target_tier": "primary_reference",
                "is_cart_surface_target": True,
            }
            for sym in deduped_custom
        ]

    return [
        {
            "gene_symbol": sym,
            "target_tier": "primary_reference",
            "is_cart_surface_target": True,
        }
        for sym in APPROVED_TARGET_GENES
    ]


def _extract_matrix_array(matrix: Any) -> np.ndarray:
    """Convert dense or scipy.sparse matrices to a 2D float numpy array."""
    if hasattr(matrix, "toarray"):
        return np.asarray(matrix.toarray(), dtype=float)
    return np.asarray(matrix, dtype=float)


def _extract_embedded_adt(adata: Any) -> pd.DataFrame | None:
    """Extract CITE-seq ADT surface protein matrix only when genuinely present in AnnData."""
    for key in ("protein", "adt"):
        if key in adata.obsm and isinstance(adata.obsm[key], pd.DataFrame):
            df = adata.obsm[key].copy()
            df.index = df.index.astype(str)
            if not df.empty and df.shape[1] > 0:
                return df
    return None


def normalize_input_data(
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    genes: Sequence[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame | None]:
    """Normalize AnnData, .h5ad, or DataFrame inputs into aligned (expr_df, meta_df, adt_df)."""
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
        # Also resolve by var['feature_name'] if var_names are Ensembl IDs
        feature_map: dict[str, int] = {name: idx for idx, name in enumerate(var_names)}
        if "feature_name" in adata.var.columns:
            for idx, sym in enumerate(adata.var["feature_name"].astype(str)):
                if sym not in feature_map:
                    feature_map[sym] = idx

        if genes is not None:
            keep_pairs: list[tuple[int, str]] = []
            for g in genes:
                cleaned = str(g).strip()
                if cleaned and cleaned in feature_map:
                    keep_pairs.append((feature_map[cleaned], cleaned))
            keep_indices = [pair[0] for pair in keep_pairs]
            keep_cols = pd.Index([pair[1] for pair in keep_pairs])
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
        embedded_surface_df = _extract_embedded_adt(adata)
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
            raise ValueError("Cell indices of expression_df and metadata_df do not match.")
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
    """Validate explicit published stage annotations, donor IDs, and tissue origins."""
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
    dataset_col: str | None = "source_dataset",
    age_group_col: str | None = "age_group",
    source_dataset: str | None = None,
    age_group: str | None = None,
    dataset_limitations: str | None = None,
    layer: str | None = None,
    genes: list[str] | None = None,
    expr_threshold: float = 0.0,
    unknown_stage_policy: str = "raise",
    surface_protein_df: pd.DataFrame | None = None,
    surface_protein_annotations: dict[str, Any] | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Compute donor-aware RNA expression and strictly separate CITE-seq surface protein metrics
    across canonical B-cell stages stratified by source_dataset, tissue, donor, and age_group.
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

    # Resolve source_dataset and age_group strictly without cross-cohort pooling
    if dataset_col and dataset_col in valid_meta.columns:
        valid_meta["_source_dataset"] = (
            valid_meta[dataset_col].astype("object").fillna("unspecified_dataset").astype(str).str.strip()
        )
    elif "study_id" in valid_meta.columns:
        valid_meta["_source_dataset"] = (
            valid_meta["study_id"].astype("object").fillna("unspecified_dataset").astype(str).str.strip()
        )
    elif source_dataset:
        valid_meta["_source_dataset"] = str(source_dataset).strip()
    else:
        valid_meta["_source_dataset"] = "unspecified_dataset"

    if age_group_col and age_group_col in valid_meta.columns:
        valid_meta["_age_group"] = (
            valid_meta[age_group_col].astype("object").fillna("not_reported_in_dataset").astype(str).str.strip()
        )
    elif "development_stage" in valid_meta.columns:
        valid_meta["_age_group"] = (
            valid_meta["development_stage"].astype("object").fillna("not_reported_in_dataset").astype(str).str.strip()
        )
    elif age_group:
        valid_meta["_age_group"] = str(age_group).strip()
    else:
        valid_meta["_age_group"] = "not_reported_in_dataset"

    expr_filtered = expr_df.loc[valid_meta.index]
    resolved_surface = surface_protein_df if surface_protein_df is not None else embedded_surface_df
    aligned_surface = _align_surface_protein_df(resolved_surface, valid_meta.index)

    stage_order_map = {stage: idx for idx, stage in enumerate(CANONICAL_BCELL_STAGES, start=1)}
    annotations_map = surface_protein_annotations or {}
    lim_text = (
        dataset_limitations
        or "Published annotations preserved without cross-tissue trajectory pooling; RNA detection does not prove surface protein abundance."
    )
    donor_rows: list[dict[str, Any]] = []

    has_sorting_fraction = "sorting_fraction" in valid_meta.columns
    if has_sorting_fraction:
        valid_meta["_sorting_fraction"] = (
            valid_meta["sorting_fraction"]
            .astype("object")
            .fillna("unspecified")
            .astype(str)
            .str.strip()
        )
    else:
        valid_meta["_sorting_fraction"] = "not_applicable"

    grouped_meta = valid_meta.groupby(
        ["_source_dataset", tissue_col, "_age_group", "_sorting_fraction", stage_col, donor_col],
        sort=False,
    )
    for (src_ds, tissue_name, age_grp, sort_frac, stage_name, donor_id), group_df in grouped_meta:
        cell_ids = group_df.index
        compartment = map_tissue_to_compartment(tissue_name)
        n_cells = int(len(cell_ids))
        stage_order = stage_order_map[stage_name]
        is_pooled = "pooled" in str(donor_id).lower()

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
                det_cells: Any = int(np.sum(vals > expr_threshold))
                det_frac = float(det_cells / n_cells) if n_cells > 0 else np.nan
                rna_pct = float(det_frac * 100.0) if np.isfinite(det_frac) else np.nan
            else:
                gene_status = "missing_in_dataset"
                rna_mean = np.nan
                det_cells = np.nan
                det_frac = np.nan
                rna_pct = np.nan

            # Strictly CITE-seq ADT ONLY for measured protein; NEVER convert curated literature notes!
            if aligned_surface is not None and gene in aligned_surface.columns:
                surf_vals = pd.to_numeric(aligned_surface.loc[cell_ids, gene], errors="coerce").to_numpy(dtype=float)
                if bool(np.any(np.isfinite(surf_vals))):
                    surf_val: Any = float(np.nanmean(surf_vals))
                    surf_source = "cite_seq_adt"
                    measured_prot_flag = True
                else:
                    surf_val = UNAVAILABLE_SURFACE_PROTEIN
                    surf_source = UNAVAILABLE_SURFACE_PROTEIN
                    measured_prot_flag = False
            else:
                surf_val = UNAVAILABLE_SURFACE_PROTEIN
                surf_source = UNAVAILABLE_SURFACE_PROTEIN
                measured_prot_flag = False

            lit_note = str(annotations_map[gene]) if gene in annotations_map else ""

            donor_rows.append(
                {
                    "source_dataset": str(src_ds),
                    "tissue_origin": str(tissue_name),
                    "anatomical_compartment": str(compartment),
                    "age_group": str(age_grp),
                    "stage": str(stage_name),
                    "stage_order": int(stage_order),
                    "donor_id": str(donor_id),
                    "sorting_fraction": str(sort_frac),
                    "is_pooled_donor": bool(is_pooled),
                    "gene_symbol": gene,
                    "target_tier": gene_meta["target_tier"],
                    "is_cart_surface_target": gene_meta["is_cart_surface_target"],
                    "cell_count": n_cells,
                    "total_cells": n_cells,
                    "detected_cells": det_cells,
                    "fraction_cells_with_detected_transcript": det_frac,
                    "donor_level_detection_fraction": det_frac,
                    "gene_presence_status": gene_status,
                    "rna_mean_expression": rna_mean,
                    "rna_pct_expressing": rna_pct,
                    "measured_protein_available": measured_prot_flag,
                    "surface_protein_abundance": surf_val,
                    "surface_protein_source": surf_source,
                    "curated_literature_note": lit_note,
                    "dataset_limitations": lim_text,
                }
            )

    donor_metrics_df = pd.DataFrame(donor_rows).sort_values(
        ["source_dataset", "anatomical_compartment", "tissue_origin", "age_group", "stage_order", "donor_id", "gene_symbol"],
        kind="mergesort",
    ).reset_index(drop=True)

    summary_rows: list[dict[str, Any]] = []
    summary_group_cols = [
        "source_dataset",
        "tissue_origin",
        "anatomical_compartment",
        "age_group",
        "sorting_fraction",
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
            src_ds,
            tissue_name,
            compartment,
            age_grp,
            sort_frac,
            stage_name,
            stage_order,
            gene,
            target_tier,
            is_cart_target,
            gene_status,
            surf_source,
        ) = keys

        n_donors = int(grp["donor_id"].nunique())
        any_pooled = bool(grp["is_pooled_donor"].any())
        single_or_pooled_warn = bool(n_donors <= 1 or any_pooled)
        stat_scope = (
            "single_donor_or_pooled_descriptive_only"
            if single_or_pooled_warn
            else "multi_donor_descriptive_summary"
        )
        pop_permitted = bool(n_donors >= 3 and not any_pooled)

        if gene_status == "measured":
            mean_expr = float(grp["rna_mean_expression"].mean())
            median_expr = float(grp["rna_mean_expression"].median())
            mean_pct = float(grp["rna_pct_expressing"].mean())
            median_pct = float(grp["rna_pct_expressing"].median())
            det_frac_mean = float(grp["donor_level_detection_fraction"].mean())
            det_total: Any = int(pd.to_numeric(grp["detected_cells"], errors="coerce").sum())
        else:
            mean_expr = np.nan
            median_expr = np.nan
            mean_pct = np.nan
            median_pct = np.nan
            det_frac_mean = np.nan
            det_total = np.nan

        if surf_source == "cite_seq_adt":
            surf_summary: Any = float(
                pd.to_numeric(grp["surface_protein_abundance"], errors="coerce").mean()
            )
            meas_prot = True
        else:
            surf_summary = UNAVAILABLE_SURFACE_PROTEIN
            meas_prot = False

        lit_notes = [n for n in grp["curated_literature_note"].astype(str).unique().tolist() if n]

        summary_rows.append(
            {
                "source_dataset": str(src_ds),
                "tissue_origin": str(tissue_name),
                "anatomical_compartment": str(compartment),
                "age_group": str(age_grp),
                "sorting_fraction": str(sort_frac),
                "stage": str(stage_name),
                "stage_order": int(stage_order),
                "sampling_status": "sampled",
                "gene_symbol": gene,
                "target_tier": target_tier,
                "is_cart_surface_target": bool(is_cart_target),
                "gene_presence_status": gene_status,
                "donor_count": n_donors,
                "is_pooled_donor": any_pooled,
                "single_donor_warning": single_or_pooled_warn,
                "statistical_estimate_scope": stat_scope,
                "population_level_estimate_permitted": pop_permitted,
                "cell_count": int(grp["cell_count"].sum()),
                "total_cells": int(grp["total_cells"].sum()),
                "detected_cells_total": det_total,
                "donor_level_detection_fraction_mean": det_frac_mean,
                "rna_mean_expression": mean_expr,
                "rna_median_expression": median_expr,
                "rna_pct_expressing": mean_pct,
                "rna_median_pct_expressing": median_pct,
                "measured_protein_available": meas_prot,
                "surface_protein_abundance": surf_summary,
                "surface_protein_source": surf_source,
                "curated_literature_note": "; ".join(lit_notes),
                "dataset_limitations": str(grp["dataset_limitations"].iloc[0]),
            }
        )

    # Emit unsampled canonical stages per cohort (source_dataset)
    cohorts = (
        valid_meta[["_source_dataset", "_age_group"]]
        .drop_duplicates()
        .to_records(index=False)
    )
    sampled_by_cohort = (
        valid_meta.groupby("_source_dataset")[stage_col].apply(lambda s: set(s.unique())).to_dict()
    )
    unique_sources = list(sampled_by_cohort.keys())

    for src_ds in unique_sources:
        sampled_set = sampled_by_cohort[src_ds]
        unsampled_for_ds = [s for s in CANONICAL_BCELL_STAGES if s not in sampled_set]
        ds_age = (
            valid_meta.loc[valid_meta["_source_dataset"] == src_ds, "_age_group"].iloc[0]
            if not valid_meta[valid_meta["_source_dataset"] == src_ds].empty
            else "not_reported_in_dataset"
        )
        for stage_name in unsampled_for_ds:
            stage_compartment = map_tissue_to_compartment(
                atlas_data["stages"][stage_name]["compartment"]
            )
            for gene_meta in gene_panel:
                summary_rows.append(
                    {
                        "source_dataset": str(src_ds),
                        "tissue_origin": NOT_SAMPLED_STATUS,
                        "anatomical_compartment": stage_compartment,
                        "age_group": str(ds_age),
                        "sorting_fraction": "not_applicable",
                        "stage": stage_name,
                        "stage_order": stage_order_map[stage_name],
                        "sampling_status": NOT_SAMPLED_STATUS,
                        "gene_symbol": gene_meta["gene_symbol"],
                        "target_tier": gene_meta["target_tier"],
                        "is_cart_surface_target": gene_meta["is_cart_surface_target"],
                        "gene_presence_status": "not_evaluated_unsampled_stage",
                        "donor_count": 0,
                        "is_pooled_donor": False,
                        "single_donor_warning": False,
                        "statistical_estimate_scope": NOT_SAMPLED_STATUS,
                        "population_level_estimate_permitted": False,
                        "cell_count": 0,
                        "total_cells": 0,
                        "detected_cells_total": np.nan,
                        "donor_level_detection_fraction_mean": np.nan,
                        "rna_mean_expression": np.nan,
                        "rna_median_expression": np.nan,
                        "rna_pct_expressing": np.nan,
                        "rna_median_pct_expressing": np.nan,
                        "measured_protein_available": False,
                        "surface_protein_abundance": UNAVAILABLE_SURFACE_PROTEIN,
                        "surface_protein_source": UNAVAILABLE_SURFACE_PROTEIN,
                        "curated_literature_note": "",
                        "dataset_limitations": lim_text,
                    }
                )

    summary_df = pd.DataFrame(summary_rows).sort_values(
        [
            "source_dataset",
            "stage_order",
            "anatomical_compartment",
            "tissue_origin",
            "age_group",
            "sorting_fraction",
            "gene_symbol",
        ],
        kind="mergesort",
    ).reset_index(drop=True)

    # Strictly separated RNA-only and measured-protein-only tables
    rna_cols = [
        "source_dataset",
        "tissue_origin",
        "anatomical_compartment",
        "age_group",
        "sorting_fraction",
        "stage",
        "stage_order",
        "sampling_status",
        "gene_symbol",
        "target_tier",
        "gene_presence_status",
        "donor_count",
        "is_pooled_donor",
        "single_donor_warning",
        "statistical_estimate_scope",
        "population_level_estimate_permitted",
        "total_cells",
        "detected_cells_total",
        "donor_level_detection_fraction_mean",
        "rna_mean_expression",
        "rna_median_expression",
        "rna_pct_expressing",
        "rna_median_pct_expressing",
        "dataset_limitations",
    ]
    protein_cols = [
        "source_dataset",
        "tissue_origin",
        "anatomical_compartment",
        "age_group",
        "sorting_fraction",
        "stage",
        "stage_order",
        "sampling_status",
        "gene_symbol",
        "donor_count",
        "statistical_estimate_scope",
        "measured_protein_available",
        "surface_protein_abundance",
        "surface_protein_source",
        "curated_literature_note",
        "dataset_limitations",
    ]
    rna_summary_df = summary_df[rna_cols].copy()
    protein_summary_df = summary_df[protein_cols].copy()

    sampled_stages_set = set(valid_meta[stage_col].unique())
    sampled_stages = [s for s in CANONICAL_BCELL_STAGES if s in sampled_stages_set]
    unsampled_stages = [s for s in CANONICAL_BCELL_STAGES if s not in sampled_stages_set]

    return {
        "summary_df": summary_df,
        "rna_summary_df": rna_summary_df,
        "protein_summary_df": protein_summary_df,
        "donor_metrics_df": donor_metrics_df,
        "sampled_stages": sampled_stages,
        "unsampled_stages": unsampled_stages,
        "excluded_cells": excluded_log,
        "tissues_sampled": sorted(valid_meta[tissue_col].unique().tolist()),
        "source_datasets": sorted(unique_sources),
        "atlas_topo_order": topo_order,
    }


def evaluate_gse132509_pediatric_reference(
    manifest_path: Path | str | None = None,
) -> pd.DataFrame:
    """Audit GSE132509 contribution to pediatric B-cell development without merging leukemia and controls."""
    manifest = load_dataset_manifest(manifest_path)
    entry = manifest["datasets"]["GSE132509"]
    inclusion = str(entry.get("inclusion_status", "unknown"))
    version = str(entry.get("version", "unknown"))

    rows = [
        {
            "dataset_accession": "GSE132509",
            "cohort_fraction": "healthy_pediatric_PBMMC_controls",
            "n_samples": 3,
            "tissue_origin": "bone_marrow_mononuclear_cells",
            "age_group": "pediatric_healthy_control",
            "inclusion_status": inclusion,
            "data_version": version,
            "developmental_utility": (
                "supplementary_pediatric_pbmmc_reference_mixed_b_monocyte_cluster_without_b_substage_labels"
                if inclusion != "pending_download"
                else "potential_supplementary_pediatric_mature_B_reference_pending_download"
            ),
            "eligible_for_active_trajectory": inclusion == "included",
            "paired_relapse_validation_cohort": False,
            "separation_rule": "Healthy pediatric bone marrow mononuclear cells (PBMMC_1..3, n=6,897 QC cells; Caron et al., Sci Rep 2020 PMID:32415257) strictly separated from leukemia samples; author annotation groups B cells with monocytes ('B cells + Mono') without Pro-B/Pre-B sub-stage labels.",
        },
        {
            "dataset_accession": "GSE132509",
            "cohort_fraction": "pediatric_ALL_diagnosis_samples",
            "n_samples": 8,
            "tissue_origin": "bone_marrow_diagnosis_leukemia",
            "age_group": "pediatric_leukemia",
            "inclusion_status": inclusion,
            "data_version": version,
            "developmental_utility": "excluded_from_normal_bcell_development_atlas",
            "eligible_for_active_trajectory": False,
            "paired_relapse_validation_cohort": False,
            "separation_rule": "Malignant diagnosis-only ALL samples (ETV6-RUNX1, HHD, Pre-T); never merged into normal developmental stages and not a paired relapse cohort.",
        },
    ]
    return pd.DataFrame(rows)


def _slice_reference_h5ad_three_targets(
    h5ad_path: Path,
    *,
    stage_source_col: str,
    stage_map: dict[str, str],
    donor_col: str,
    tissue_name: str,
    source_dataset_label: str,
    age_group_col: str | None = None,
    default_age_group: str = "not_reported_in_dataset",
    donor_prefix: str = "",
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame | None]:
    """Read a reference .h5ad file and extract strictly CD19, MS4A1, CD22 + mapped published stages."""
    adata = ad.read_h5ad(h5ad_path)
    var_names = pd.Index(adata.var_names.astype(str))
    feat_map: dict[str, int] = {name: i for i, name in enumerate(var_names)}
    if "feature_name" in adata.var.columns:
        for i, sym in enumerate(adata.var["feature_name"].astype(str)):
            if sym not in feat_map:
                feat_map[sym] = i

    obs = adata.obs.copy()
    mapped = obs[stage_source_col].astype(str).map(stage_map)
    keep_mask = mapped.notna().to_numpy()
    obs_keep = obs.loc[keep_mask].copy()
    obs_keep["bcell_stage"] = mapped.loc[keep_mask].astype(str)
    obs_keep["source_dataset"] = source_dataset_label
    obs_keep["tissue_origin"] = tissue_name
    obs_keep["donor_id"] = [f"{donor_prefix}{d}" for d in obs_keep[donor_col].astype(str)]
    if age_group_col and age_group_col in obs_keep.columns:
        obs_keep["age_group"] = obs_keep[age_group_col].astype(str)
    else:
        obs_keep["age_group"] = default_age_group

    cols: dict[str, np.ndarray] = {}
    X_sub = adata.X[keep_mask, :]
    for sym in APPROVED_TARGET_GENES:
        if sym in feat_map:
            gi = feat_map[sym]
            col_mat = X_sub[:, gi]
            arr = col_mat.toarray().ravel() if hasattr(col_mat, "toarray") else np.asarray(col_mat).ravel()
            cols[sym] = np.asarray(arr, dtype=float)
    expr_df = pd.DataFrame(cols, index=obs_keep.index.astype(str))
    obs_keep.index = obs_keep.index.astype(str)
    adt_df = _extract_embedded_adt(adata[keep_mask])
    return expr_df, obs_keep, adt_df


def generate_phase6_bcell_development_outputs(
    *,
    raw_ref_dir: Path | None = None,
    processed_dir: Path | None = None,
    output_dir: Path | None = None,
    generate_figure: bool = False,
) -> dict[str, Any]:
    """Run Phase 6 stratified B-cell development pipeline across reconstructed references without pooling."""
    _ = raw_ref_dir  # Legacy raw path retained for signature compatibility; reconstructed H5ADs required (CRIT-02)
    proc_dir = processed_dir or (PROJECT_ROOT / "data" / "processed")
    out_dir = output_dir or DEFAULT_TABLES_DIR
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Jardine et al. 2021 Fetal Bone Marrow B-lineage reconstructed RNA + CITE-seq ADT
    j_path = proc_dir / "jardine2021_fetal_bm_blineage_reconstructed.h5ad"
    j_adata = load_reconstructed_reference_anndata(j_path, dataset_id="Jardine_2021_Fetal_BM")
    _, j_norm_rna = extract_three_target_rna_matrices(j_adata, raw_layer="raw_counts")
    _, j_norm_adt, _ = extract_jardine_target_adt(j_adata)
    j_adt_for_prof = j_norm_adt.rename(columns={"CD20": "MS4A1"})

    j_obs = j_adata.obs.copy()
    j_obs.index = j_obs.index.astype(str)
    j_obs["bcell_stage"] = j_obs["cell.labels"].astype(str).map(JARDINE_STAGE_MAP)
    j_obs["source_dataset"] = "Jardine_2021_Fetal_BM"
    j_obs["tissue_origin"] = "bone_marrow"
    j_obs["donor_id"] = [f"Jardine2021_{d}" for d in j_obs["donor_id"].astype(str)]
    j_obs["age_group"] = (
        j_obs["age_group"].astype(str)
        if "age_group" in j_obs.columns
        else "fifth LMP month stage"
    )
    j_res = profile_bcell_development(
        expression_df=j_norm_rna,
        metadata_df=j_obs,
        surface_protein_df=j_adt_for_prof,
        source_dataset="Jardine_2021_Fetal_BM",
        unknown_stage_policy="exclude",
        dataset_limitations=(
            "Fetal bone marrow (5th LMP month); donor_id='pooled' yields single pooled-donor descriptive "
            "values only; measured CITE-seq ADT channels present for CD19, CD20 (MS4A1), and CD22; "
            "unsplit Pre-Pro-B and Pre-B stages preserved separately in results/phase9c_normal_bcell_atlas/."
        ),
    )

    # 2. King et al. 2021 Pediatric Tonsil reconstructed RNA (7 donors; Total vs MBC_enriched stratified)
    k_path = proc_dir / "king2021_tonsil_bcells_reconstructed.h5ad"
    k_adata = load_reconstructed_reference_anndata(k_path, dataset_id="King_2021_Tonsil")
    _, k_norm_rna = extract_three_target_rna_matrices(k_adata, raw_layer="raw_counts")

    k_obs = k_adata.obs.copy()
    k_obs.index = k_obs.index.astype(str)
    k_obs["bcell_stage"] = k_obs["author_cell_type"].astype(str).map(KING_STAGE_MAP)
    k_obs["source_dataset"] = "King_2021_Tonsil"
    k_obs["tissue_origin"] = "tonsil"
    k_obs["donor_id"] = [f"King2021_{d}" for d in k_obs["donor_id"].astype(str)]
    k_obs["age_group"] = (
        k_obs["age_group"].astype(str)
        if "age_group" in k_obs.columns
        else "pediatric_unspecified"
    )
    k_res = profile_bcell_development(
        expression_df=k_norm_rna,
        metadata_df=k_obs,
        surface_protein_df=None,
        source_dataset="King_2021_Tonsil",
        unknown_stage_policy="exclude",
        dataset_limitations=(
            "Pediatric tonsil secondary lymphoid compartment (ages 3, 5, 6, 9 years); "
            "Total vs MBC_enriched sorting fractions kept strictly separate; "
            "age-stratified subgroups with n=1 donor (5-year-old, 9-year-old) are flagged descriptive-only; "
            "no CITE-seq ADT measurements available; never pooled with fetal bone marrow."
        ),
    )

    # 3. GSE182434 Normal Tonsil T2 Control (reconstructed H5AD; single donor, FACS CD19+/CD20+ sorted)
    g_path = proc_dir / "gse182434_lbcl_reconstructed.h5ad"
    if not g_path.exists():
        raise FileNotFoundError(f"Missing reconstructed GSE182434 H5AD: {g_path}")
    g_adata = ad.read_h5ad(g_path)
    validate_data_contract(g_adata, require_raw_counts=True)
    t2_mask = (
        (g_adata.obs["donor_id"].astype(str) == "T2")
        & (g_adata.obs["published_cell_type"].astype(str) == "Plasma cells")
    ).to_numpy()
    g_sub = g_adata[t2_mask].copy()
    _, g_norm_rna = extract_three_target_rna_matrices(g_sub, raw_layer="raw_counts")
    g_obs = g_sub.obs.copy()
    g_obs.index = g_obs.index.astype(str)
    g_obs["bcell_stage"] = "Plasma Cell"
    g_obs["source_dataset"] = "GSE182434_Tonsil_T2"
    g_obs["tissue_origin"] = "tonsil"
    g_obs["age_group"] = "adult_or_unspecified_tonsil_control"
    g_res = profile_bcell_development(
        expression_df=g_norm_rna,
        metadata_df=g_obs,
        surface_protein_df=None,
        source_dataset="GSE182434_Tonsil_T2",
        dataset_limitations=(
            "Single tonsil control donor (T2, Plasma Cell n=20 cells, FACS-sorted CD19+/CD20+); "
            "single_donor_or_pooled_descriptive_only with selection bias; coarse unassigned B cells excluded."
        ),
    )

    # Combine stratified tables strictly preserving source_dataset separation (remove duplicated unsampled boilerplate across cohorts or keep per-cohort)
    donor_all = pd.concat(
        [j_res["donor_metrics_df"], k_res["donor_metrics_df"], g_res["donor_metrics_df"]],
        ignore_index=True,
    )
    rna_all = pd.concat(
        [j_res["rna_summary_df"], k_res["rna_summary_df"], g_res["rna_summary_df"]],
        ignore_index=True,
    )
    prot_all = pd.concat(
        [j_res["protein_summary_df"], k_res["protein_summary_df"], g_res["protein_summary_df"]],
        ignore_index=True,
    )
    sum_all = pd.concat(
        [j_res["summary_df"], k_res["summary_df"], g_res["summary_df"]],
        ignore_index=True,
    )
    gse132509_df = evaluate_gse132509_pediatric_reference()

    donor_path = out_dir / "phase6_bcell_development_rna_donor_metrics.csv"
    rna_path = out_dir / "phase6_bcell_development_rna_summary.csv"
    prot_path = out_dir / "phase6_bcell_development_protein_summary.csv"
    eval_path = out_dir / "phase6_gse132509_pediatric_evaluation.csv"

    donor_all.to_csv(donor_path, index=False)
    rna_all.to_csv(rna_path, index=False)
    prot_all.to_csv(prot_path, index=False)
    gse132509_df.to_csv(eval_path, index=False)

    prov_path = out_dir / "phase6_development_safety_provenance.json"
    record_analysis_provenance(
        analysis_name="phase6_bcell_development_reconstructed_atlas",
        output_path=prov_path,
        input_files=[j_path, k_path, g_path],
        config_files=[
            DEFAULT_CONFIG_DIR / "target_panels.yaml",
            DEFAULT_CONFIG_DIR / "bcell_atlas_markers.yaml",
            DEFAULT_CONFIG_DIR / "normal_bcell_atlas_manifest.yaml",
        ],
        parameters={
            "approved_targets": list(APPROVED_TARGET_GENES),
            "raw_layer": "raw_counts",
            "reconstructed_inputs_only": True,
            "sorting_fraction_stratified": True,
        },
        datasets=["Jardine_2021_Fetal_BM", "King_2021_Tonsil", "GSE182434"],
        extra_metadata={
            "donor_metrics_csv": str(donor_path.relative_to(PROJECT_ROOT)) if donor_path.is_relative_to(PROJECT_ROOT) else str(donor_path),
            "rna_summary_csv": str(rna_path.relative_to(PROJECT_ROOT)) if rna_path.is_relative_to(PROJECT_ROOT) else str(rna_path),
            "protein_summary_csv": str(prot_path.relative_to(PROJECT_ROOT)) if prot_path.is_relative_to(PROJECT_ROOT) else str(prot_path),
            "gse132509_eval_csv": str(eval_path.relative_to(PROJECT_ROOT)) if eval_path.is_relative_to(PROJECT_ROOT) else str(eval_path),
        },
    )

    fig_path: Path | None = None
    if generate_figure:
        from src.visualize import plot_bcell_development_atlas

        fig_out = DEFAULT_FIGURES_DIR / "phase6_04_bcell_development_atlas.png"
        fig_path = plot_bcell_development_atlas(sum_all, output_path=fig_out)

    return {
        "donor_metrics_path": donor_path,
        "rna_summary_path": rna_path,
        "protein_summary_path": prot_path,
        "gse132509_eval_path": eval_path,
        "provenance_path": prov_path,
        "figure_path": fig_path,
        "summary_df": sum_all,
        "rna_summary_df": rna_all,
        "protein_summary_df": prot_all,
        "donor_metrics_df": donor_all,
        "gse132509_df": gse132509_df,
    }


def run_bcell_development_atlas(
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    stage_col: str = "bcell_stage",
    donor_col: str = "donor_id",
    tissue_col: str = "tissue_origin",
    dataset_col: str | None = "source_dataset",
    age_group_col: str | None = "age_group",
    source_dataset: str | None = None,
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
    """Execute the B-cell developmental profiler, export CSVs and provenance JSON, and render Figure 4."""
    results = profile_bcell_development(
        adata=adata,
        h5ad_path=h5ad_path,
        expression_df=expression_df,
        metadata_df=metadata_df,
        stage_col=stage_col,
        donor_col=donor_col,
        tissue_col=tissue_col,
        dataset_col=dataset_col,
        age_group_col=age_group_col,
        source_dataset=source_dataset,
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
            "approved_targets": list(APPROVED_TARGET_GENES),
            "stage_col": stage_col,
            "donor_col": donor_col,
            "tissue_col": tissue_col,
            "layer": layer,
            "expr_threshold": expr_threshold,
            "unknown_stage_policy": unknown_stage_policy,
            "tissues_sampled": results["tissues_sampled"],
            "source_datasets": results["source_datasets"],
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


# ---------------------------------------------------------------------------
# Phase 9C-2: Normal B-Cell Developmental Atlas Integration (Jardine + King)
# ---------------------------------------------------------------------------


def _atomic_write_text(path: Path, text: str) -> None:
    """Write text atomically using a temporary sibling file and os.replace."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_suffix(path.suffix + ".tmp")
    tmp_path.write_text(text, encoding="utf-8")
    os.replace(tmp_path, path)


def _atomic_write_csv(df: pd.DataFrame, path: Path) -> None:
    """Write a DataFrame to CSV atomically."""
    _atomic_write_text(path, df.to_csv(index=False))


def load_normal_bcell_atlas_manifest(
    manifest_path: Path | str | None = None,
) -> dict[str, Any]:
    """Load and validate the shared Normal B-Cell Atlas manifest."""
    path = Path(manifest_path) if manifest_path else DEFAULT_NORMAL_ATLAS_MANIFEST_PATH
    if not path.exists():
        raise FileNotFoundError(
            f"Normal B-cell atlas manifest not found: {path}"
        )
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or "datasets" not in data:
        raise ValueError(f"Invalid normal B-cell atlas manifest structure in {path}")

    scope = data.get("biological_scope", {})
    if list(scope.get("approved_target_genes", [])) != list(APPROVED_TARGET_GENES):
        raise ValueError(
            f"Atlas manifest approved_target_genes must be {list(APPROVED_TARGET_GENES)}, "
            f"got {scope.get('approved_target_genes')}"
        )
    if list(scope.get("approved_adt_targets", [])) != list(APPROVED_ADT_TARGETS):
        raise ValueError(
            f"Atlas manifest approved_adt_targets must be {list(APPROVED_ADT_TARGETS)}, "
            f"got {scope.get('approved_adt_targets')}"
        )
    if scope.get("concatenate_matrices") is not False:
        raise ValueError("Atlas manifest must set biological_scope.concatenate_matrices: false.")
    if scope.get("batch_correction") is not False:
        raise ValueError("Atlas manifest must set biological_scope.batch_correction: false.")
    return data


def _resolve_repo_path(path_value: str | Path, project_root: Path | None = None) -> Path:
    p = Path(path_value)
    if p.is_absolute():
        return p
    root = project_root or PROJECT_ROOT
    return root / p


def load_reconstructed_reference_anndata(
    h5ad_path: Path | str,
    *,
    dataset_id: str,
) -> Any:
    """Load a reconstructed reference H5AD, fail fast if missing, and validate its Data Contract.

    Never falls back to raw source H5ADs and never modifies the H5AD file.
    """
    if ad is None:
        raise ImportError("anndata is required to load reconstructed reference H5ADs.")
    resolved = Path(h5ad_path)
    if not resolved.exists():
        raise FileNotFoundError(
            f"Required reconstructed H5AD for '{dataset_id}' is missing: {resolved}. "
            "Raw-source fallback is disabled; run Phase 9B reconstruction first."
        )
    adata = ad.read_h5ad(resolved)
    validate_data_contract(adata)
    contract = dict(adata.uns.get("data_contract", {}))
    raw_layer = contract.get("raw_counts_layer", "raw_counts")
    if not contract.get("raw_counts_available") or raw_layer not in adata.layers:
        raise ValueError(
            f"Reconstructed H5AD '{resolved}' for '{dataset_id}' lacks declared raw counts layer '{raw_layer}'."
        )
    return adata


def build_stage_crosswalk_table() -> pd.DataFrame:
    """Return the complete Phase 9C stage crosswalk across Jardine 2021 and King 2021."""
    rows: list[dict[str, Any]] = []
    for ds_id, crosswalk in (
        ("Jardine_2021_Fetal_BM", JARDINE_STAGE_CROSSWALK),
        ("King_2021_Tonsil", KING_STAGE_CROSSWALK),
    ):
        for orig_stage, info in crosswalk.items():
            rows.append(
                {
                    "dataset_id": ds_id,
                    "original_stage": orig_stage,
                    "canonical_stage": info["canonical_stage"],
                    "stage_order": int(info["stage_order"]),
                    "mapping_status": info["mapping_status"],
                    "mapping_confidence": info["mapping_confidence"],
                    "rationale": info["rationale"],
                }
            )
    return pd.DataFrame(rows)


def _find_target_gene_indices(adata: Any) -> dict[str, int]:
    """Resolve strictly CD19, MS4A1, and CD22 column indices without expanding target scope."""
    var_names = pd.Index(adata.var_names.astype(str))
    sym_to_idx: dict[str, int] = {}
    for i, name in enumerate(var_names):
        if name in APPROVED_TARGET_GENES and name not in sym_to_idx:
            sym_to_idx[name] = i
    for col in ("feature_name", "gene_symbols", "gene_symbol"):
        if col in adata.var.columns:
            for i, sym in enumerate(adata.var[col].astype(str)):
                if sym in APPROVED_TARGET_GENES and sym not in sym_to_idx:
                    sym_to_idx[sym] = i
    missing = [g for g in APPROVED_TARGET_GENES if g not in sym_to_idx]
    if missing:
        raise ValueError(f"Reconstructed reference H5AD is missing required target genes: {missing}")
    return sym_to_idx


def extract_three_target_rna_matrices(
    adata: Any,
    *,
    raw_layer: str = "raw_counts",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Slice strictly CD19, MS4A1, and CD22 from raw_counts and normalized X without full densification."""
    if raw_layer not in adata.layers:
        raise ValueError(f"Required raw counts layer '{raw_layer}' not found in AnnData.")
    sym_to_idx = _find_target_gene_indices(adata)
    obs_idx = pd.Index(adata.obs_names.astype(str))
    raw_mat = adata.layers[raw_layer]
    norm_mat = adata.X

    raw_cols: dict[str, np.ndarray] = {}
    norm_cols: dict[str, np.ndarray] = {}
    for sym in APPROVED_TARGET_GENES:
        gi = sym_to_idx[sym]
        r_col = raw_mat[:, gi]
        n_col = norm_mat[:, gi]
        r_arr = r_col.toarray().ravel() if hasattr(r_col, "toarray") else np.asarray(r_col).ravel()
        n_arr = n_col.toarray().ravel() if hasattr(n_col, "toarray") else np.asarray(n_col).ravel()
        raw_cols[sym] = np.asarray(r_arr, dtype=float)
        norm_cols[sym] = np.asarray(n_arr, dtype=float)

    return (
        pd.DataFrame(raw_cols, index=obs_idx),
        pd.DataFrame(norm_cols, index=obs_idx),
    )


def extract_jardine_target_adt(adata: Any) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Extract strictly CD19, CD20, and CD22 raw and normalized ADT from Jardine reconstructed H5AD."""
    if "adt_raw_counts" not in adata.obsm or "adt" not in adata.obsm:
        raise ValueError("Jardine reconstructed H5AD must contain obsm['adt_raw_counts'] and obsm['adt'].")

    adt_contract = dict(adata.uns.get("adt_contract", {}))
    retained = [str(c) for c in adt_contract.get("retained_target_channels", [])]
    if retained != list(APPROVED_ADT_TARGETS):
        raise ValueError(
            f"Jardine adt_contract retained_target_channels must be {list(APPROVED_ADT_TARGETS)}, got {retained}."
        )
    if adt_contract.get("row_alignment") != "obs_names_1to1":
        raise ValueError(
            f"Jardine adt_contract row_alignment must be 'obs_names_1to1', got {adt_contract.get('row_alignment')!r}."
        )

    raw_adt_arr = _extract_matrix_array(adata.obsm["adt_raw_counts"])
    norm_adt_arr = _extract_matrix_array(adata.obsm["adt"])
    if raw_adt_arr.shape != (adata.n_obs, len(APPROVED_ADT_TARGETS)):
        raise ValueError(
            f"adt_raw_counts shape mismatch: expected {(adata.n_obs, len(APPROVED_ADT_TARGETS))}, got {raw_adt_arr.shape}."
        )
    if norm_adt_arr.shape != (adata.n_obs, len(APPROVED_ADT_TARGETS)):
        raise ValueError(
            f"adt shape mismatch: expected {(adata.n_obs, len(APPROVED_ADT_TARGETS))}, got {norm_adt_arr.shape}."
        )

    obs_idx = pd.Index(adata.obs_names.astype(str))
    raw_df = pd.DataFrame(raw_adt_arr, index=obs_idx, columns=retained)
    norm_df = pd.DataFrame(norm_adt_arr, index=obs_idx, columns=retained)
    return raw_df, norm_df, adt_contract


def _apply_crosswalk_to_obs(
    obs: pd.DataFrame,
    *,
    dataset_id: str,
    original_stage_col: str,
    crosswalk: dict[str, dict[str, Any]],
    donor_col: str,
    tissue_col: str,
    age_group_col: str,
    sorting_fraction_col: str | None,
    source_sorting_col: str | None,
    default_tissue: str,
    default_age_group: str,
) -> pd.DataFrame:
    """Attach standardized crosswalk and context metadata without dropping or altering original labels."""
    if original_stage_col not in obs.columns:
        raise ValueError(f"Dataset '{dataset_id}' missing original stage column '{original_stage_col}'.")
    orig_stages = obs[original_stage_col].astype(str).str.strip()
    unknown = sorted(set(orig_stages.unique()) - set(crosswalk.keys()))
    if unknown:
        raise ValueError(
            f"Dataset '{dataset_id}' contains unmapped source stage categories: {unknown}. "
            "All source stages must be explicitly represented in the crosswalk."
        )

    df = pd.DataFrame(index=obs.index.astype(str))
    df["dataset_id"] = dataset_id
    df["donor_id"] = obs[donor_col].astype(str).str.strip().to_numpy()
    df["tissue_origin"] = (
        obs[tissue_col].astype(str).map(normalize_tissue_name).to_numpy()
        if tissue_col in obs.columns
        else default_tissue
    )
    df["age_group"] = (
        obs[age_group_col].astype(str).str.strip().to_numpy()
        if age_group_col in obs.columns
        else default_age_group
    )
    df["original_stage"] = orig_stages.to_numpy()
    df["canonical_stage"] = [crosswalk[s]["canonical_stage"] for s in orig_stages]
    df["stage_order"] = [int(crosswalk[s]["stage_order"]) for s in orig_stages]
    df["mapping_status"] = [crosswalk[s]["mapping_status"] for s in orig_stages]
    df["mapping_confidence"] = [crosswalk[s]["mapping_confidence"] for s in orig_stages]
    if sorting_fraction_col and sorting_fraction_col in obs.columns:
        df["sorting_fraction"] = obs[sorting_fraction_col].astype(str).str.strip().to_numpy()
    else:
        df["sorting_fraction"] = "not_applicable"
    if source_sorting_col and source_sorting_col in obs.columns:
        df["source_sorting_label"] = obs[source_sorting_col].astype(str).str.strip().to_numpy()
    else:
        df["source_sorting_label"] = "not_applicable"
    df["is_pooled_donor"] = df["donor_id"].str.lower().str.contains("pooled")
    return df


def _summarize_rna_donor_and_dataset(
    meta_df: pd.DataFrame,
    raw_df: pd.DataFrame,
    norm_df: pd.DataFrame,
    *,
    adt_available: bool,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute hierarchical cell -> donor -> dataset RNA summaries using raw_counts for detection."""
    donor_rows: list[dict[str, Any]] = []
    group_cols = [
        "dataset_id",
        "tissue_origin",
        "age_group",
        "sorting_fraction",
        "source_sorting_label",
        "original_stage",
        "canonical_stage",
        "stage_order",
        "mapping_status",
        "mapping_confidence",
        "donor_id",
        "is_pooled_donor",
    ]
    for keys, grp in meta_df.groupby(group_cols, sort=False):
        (
            ds_id,
            tissue,
            age_grp,
            sort_frac,
            src_sort,
            orig_stage,
            canon_stage,
            stage_ord,
            map_status,
            map_conf,
            donor_id,
            is_pooled,
        ) = keys
        cids = grp.index
        n_cells = int(len(cids))
        for gene in APPROVED_TARGET_GENES:
            r_vals = raw_df.loc[cids, gene].to_numpy(dtype=float)
            n_vals = norm_df.loc[cids, gene].to_numpy(dtype=float)
            det_cells = int(np.sum(r_vals > 0.0))
            det_frac = float(det_cells / n_cells) if n_cells > 0 else np.nan
            donor_rows.append(
                {
                    "dataset_id": ds_id,
                    "donor_id": donor_id,
                    "is_pooled_donor": bool(is_pooled),
                    "tissue_origin": tissue,
                    "age_group": age_grp,
                    "sorting_fraction": sort_frac,
                    "source_sorting_label": src_sort,
                    "original_stage": orig_stage,
                    "canonical_stage": canon_stage,
                    "stage_order": int(stage_ord),
                    "mapping_status": map_status,
                    "mapping_confidence": map_conf,
                    "measurement_modality": "scrna_seq",
                    "adt_modality_status": "available_separate_table" if adt_available else ADT_NOT_MEASURED_STATUS,
                    "gene_symbol": gene,
                    "total_cells": n_cells,
                    "detected_cells": det_cells,
                    "fraction_cells_with_detected_transcript": det_frac,
                    "mean_raw_counts": float(np.mean(r_vals)),
                    "median_raw_counts": float(np.median(r_vals)),
                    "raw_counts_unit": "umi_counts",
                    "mean_log1p_normalized": float(np.mean(n_vals)),
                    "median_log1p_normalized": float(np.median(n_vals)),
                    "normalized_unit": "log1p_normalized",
                }
            )
    donor_df = pd.DataFrame(donor_rows).sort_values(
        ["dataset_id", "sorting_fraction", "stage_order", "original_stage", "donor_id", "gene_symbol"],
        kind="mergesort",
    ).reset_index(drop=True)

    ds_rows: list[dict[str, Any]] = []
    ds_group_cols = [
        "dataset_id",
        "tissue_origin",
        "sorting_fraction",
        "source_sorting_label",
        "original_stage",
        "canonical_stage",
        "stage_order",
        "mapping_status",
        "mapping_confidence",
        "measurement_modality",
        "adt_modality_status",
        "gene_symbol",
    ]
    for keys, grp in donor_df.groupby(ds_group_cols, sort=False):
        (
            ds_id,
            tissue,
            sort_frac,
            src_sort,
            orig_stage,
            canon_stage,
            stage_ord,
            map_status,
            map_conf,
            modality,
            adt_status,
            gene,
        ) = keys
        n_donors = int(grp["donor_id"].nunique())
        any_pooled = bool(grp["is_pooled_donor"].any())
        age_vals = sorted(grp["age_group"].unique().tolist())
        total_cells = int(grp["total_cells"].sum())
        det_cells_total = int(grp["detected_cells"].sum())
        cell_det_frac = float(det_cells_total / total_cells) if total_cells > 0 else np.nan
        donor_det_fracs = grp["fraction_cells_with_detected_transcript"].to_numpy(dtype=float)
        donor_norm_means = grp["mean_log1p_normalized"].to_numpy(dtype=float)
        donor_raw_means = grp["mean_raw_counts"].to_numpy(dtype=float)
        ds_rows.append(
            {
                "dataset_id": ds_id,
                "tissue_origin": tissue,
                "age_source_contexts": "; ".join(age_vals),
                "sorting_fraction": sort_frac,
                "source_sorting_label": src_sort,
                "original_stage": orig_stage,
                "canonical_stage": canon_stage,
                "stage_order": int(stage_ord),
                "mapping_status": map_status,
                "mapping_confidence": map_conf,
                "measurement_modality": modality,
                "adt_modality_status": adt_status,
                "gene_symbol": gene,
                "n_donors": n_donors,
                "is_pooled_donor": any_pooled,
                "statistical_estimate_scope": (
                    "single_donor_or_pooled_descriptive_only"
                    if (n_donors <= 1 or any_pooled)
                    else "multi_donor_descriptive_summary"
                ),
                "total_cells": total_cells,
                "detected_cells": det_cells_total,
                "cell_level_detection_fraction": cell_det_frac,
                "donor_median_detection_fraction": float(np.median(donor_det_fracs)),
                "donor_iqr_detection_fraction": (
                    float(np.percentile(donor_det_fracs, 75) - np.percentile(donor_det_fracs, 25))
                    if n_donors > 1
                    else np.nan
                ),
                "donor_mean_raw_counts": float(np.mean(donor_raw_means)),
                "donor_median_raw_counts": float(np.median(donor_raw_means)),
                "raw_counts_unit": "umi_counts",
                "donor_mean_log1p_normalized": float(np.mean(donor_norm_means)),
                "donor_median_log1p_normalized": float(np.median(donor_norm_means)),
                "normalized_unit": "log1p_normalized",
            }
        )
    summary_df = pd.DataFrame(ds_rows).sort_values(
        ["dataset_id", "sorting_fraction", "stage_order", "original_stage", "gene_symbol"],
        kind="mergesort",
    ).reset_index(drop=True)
    return donor_df, summary_df


def _summarize_jardine_adt(
    meta_df: pd.DataFrame,
    raw_adt_df: pd.DataFrame,
    norm_adt_df: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize Jardine target ADT raw counts and background-normalized values separately."""
    channel_to_gene = {"CD19": "CD19", "CD20": "MS4A1", "CD22": "CD22"}
    rows: list[dict[str, Any]] = []
    group_cols = [
        "dataset_id",
        "donor_id",
        "is_pooled_donor",
        "tissue_origin",
        "age_group",
        "original_stage",
        "canonical_stage",
        "stage_order",
        "mapping_status",
        "mapping_confidence",
    ]
    for keys, grp in meta_df.groupby(group_cols, sort=False):
        (
            ds_id,
            donor_id,
            is_pooled,
            tissue,
            age_grp,
            orig_stage,
            canon_stage,
            stage_ord,
            map_status,
            map_conf,
        ) = keys
        cids = grp.index
        n_cells = int(len(cids))
        for adt_ch in APPROVED_ADT_TARGETS:
            r_vals = raw_adt_df.loc[cids, adt_ch].to_numpy(dtype=float)
            n_vals = norm_adt_df.loc[cids, adt_ch].to_numpy(dtype=float)
            rows.append(
                {
                    "dataset_id": ds_id,
                    "donor_id": donor_id,
                    "is_pooled_donor": bool(is_pooled),
                    "tissue_origin": tissue,
                    "age_group": age_grp,
                    "original_stage": orig_stage,
                    "canonical_stage": canon_stage,
                    "stage_order": int(stage_ord),
                    "mapping_status": map_status,
                    "mapping_confidence": map_conf,
                    "measurement_modality": "cite_seq_adt",
                    "adt_channel": adt_ch,
                    "canonical_gene_symbol": channel_to_gene[adt_ch],
                    "n_cells": n_cells,
                    "raw_adt_mean_counts": float(np.mean(r_vals)),
                    "raw_adt_median_counts": float(np.median(r_vals)),
                    "raw_adt_iqr_counts": float(np.percentile(r_vals, 75) - np.percentile(r_vals, 25)),
                    "raw_adt_unit": "raw_integer_adt_counts",
                    "normalized_adt_mean": float(np.mean(n_vals)),
                    "normalized_adt_median": float(np.median(n_vals)),
                    "normalized_adt_iqr": float(np.percentile(n_vals, 75) - np.percentile(n_vals, 25)),
                    "normalized_adt_unit": "background_normalized_adt",
                    "statistical_estimate_scope": "single_donor_or_pooled_descriptive_only",
                }
            )
    return pd.DataFrame(rows).sort_values(
        ["stage_order", "original_stage", "adt_channel"],
        kind="mergesort",
    ).reset_index(drop=True)


def _build_king_sorting_and_paired_tables(
    king_meta: pd.DataFrame,
    king_donor_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build King sorting-fraction composition table and paired Total-vs-MBC comparison (excluding BCP2)."""
    comp_rows: list[dict[str, Any]] = []
    for (donor_id, age_grp, sort_frac, src_sort), grp in king_meta.groupby(
        ["donor_id", "age_group", "sorting_fraction", "source_sorting_label"], sort=False
    ):
        comp_rows.append(
            {
                "dataset_id": "King_2021_Tonsil",
                "donor_id": donor_id,
                "age_group": age_grp,
                "sorting_fraction": sort_frac,
                "source_sorting_label": src_sort,
                "n_cells": int(len(grp)),
                "n_original_stages": int(grp["original_stage"].nunique()),
            }
        )
    sorting_df = pd.DataFrame(comp_rows).sort_values(
        ["donor_id", "sorting_fraction"], kind="mergesort"
    ).reset_index(drop=True)

    # Identify eligible paired donors (must have both Total and MBC_enriched)
    donor_fractions = sorting_df.groupby("donor_id")["sorting_fraction"].apply(set).to_dict()
    eligible_donors = sorted(
        d for d, fracs in donor_fractions.items() if {"Total", "MBC_enriched"}.issubset(fracs)
    )
    excluded_donors = sorted(
        d for d, fracs in donor_fractions.items() if not {"Total", "MBC_enriched"}.issubset(fracs)
    )

    # Compute donor-level weighted-by-donor (across all cells within donor x fraction) paired comparison
    paired_rows: list[dict[str, Any]] = []
    for donor_id in eligible_donors:
        d_sub = king_donor_df[king_donor_df["donor_id"] == donor_id]
        for gene in APPROVED_TARGET_GENES:
            tot_rows = d_sub[(d_sub["sorting_fraction"] == "Total") & (d_sub["gene_symbol"] == gene)]
            mbc_rows = d_sub[(d_sub["sorting_fraction"] == "MBC_enriched") & (d_sub["gene_symbol"] == gene)]
            tot_cells = int(tot_rows["total_cells"].sum())
            mbc_cells = int(mbc_rows["total_cells"].sum())
            tot_det = int(tot_rows["detected_cells"].sum())
            mbc_det = int(mbc_rows["detected_cells"].sum())
            tot_frac = float(tot_det / tot_cells) if tot_cells > 0 else np.nan
            mbc_frac = float(mbc_det / mbc_cells) if mbc_cells > 0 else np.nan
            paired_rows.append(
                {
                    "dataset_id": "King_2021_Tonsil",
                    "donor_id": donor_id,
                    "gene_symbol": gene,
                    "eligible_paired_donors": len(eligible_donors),
                    "excluded_unpaired_donors": "; ".join(excluded_donors),
                    "total_fraction_cells": tot_cells,
                    "mbc_enriched_cells": mbc_cells,
                    "total_detection_fraction": tot_frac,
                    "mbc_enriched_detection_fraction": mbc_frac,
                    "delta_detection_fraction_mbc_minus_total": float(mbc_frac - tot_frac),
                    "biological_equivalence_assumed": False,
                }
            )
    paired_df = pd.DataFrame(paired_rows).sort_values(
        ["donor_id", "gene_symbol"], kind="mergesort"
    ).reset_index(drop=True)
    if not paired_df.empty:
        paired_df["comparison_scope"] = "donor_aggregate_all_stages_pooled_see_stage_stratified"
    return sorting_df, paired_df


def _build_king_stage_stratified_paired_table(
    king_donor_df: pd.DataFrame,
    eligible_donors: list[str],
    excluded_donors: list[str],
) -> pd.DataFrame:
    """Compute within-stage paired Total vs MBC_enriched comparison for eligible King donors (F-02)."""
    rows: list[dict[str, Any]] = []
    stage_meta = (
        king_donor_df[["original_stage", "canonical_stage", "stage_order"]]
        .drop_duplicates()
        .sort_values(["stage_order", "original_stage"], kind="mergesort")
    )
    for donor_id in eligible_donors:
        d_sub = king_donor_df[king_donor_df["donor_id"] == donor_id]
        for _, srow in stage_meta.iterrows():
            orig_st = str(srow["original_stage"])
            canon_st = str(srow["canonical_stage"])
            s_ord = int(srow["stage_order"])
            for gene in APPROVED_TARGET_GENES:
                tot_rows = d_sub[
                    (d_sub["sorting_fraction"] == "Total")
                    & (d_sub["original_stage"] == orig_st)
                    & (d_sub["gene_symbol"] == gene)
                ]
                mbc_rows = d_sub[
                    (d_sub["sorting_fraction"] == "MBC_enriched")
                    & (d_sub["original_stage"] == orig_st)
                    & (d_sub["gene_symbol"] == gene)
                ]
                if tot_rows.empty or mbc_rows.empty:
                    continue
                tot_cells = int(tot_rows["total_cells"].sum())
                mbc_cells = int(mbc_rows["total_cells"].sum())
                tot_det = int(tot_rows["detected_cells"].sum())
                mbc_det = int(mbc_rows["detected_cells"].sum())
                tot_frac = float(tot_det / tot_cells) if tot_cells > 0 else np.nan
                mbc_frac = float(mbc_det / mbc_cells) if mbc_cells > 0 else np.nan
                rows.append(
                    {
                        "dataset_id": "King_2021_Tonsil",
                        "donor_id": donor_id,
                        "original_stage": orig_st,
                        "canonical_stage": canon_st,
                        "stage_order": s_ord,
                        "gene_symbol": gene,
                        "eligible_paired_donors": len(eligible_donors),
                        "excluded_unpaired_donors": "; ".join(excluded_donors),
                        "total_fraction_cells": tot_cells,
                        "mbc_enriched_cells": mbc_cells,
                        "total_detection_fraction": tot_frac,
                        "mbc_enriched_detection_fraction": mbc_frac,
                        "delta_detection_fraction_mbc_minus_total": float(mbc_frac - tot_frac),
                        "comparison_scope": "stage_stratified_paired_fractions",
                        "biological_equivalence_assumed": False,
                    }
                )
    if not rows:
        return pd.DataFrame()
    return pd.DataFrame(rows).sort_values(
        ["stage_order", "original_stage", "donor_id", "gene_symbol"], kind="mergesort"
    ).reset_index(drop=True)


def integrate_normal_bcell_atlas(
    *,
    manifest_path: Path | str | None = None,
    output_dir: Path | str | None = None,
    project_root: Path | str | None = None,
) -> dict[str, Any]:
    """Run Phase 9C-2 Normal B-Cell Developmental Atlas integration from reconstructed inputs."""
    root = Path(project_root) if project_root else PROJECT_ROOT
    manifest = load_normal_bcell_atlas_manifest(manifest_path)
    out_dir = Path(output_dir) if output_dir else (root / "results" / "phase9c_normal_bcell_atlas")
    out_dir.mkdir(parents=True, exist_ok=True)

    ds_cfg = manifest["datasets"]
    j_cfg = ds_cfg["Jardine_2021_Fetal_BM"]
    k_cfg = ds_cfg["King_2021_Tonsil"]

    j_path = _resolve_repo_path(j_cfg["reconstructed_h5ad_path"], root)
    k_path = _resolve_repo_path(k_cfg["reconstructed_h5ad_path"], root)

    # Load separately; fail fast if missing; never concatenate; never fall back to raw H5ADs
    j_adata = load_reconstructed_reference_anndata(j_path, dataset_id="Jardine_2021_Fetal_BM")
    k_adata = load_reconstructed_reference_anndata(k_path, dataset_id="King_2021_Tonsil")

    j_meta = _apply_crosswalk_to_obs(
        j_adata.obs,
        dataset_id="Jardine_2021_Fetal_BM",
        original_stage_col=j_cfg["original_stage_field"],
        crosswalk=JARDINE_STAGE_CROSSWALK,
        donor_col=j_cfg["donor_id_field"],
        tissue_col=j_cfg["tissue_origin_field"],
        age_group_col=j_cfg["age_group_field"],
        sorting_fraction_col=j_cfg.get("sorting_fraction_field"),
        source_sorting_col=j_cfg.get("source_sorting_label_field"),
        default_tissue=j_cfg["tissue_origin"],
        default_age_group=j_cfg["age_source_context"],
    )
    k_meta = _apply_crosswalk_to_obs(
        k_adata.obs,
        dataset_id="King_2021_Tonsil",
        original_stage_col=k_cfg["original_stage_field"],
        crosswalk=KING_STAGE_CROSSWALK,
        donor_col=k_cfg["donor_id_field"],
        tissue_col=k_cfg["tissue_origin_field"],
        age_group_col=k_cfg["age_group_field"],
        sorting_fraction_col=k_cfg.get("sorting_fraction_field"),
        source_sorting_col=k_cfg.get("source_sorting_label_field"),
        default_tissue=k_cfg["tissue_origin"],
        default_age_group=k_cfg["age_source_context"],
    )

    j_raw_rna, j_norm_rna = extract_three_target_rna_matrices(j_adata, raw_layer=j_cfg["rna_count_layer"])
    k_raw_rna, k_norm_rna = extract_three_target_rna_matrices(k_adata, raw_layer=k_cfg["rna_count_layer"])

    j_raw_adt, j_norm_adt, j_adt_contract = extract_jardine_target_adt(j_adata)

    j_donor_df, j_summary_df = _summarize_rna_donor_and_dataset(
        j_meta, j_raw_rna, j_norm_rna, adt_available=True
    )
    k_donor_df, k_summary_df = _summarize_rna_donor_and_dataset(
        k_meta, k_raw_rna, k_norm_rna, adt_available=False
    )

    donor_rna_df = pd.concat([j_donor_df, k_donor_df], ignore_index=True)
    target_rna_df = pd.concat([j_summary_df, k_summary_df], ignore_index=True)
    jardine_adt_df = _summarize_jardine_adt(j_meta, j_raw_adt, j_norm_adt)
    king_sorting_df, king_paired_df = _build_king_sorting_and_paired_tables(k_meta, k_donor_df)
    eligible_for_stage = (
        sorted(king_paired_df["donor_id"].unique().tolist()) if not king_paired_df.empty else []
    )
    excluded_for_stage = (
        king_paired_df["excluded_unpaired_donors"].iloc[0].split("; ")
        if not king_paired_df.empty and str(king_paired_df["excluded_unpaired_donors"].iloc[0])
        else []
    )
    king_paired_stage_df = _build_king_stage_stratified_paired_table(
        k_donor_df, eligible_for_stage, excluded_for_stage
    )
    crosswalk_df = build_stage_crosswalk_table()

    # Dataset stage composition table
    all_meta = pd.concat([j_meta, k_meta], ignore_index=False)
    comp_df = (
        all_meta.groupby(
            [
                "dataset_id",
                "tissue_origin",
                "sorting_fraction",
                "original_stage",
                "canonical_stage",
                "stage_order",
                "mapping_status",
                "mapping_confidence",
            ],
            sort=False,
        )
        .agg(n_cells=("donor_id", "size"), n_donors=("donor_id", "nunique"))
        .reset_index()
        .sort_values(["dataset_id", "sorting_fraction", "stage_order", "original_stage"], kind="mergesort")
        .reset_index(drop=True)
    )

    # Dataset and modality metadata table
    modality_df = pd.DataFrame(
        [
            {
                "dataset_id": "Jardine_2021_Fetal_BM",
                "reconstructed_h5ad_path": j_cfg["reconstructed_h5ad_path"],
                "n_observations": int(j_adata.n_obs),
                "n_rna_features": int(j_adata.n_vars),
                "n_donors": int(j_meta["donor_id"].nunique()),
                "donor_is_pooled": True,
                "tissue_origin": "bone_marrow",
                "age_source_context": j_cfg["age_source_context"],
                "rna_available": True,
                "rna_count_layer": j_cfg["rna_count_layer"],
                "rna_normalized_scale": j_cfg["rna_normalized_scale"],
                "adt_available": True,
                "adt_modality_status": "available",
                "adt_channels": ";".join(APPROVED_ADT_TARGETS),
                "adt_raw_obsm_key": j_cfg["adt_raw_obsm_key"],
                "adt_normalized_obsm_key": j_cfg["adt_normalized_obsm_key"],
                "concatenated_with_other_datasets": False,
                "batch_corrected": False,
            },
            {
                "dataset_id": "King_2021_Tonsil",
                "reconstructed_h5ad_path": k_cfg["reconstructed_h5ad_path"],
                "n_observations": int(k_adata.n_obs),
                "n_rna_features": int(k_adata.n_vars),
                "n_donors": int(k_meta["donor_id"].nunique()),
                "donor_is_pooled": False,
                "tissue_origin": "tonsil",
                "age_source_context": k_cfg["age_source_context"],
                "rna_available": True,
                "rna_count_layer": k_cfg["rna_count_layer"],
                "rna_normalized_scale": k_cfg["rna_normalized_scale"],
                "adt_available": False,
                "adt_modality_status": ADT_NOT_MEASURED_STATUS,
                "adt_channels": ADT_NOT_MEASURED_STATUS,
                "adt_raw_obsm_key": ADT_NOT_MEASURED_STATUS,
                "adt_normalized_obsm_key": ADT_NOT_MEASURED_STATUS,
                "concatenated_with_other_datasets": False,
                "batch_corrected": False,
            },
        ]
    )

    manifest_out = out_dir / "atlas_input_manifest.json"
    crosswalk_out = out_dir / "stage_crosswalk.csv"
    comp_out = out_dir / "dataset_stage_composition.csv"
    rna_out = out_dir / "target_gene_rna_summary.csv"
    donor_out = out_dir / "donor_level_rna_summary.csv"
    king_sort_out = out_dir / "king_sorting_fraction_summary.csv"
    king_paired_out = out_dir / "king_paired_fraction_comparison.csv"
    king_paired_stage_out = out_dir / "king_paired_stage_stratified_comparison.csv"
    adt_out = out_dir / "jardine_target_adt_summary.csv"
    modality_out = out_dir / "dataset_modality_metadata.csv"
    report_out = out_dir / "normal_bcell_atlas_coverage_report.md"

    _atomic_write_text(manifest_out, json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    _atomic_write_csv(crosswalk_df, crosswalk_out)
    _atomic_write_csv(comp_df, comp_out)
    _atomic_write_csv(target_rna_df, rna_out)
    _atomic_write_csv(donor_rna_df, donor_out)
    _atomic_write_csv(king_sorting_df, king_sort_out)
    _atomic_write_csv(king_paired_df, king_paired_out)
    _atomic_write_csv(king_paired_stage_df, king_paired_stage_out)
    _atomic_write_csv(jardine_adt_df, adt_out)
    _atomic_write_csv(modality_df, modality_out)

    eligible_paired = sorted(king_paired_df["donor_id"].unique().tolist()) if not king_paired_df.empty else []
    report_lines = [
        "# Normal B-Cell Developmental Atlas Coverage and Limitations Report",
        "",
        f"- **Biological Target Scope:** {', '.join(APPROVED_TARGET_GENES)} (ADT: {', '.join(APPROVED_ADT_TARGETS)})",
        "- **Matrix Concatenation:** False (Jardine 2021 and King 2021 kept as separate source-specific AnnData objects)",
        "- **Batch Correction:** False",
        f"- **Jardine 2021 Observations:** {int(j_adata.n_obs)} B-lineage cells across {int(j_meta['original_stage'].nunique())} source stages (`donor_id='pooled'`, fetal bone marrow)",
        f"- **King 2021 Observations:** {int(k_adata.n_obs)} cells across {int(k_meta['original_stage'].nunique())} source stages and {int(k_meta['donor_id'].nunique())} donors (pediatric tonsil)",
        f"- **King Sorting Fractions:** `Total` ({int((k_meta['sorting_fraction'] == 'Total').sum())} cells) and `MBC_enriched` ({int((k_meta['sorting_fraction'] == 'MBC_enriched').sum())} cells) stratified separately",
        f"- **King Paired Fraction Eligibility:** {len(eligible_paired)} eligible donors ({', '.join(eligible_paired)}); `BCP2` excluded from paired comparisons (`BCP2_Total` only, {int((k_meta['donor_id'] == 'BCP2').sum())} cells)",
        "- **RNA Detection Rule:** Computed strictly from `layers['raw_counts'] > 0`; normalized `X` (`log1p_normalized`) reported separately",
        f"- **ADT Coverage:** Jardine 2021 provides `obsm['adt_raw_counts']` and `obsm['adt']` for {', '.join(APPROVED_ADT_TARGETS)}; King 2021 is `{ADT_NOT_MEASURED_STATUS}` (no zero imputation)",
        "- **Clinical & Epitope Limitations:** Neither RNA detection nor ADT signal proves clinical surface antigen positivity or CAR-accessible epitope density; RNA non-detection does not prove antigen loss.",
    ]
    _atomic_write_text(report_out, "\n".join(report_lines) + "\n")

    return {
        "manifest": manifest,
        "jardine_n_obs": int(j_adata.n_obs),
        "king_n_obs": int(k_adata.n_obs),
        "jardine_adt_contract": j_adt_contract,
        "crosswalk_df": crosswalk_df,
        "composition_df": comp_df,
        "target_rna_summary_df": target_rna_df,
        "donor_rna_summary_df": donor_rna_df,
        "king_sorting_fraction_df": king_sorting_df,
        "king_paired_fraction_df": king_paired_df,
        "king_paired_stage_stratified_df": king_paired_stage_df,
        "jardine_adt_summary_df": jardine_adt_df,
        "modality_metadata_df": modality_df,
        "output_paths": {
            "manifest": manifest_out,
            "stage_crosswalk": crosswalk_out,
            "dataset_stage_composition": comp_out,
            "target_gene_rna_summary": rna_out,
            "donor_level_rna_summary": donor_out,
            "king_sorting_fraction_summary": king_sort_out,
            "king_paired_fraction_comparison": king_paired_out,
            "king_paired_stage_stratified_comparison": king_paired_stage_out,
            "jardine_target_adt_summary": adt_out,
            "dataset_modality_metadata": modality_out,
            "coverage_report": report_out,
        },
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Profile normal human B-cell developmental stages (CD19, MS4A1, CD22)."
    )
    parser.add_argument("--h5ad", required=True, help="Path to single-cell .h5ad input.")
    parser.add_argument("--stage-col", default="bcell_stage")
    parser.add_argument("--donor-col", default="donor_id")
    parser.add_argument("--tissue-col", default="tissue_origin")
    parser.add_argument("--layer", default=None)
    parser.add_argument("--expr-threshold", type=float, default=0.0)
    parser.add_argument("--unknown-stage-policy", choices=["raise", "exclude"], default="raise")
    parser.add_argument("--dataset-accession", action="append", dest="dataset_accessions", default=[])
    parser.add_argument("--output-tables-dir", default=str(DEFAULT_TABLES_DIR))
    parser.add_argument("--generate-figure", action="store_true")
    parser.add_argument("--figure-path", default=str(DEFAULT_FIGURES_DIR / DEFAULT_ATLAS_FIGURE_FILENAME))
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
