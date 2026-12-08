"""Donor-aware single-cell target co-expression and combination analysis for CARTAtlas."""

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

from src.development_atlas import normalize_input_data  # noqa: E402
from src.disease_analysis import (  # noqa: E402
    _check_single_cohort_integrity,
    validate_approved_disease,
    validate_cohort_dataset,
)
from src.panels import DEFAULT_CONFIG_DIR, validate_cart_target_candidate  # noqa: E402
from src.provenance import record_analysis_provenance  # noqa: E402


DEFAULT_TABLES_DIR = PROJECT_ROOT / "results" / "tables"
DEFAULT_FIGURES_DIR = PROJECT_ROOT / "results" / "figures"
DEFAULT_DONOR_METRICS_FILENAME = "coexpression_donor_metrics.csv"
DEFAULT_SUMMARY_FILENAME = "coexpression_summary.csv"
DEFAULT_PROVENANCE_FILENAME = "coexpression_provenance.json"
DEFAULT_FIGURE_FILENAME = "07_target_coexpression_combinations.png"

COEXPRESSION_CAVEAT_FLAGS = (
    "single_cell_rna_coexpression_does_not_prove_surface_protein_coexpression",
    "dual_target_superiority_not_assumed_from_rna_alone",
    "serial_vs_tandem_vs_bicistronic_car_efficacy_requires_preclinical_clinical_validation",
)

DEFAULT_COMBINATIONS_BY_DISEASE: dict[str, list[tuple[str, ...]]] = {
    "LBCL": [
        ("CD19", "CD22"),
        ("CD19", "CD79B"),
        ("CD19", "CD37"),
        ("CD37", "CD72"),
        ("CD79B", "TNFRSF13C"),
    ],
    "MCL": [
        ("CD19", "CD22"),
        ("CD19", "ROR1"),
        ("CD19", "CD79B"),
        ("CD19", "CD37"),
        ("CD79B", "TNFRSF13C"),
    ],
    "R/R B-ALL": [
        ("CD19", "CD22"),
        ("CD19", "CD72"),
        ("CD22", "CD72"),
        ("CD19", "CD38"),
        ("CD19", "CD24"),
    ],
}

_AGGREGATED_TABLE_MARKERS = {
    "donor_count",
    "rna_mean_expression",
    "rna_median_expression",
    "cell_count",
}


def _validate_single_cell_input(
    expr_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    *,
    modality: str,
    donor_col: str,
    cell_id_col: str | None,
) -> pd.DataFrame:
    if str(modality).strip().lower() != "single_cell":
        raise ValueError(
            f"Co-expression analysis strictly requires single-cell data (modality='single_cell'); "
            f"got modality='{modality}'. Same-cell co-expression cannot be inferred from bulk or "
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
                    f"Co-expression requires single-cell observations; metadata column '{col}' "
                    f"contains non-single-cell values: {disallowed}."
                )

    found_agg = sorted(
        _AGGREGATED_TABLE_MARKERS.intersection(set(meta_df.columns) | set(expr_df.columns))
    )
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
    else:
        if expr_df.index.nunique() != len(expr_df):
            raise ValueError("Single-cell expression index must contain unique cell identifiers.")

    meta[donor_col] = meta[donor_col].astype(str).str.strip()
    return meta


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
        for sym in cleaned:
            validate_cart_target_candidate(sym, disease=disease, config_dir=config_dir)
        label = " + ".join(cleaned)
        if label not in seen_labels:
            validated.append(tuple(cleaned))
            seen_labels.add(label)
    return validated


def _iqr(series: pd.Series) -> float:
    vals = pd.to_numeric(series, errors="coerce").dropna().to_numpy(dtype=float)
    if vals.size == 0:
        return np.nan
    return float(np.percentile(vals, 75) - np.percentile(vals, 25))


def analyze_target_coexpression(
    disease: str,
    combinations: Sequence[Sequence[str]] | None = None,
    *,
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    modality: str = "single_cell",
    dataset_accession: str = "UNSPECIFIED_SC",
    donor_col: str = "donor_id",
    cell_id_col: str | None = None,
    subtype_col: str | None = "subtype",
    treatment_col: str | None = "treatment_status",
    expr_threshold: float = 0.0,
    sensitivity_thresholds: Sequence[float] | None = None,
    config_dir: Path | str | None = None,
    manifest_path: Path | str | None = None,
    require_manifest: bool = False,
) -> dict[str, Any]:
    """
    Quantify donor-aware pairwise and multi-target single-cell RNA co-expression,
    union coverage, and simulated single-antigen loss across approved disease strata.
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

    expr_df, meta_raw, _ = normalize_input_data(
        adata=adata,
        h5ad_path=h5ad_path,
        expression_df=expression_df,
        metadata_df=metadata_df,
        layer=layer,
        genes=combo_genes,
    )
    meta = _validate_single_cell_input(
        expr_df,
        meta_raw,
        modality=modality,
        donor_col=donor_col,
        cell_id_col=cell_id_col,
    )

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

    thresholds = list(sensitivity_thresholds) if sensitivity_thresholds is not None else [float(expr_threshold)]
    if not thresholds:
        raise ValueError("sensitivity_thresholds cannot be empty.")

    caveats_joined = ";".join(COEXPRESSION_CAVEAT_FLAGS)
    donor_rows: list[dict[str, Any]] = []

    for (subtype_val, treat_val, donor_id), grp_meta in meta.groupby(
        ["_subtype", "_treatment_status", donor_col], sort=False
    ):
        cell_ids = grp_meta.index
        n_cells = int(len(cell_ids))
        stratum_parts = [p for p in (subtype_val, treat_val) if p and p != "unspecified"]
        stratum_label = " | ".join(stratum_parts) if stratum_parts else "all_cells"

        for thresh in thresholds:
            thresh_val = float(thresh)
            for combo in validated_combos:
                combo_label = " + ".join(combo)
                combo_size = len(combo)
                target_a = combo[0]
                target_b = combo[1] if combo_size == 2 else ""
                missing = [sym for sym in combo if sym not in expr_df.columns]

                if missing:
                    donor_rows.append(
                        {
                            "disease": disease,
                            "disease_category": disease_category,
                            "dataset_accession": dataset_accession,
                            "modality": "single_cell",
                            "subtype": subtype_val,
                            "treatment_status": treat_val,
                            "stratum_label": stratum_label,
                            "donor_id": donor_id,
                            "cell_count": n_cells,
                            "combination_label": combo_label,
                            "target_a": target_a,
                            "target_b": target_b,
                            "targets_json": json.dumps(list(combo)),
                            "combo_size": combo_size,
                            "expr_threshold": thresh_val,
                            "combination_measurement_status": "missing_target_in_dataset",
                            "missing_targets": ";".join(missing),
                            "all_positive_count": np.nan,
                            "all_positive_pct": np.nan,
                            "both_positive_count": np.nan,
                            "both_positive_pct": np.nan,
                            "target_a_only_count": np.nan,
                            "target_a_only_pct": np.nan,
                            "target_b_only_count": np.nan,
                            "target_b_only_pct": np.nan,
                            "partial_multi_positive_count": np.nan,
                            "partial_multi_positive_pct": np.nan,
                            "single_positive_total_count": np.nan,
                            "single_positive_total_pct": np.nan,
                            "all_negative_count": np.nan,
                            "all_negative_pct": np.nan,
                            "union_coverage_count": np.nan,
                            "union_coverage_pct": np.nan,
                            "residual_coverage_if_target_a_lost_pct": np.nan,
                            "residual_coverage_if_target_b_lost_pct": np.nan,
                            "residual_coverage_if_cd19_lost_pct": np.nan,
                            "min_single_loss_residual_coverage_pct": np.nan,
                            "residual_coverage_by_lost_target_json": "{}",
                            "caveat_flags": caveats_joined,
                            "rna_proves_surface_density": False,
                            "dual_target_superiority_proven": False,
                        }
                    )
                    continue

                pos_map: dict[str, np.ndarray] = {}
                for sym in combo:
                    vals = pd.to_numeric(expr_df.loc[cell_ids, sym], errors="coerce").to_numpy(
                        dtype=float
                    )
                    if np.isnan(vals).any():
                        raise ValueError(
                            f"Gene '{sym}' contains NaN values in donor '{donor_id}' ({stratum_label})."
                        )
                    pos_map[sym] = vals > thresh_val

                pos_matrix = np.column_stack([pos_map[sym] for sym in combo])
                pos_sum = pos_matrix.sum(axis=1)

                all_pos_cnt = int((pos_sum == combo_size).sum())
                all_neg_cnt = int((pos_sum == 0).sum())
                union_cnt = n_cells - all_neg_cnt
                single_pos_total_cnt = int((pos_sum == 1).sum())

                all_pos_pct = float(all_pos_cnt / n_cells * 100.0)
                all_neg_pct = float(all_neg_cnt / n_cells * 100.0)
                union_pct = float(100.0 - all_neg_pct)
                single_pos_total_pct = float(single_pos_total_cnt / n_cells * 100.0)

                if combo_size == 2:
                    both_pos_cnt: Any = all_pos_cnt
                    both_pos_pct = all_pos_pct
                    a_only_cnt: Any = int((pos_map[target_a] & (~pos_map[target_b])).sum())
                    b_only_cnt: Any = int(((~pos_map[target_a]) & pos_map[target_b]).sum())
                    a_only_pct = float(a_only_cnt / n_cells * 100.0)
                    b_only_pct = float(b_only_cnt / n_cells * 100.0)
                    partial_cnt = 0
                    partial_pct = 0.0
                else:
                    both_pos_cnt = np.nan
                    both_pos_pct = np.nan
                    a_only_cnt = np.nan
                    b_only_cnt = np.nan
                    a_only_pct = np.nan
                    b_only_pct = np.nan
                    partial_cnt = int(((pos_sum >= 1) & (pos_sum < combo_size)).sum())
                    partial_pct = float(partial_cnt / n_cells * 100.0)

                residual_map: dict[str, float] = {}
                for idx, lost_sym in enumerate(combo):
                    remaining_cols = np.delete(pos_matrix, idx, axis=1)
                    retained_any = remaining_cols.any(axis=1)
                    residual_map[lost_sym] = float(retained_any.mean() * 100.0)

                res_a_lost = residual_map[target_a]
                res_b_lost = residual_map[target_b] if combo_size == 2 else np.nan
                res_cd19_lost = residual_map["CD19"] if "CD19" in residual_map else np.nan
                min_residual = float(min(residual_map.values()))

                donor_rows.append(
                    {
                        "disease": disease,
                        "disease_category": disease_category,
                        "dataset_accession": dataset_accession,
                        "modality": "single_cell",
                        "subtype": subtype_val,
                        "treatment_status": treat_val,
                        "stratum_label": stratum_label,
                        "donor_id": donor_id,
                        "cell_count": n_cells,
                        "combination_label": combo_label,
                        "target_a": target_a,
                        "target_b": target_b,
                        "targets_json": json.dumps(list(combo)),
                        "combo_size": combo_size,
                        "expr_threshold": thresh_val,
                        "combination_measurement_status": "measured",
                        "missing_targets": "",
                        "all_positive_count": all_pos_cnt,
                        "all_positive_pct": all_pos_pct,
                        "both_positive_count": both_pos_cnt,
                        "both_positive_pct": both_pos_pct,
                        "target_a_only_count": a_only_cnt,
                        "target_a_only_pct": a_only_pct,
                        "target_b_only_count": b_only_cnt,
                        "target_b_only_pct": b_only_pct,
                        "partial_multi_positive_count": partial_cnt,
                        "partial_multi_positive_pct": partial_pct,
                        "single_positive_total_count": single_pos_total_cnt,
                        "single_positive_total_pct": single_pos_total_pct,
                        "all_negative_count": all_neg_cnt,
                        "all_negative_pct": all_neg_pct,
                        "union_coverage_count": union_cnt,
                        "union_coverage_pct": union_pct,
                        "residual_coverage_if_target_a_lost_pct": res_a_lost,
                        "residual_coverage_if_target_b_lost_pct": res_b_lost,
                        "residual_coverage_if_cd19_lost_pct": res_cd19_lost,
                        "min_single_loss_residual_coverage_pct": min_residual,
                        "residual_coverage_by_lost_target_json": json.dumps(residual_map),
                        "caveat_flags": caveats_joined,
                        "rna_proves_surface_density": False,
                        "dual_target_superiority_proven": False,
                    }
                )

    donor_metrics_df = pd.DataFrame(donor_rows)
    donor_metrics_df = donor_metrics_df.sort_values(
        ["disease", "stratum_label", "expr_threshold", "combination_label", "donor_id"],
        kind="mergesort",
    ).reset_index(drop=True)

    pct_metrics_to_aggregate = (
        "all_positive_pct",
        "both_positive_pct",
        "target_a_only_pct",
        "target_b_only_pct",
        "partial_multi_positive_pct",
        "single_positive_total_pct",
        "all_negative_pct",
        "union_coverage_pct",
        "residual_coverage_if_target_a_lost_pct",
        "residual_coverage_if_target_b_lost_pct",
        "residual_coverage_if_cd19_lost_pct",
        "min_single_loss_residual_coverage_pct",
    )

    summary_group_cols = [
        "disease",
        "disease_category",
        "dataset_accession",
        "modality",
        "subtype",
        "treatment_status",
        "stratum_label",
        "combination_label",
        "target_a",
        "target_b",
        "targets_json",
        "combo_size",
        "expr_threshold",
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
            stratum,
            combo_label,
            t_a,
            t_b,
            t_json,
            c_size,
            thresh_val,
            meas_status,
        ) = keys

        row: dict[str, Any] = {
            "disease": dis,
            "disease_category": dis_cat,
            "dataset_accession": acc,
            "modality": mod,
            "subtype": subt,
            "treatment_status": treat,
            "stratum_label": stratum,
            "combination_label": combo_label,
            "target_a": t_a,
            "target_b": t_b,
            "targets_json": t_json,
            "combo_size": int(c_size),
            "expr_threshold": float(thresh_val),
            "combination_measurement_status": meas_status,
            "donor_count": int(grp["donor_id"].nunique()),
            "cell_count": int(grp["cell_count"].sum()),
        }

        for metric_col in pct_metrics_to_aggregate:
            vals = pd.to_numeric(grp[metric_col], errors="coerce").dropna()
            if meas_status == "measured" and not vals.empty:
                row[f"{metric_col}_mean"] = float(vals.mean())
                row[f"{metric_col}_median"] = float(vals.median())
                row[f"{metric_col}_iqr"] = _iqr(vals)
            else:
                row[f"{metric_col}_mean"] = np.nan
                row[f"{metric_col}_median"] = np.nan
                row[f"{metric_col}_iqr"] = np.nan

        row["caveat_flags"] = caveats_joined
        row["rna_proves_surface_density"] = False
        row["dual_target_superiority_proven"] = False
        summary_rows.append(row)

    summary_df = pd.DataFrame(summary_rows)
    summary_df = summary_df.sort_values(
        ["disease", "stratum_label", "expr_threshold", "combo_size", "combination_label"],
        kind="mergesort",
    ).reset_index(drop=True)

    return {
        "disease": disease,
        "disease_category": disease_category,
        "dataset_accession": dataset_accession,
        "modality": "single_cell",
        "donor_metrics_df": donor_metrics_df,
        "summary_df": summary_df,
        "combinations_evaluated": [list(c) for c in validated_combos],
        "caveat_flags": list(COEXPRESSION_CAVEAT_FLAGS),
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
    """Export donor-level and summary co-expression CSVs, provenance JSON, and optional Figure 7."""
    result_list = [results] if isinstance(results, dict) else list(results)
    if not result_list:
        raise ValueError("At least one co-expression result dictionary is required.")

    donor_df = pd.concat([r["donor_metrics_df"] for r in result_list], ignore_index=True)
    summary_df = pd.concat([r["summary_df"] for r in result_list], ignore_index=True)

    tables_dir = Path(output_tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    donor_path = tables_dir / DEFAULT_DONOR_METRICS_FILENAME
    summary_path = tables_dir / DEFAULT_SUMMARY_FILENAME
    prov_out = Path(provenance_path) if provenance_path is not None else tables_dir / DEFAULT_PROVENANCE_FILENAME

    donor_df.to_csv(donor_path, index=False)
    summary_df.to_csv(summary_path, index=False)

    cfg_dir = Path(config_dir) if config_dir is not None else DEFAULT_CONFIG_DIR
    prov_record = record_analysis_provenance(
        analysis_name="single_cell_target_coexpression_analysis",
        output_path=prov_out,
        input_files=list(input_files or []),
        config_files=[
            cfg_dir / "target_panels.yaml",
            cfg_dir / "disease_panels.yaml",
            cfg_dir / "dataset_manifest.yaml",
        ],
        parameters={
            "modality": "single_cell",
            "diseases": sorted({r["disease"] for r in result_list}),
            "cross_cohort_pooling": False,
        },
        datasets=[r["dataset_accession"] for r in result_list],
        disclaimers=list(COEXPRESSION_CAVEAT_FLAGS),
        extra_metadata={
            "coexpression_donor_metrics_csv": str(donor_path),
            "coexpression_summary_csv": str(summary_path),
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


def _parse_combo_arg(raw_combo: str) -> tuple[str, ...]:
    parts = [p.strip() for p in raw_combo.split("+") if p.strip()]
    return tuple(parts)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments for Phase 5 single-cell target co-expression analysis."""
    parser = argparse.ArgumentParser(
        description="Analyze single-cell CAR-T target co-expression combinations (strictly single-cell)."
    )
    parser.add_argument(
        "--disease",
        required=True,
        choices=["LBCL", "MCL", "R/R B-ALL"],
        help="Approved disease entity.",
    )
    parser.add_argument("--h5ad", required=True, help="Path to single-cell .h5ad input file.")
    parser.add_argument("--dataset-accession", required=True, help="Registered GEO dataset accession.")
    parser.add_argument(
        "--combinations",
        nargs="+",
        default=None,
        help="Optional target combinations formatted as A+B or A+B+C (e.g., CD19+CD22 CD19+CD79B).",
    )
    parser.add_argument(
        "--thresholds",
        nargs="+",
        type=float,
        default=[0.0],
        help="Expression positivity threshold(s) for sensitivity evaluation (default: 0.0).",
    )
    parser.add_argument("--donor-col", default="donor_id", help="Donor ID column in adata.obs.")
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
    combos = [_parse_combo_arg(raw) for raw in args.combinations] if args.combinations else None
    res = analyze_target_coexpression(
        args.disease,
        combinations=combos,
        h5ad_path=args.h5ad,
        modality="single_cell",
        dataset_accession=args.dataset_accession,
        donor_col=args.donor_col,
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
