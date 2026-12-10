"""Stage 4 complementary cohort analyses and gated conditional secondary-target layer.

Keeps:
1. Primary three-target scope (CD19, MS4A1 [CD20], CD22) completely separated across platforms,
   modalities (RNA vs CITE-seq ADT vs microarray), sorting fractions, and cohorts.
2. Conditional secondary-target evaluation strictly gated by docs/release/stage3_target_data_eligibility.csv
   and isolated into its own output table (never mixed into primary three-target reports).
"""

from __future__ import annotations

import itertools
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from src.panels import APPROVED_TARGET_GENES
from src.provenance import record_analysis_provenance
from src.qc.data_contract import validate_data_contract

PROJECT_ROOT = Path(__file__).resolve().parent.parent
SECONDARY_CANDIDATE_MAP = {
    "TNFRSF13C (BAFF-R)": "TNFRSF13C",
    "CD79B": "CD79B",
    "ROR1": "ROR1",
    "CD37": "CD37",
}


def _find_gene_col_idx(adata: ad.AnnData, symbol: str) -> int | None:
    if symbol in adata.var_names:
        return int(adata.var_names.get_loc(symbol))
    if "gene_symbol" in adata.var.columns:
        matches = np.flatnonzero(adata.var["gene_symbol"].astype(str).to_numpy() == symbol)
        if matches.size > 0:
            return int(matches[0])
    if "feature_name" in adata.var.columns:
        matches = np.flatnonzero(adata.var["feature_name"].astype(str).to_numpy() == symbol)
        if matches.size > 0:
            return int(matches[0])
    return None


def _extract_sparse_cols(
    adata: ad.AnnData,
    genes: list[str],
    *,
    layer: str | None = "raw_counts",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    idx = pd.Index(adata.obs_names.astype(str))
    raw_cols: dict[str, np.ndarray] = {}
    norm_cols: dict[str, np.ndarray] = {}
    raw_src = adata.layers[layer] if layer is not None else None
    norm_src = adata.X
    for g in genes:
        gi = _find_gene_col_idx(adata, g)
        if gi is None:
            raw_cols[g] = np.full(adata.n_obs, np.nan, dtype=float)
            norm_cols[g] = np.full(adata.n_obs, np.nan, dtype=float)
            continue
        if raw_src is not None:
            rc = raw_src[:, gi]
            raw_cols[g] = (rc.toarray().ravel() if sparse.issparse(rc) else np.asarray(rc).ravel()).astype(float)
        nc = norm_src[:, gi]
        norm_cols[g] = (nc.toarray().ravel() if sparse.issparse(nc) else np.asarray(nc).ravel()).astype(float)
    return pd.DataFrame(raw_cols, index=idx), pd.DataFrame(norm_cols, index=idx)


def load_eligible_secondary_pairs(
    eligibility_csv: Path | str = PROJECT_ROOT / "docs" / "release" / "stage3_target_data_eligibility.csv",
) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    """Read Stage 3 eligibility matrix and return strictly ELIGIBLE_FOR_EXPRESSION_REVIEW secondary pairs."""
    elig = pd.read_csv(eligibility_csv)
    eligible_map: dict[str, list[str]] = {}
    for _, row in elig.iterrows():
        if str(row["target_tier"]) != "secondary_conditional":
            continue
        if str(row["combined_stage3_eligibility"]) == "ELIGIBLE_FOR_EXPRESSION_REVIEW":
            dis = str(row["disease"])
            sym = SECONDARY_CANDIDATE_MAP.get(str(row["target_gene"]), str(row["target_gene"]).split(" ")[0])
            eligible_map.setdefault(dis, []).append(sym)
    return elig, eligible_map


def analyze_gse153358_rna_and_adt(
    h5ad_path: Path | str = PROJECT_ROOT / "data" / "processed" / "gse153358_ball_citeseq_reconstructed.h5ad",
) -> pd.DataFrame:
    """Summarize donor/timepoint/celltype RNA detection and paired CD19/CD20/CD22 CITE-seq ADT in GSE153358."""
    adata = ad.read_h5ad(h5ad_path)
    validate_data_contract(adata, expected_assay_type="cite_seq", require_raw_counts=True)
    raw_rna, norm_rna = _extract_sparse_cols(adata, list(APPROVED_TARGET_GENES), layer="raw_counts")

    adt_raw_df = pd.DataFrame(
        np.asarray(adata.obsm["adt_raw_counts"], dtype=float),
        index=pd.Index(adata.obs_names.astype(str)),
        columns=["CD19", "MS4A1", "CD22"],
    )
    adt_norm_df = pd.DataFrame(
        np.asarray(adata.obsm["adt"], dtype=float),
        index=pd.Index(adata.obs_names.astype(str)),
        columns=["CD19", "MS4A1", "CD22"],
    )

    obs = adata.obs.copy()
    obs.index = obs.index.astype(str)
    rows: list[dict[str, Any]] = []
    for (donor, tp, ctype, overlap), grp in obs.groupby(
        ["donor_id", "timepoint", "published_celltype", "overlaps_gse130116"], sort=True
    ):
        cids = grp.index
        n_cells = int(len(cids))
        for sym in APPROVED_TARGET_GENES:
            rv = raw_rna.loc[cids, sym].to_numpy(dtype=float)
            nv = norm_rna.loc[cids, sym].to_numpy(dtype=float)
            ar = adt_raw_df.loc[cids, sym].to_numpy(dtype=float)
            an = adt_norm_df.loc[cids, sym].to_numpy(dtype=float)
            det = int(np.sum(rv > 0.0))
            rows.append(
                {
                    "dataset_accession": "GSE153358",
                    "superseries_accession": "GSE134759",
                    "non_independent_external_cohort": True,
                    "overlaps_gse130116_donor": bool(overlap),
                    "donor_id": str(donor),
                    "timepoint": str(tp),
                    "published_celltype": str(ctype),
                    "sorting_fraction": "1:5_CD19+_to_CD19-CD45+",
                    "gene_symbol": sym,
                    "adt_channel": "CD20" if sym == "MS4A1" else sym,
                    "n_cells": n_cells,
                    "rna_detected_cells": det,
                    "rna_detection_fraction": float(det / n_cells),
                    "rna_mean_raw_counts": float(np.mean(rv)),
                    "rna_mean_log1p_normalized": float(np.mean(nv)),
                    "adt_raw_mean_counts": float(np.mean(ar)),
                    "adt_raw_median_counts": float(np.median(ar)),
                    "adt_normalized_mean": float(np.mean(an)),
                    "adt_normalized_median": float(np.median(an)),
                }
            )
    return pd.DataFrame(rows)


def analyze_gse303064_mcl_scrna(
    h5ad_path: Path | str = PROJECT_ROOT / "data" / "processed" / "gse303064_mcl_scrna_reconstructed.h5ad",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Summarize donor/timepoint single-cell RNA detection and co-detection in GSE303064 MCL."""
    adata = ad.read_h5ad(h5ad_path)
    validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)
    raw_rna, norm_rna = _extract_sparse_cols(adata, list(APPROVED_TARGET_GENES), layer="raw_counts")

    obs = adata.obs.copy()
    obs.index = obs.index.astype(str)
    rows: list[dict[str, Any]] = []
    co_rows: list[dict[str, Any]] = []
    combos = [
        ("CD19", "MS4A1", "CD19+MS4A1"),
        ("CD19", "CD22", "CD19+CD22"),
        ("MS4A1", "CD22", "MS4A1+CD22"),
    ]
    for (patient, tp, sample_lbl, paired_flag), grp in obs.groupby(
        ["patient_id", "timepoint", "sample_label", "has_paired_primary_relapse"], sort=True
    ):
        cids = grp.index
        n_cells = int(len(cids))
        for sym in APPROVED_TARGET_GENES:
            rv = raw_rna.loc[cids, sym].to_numpy(dtype=float)
            nv = norm_rna.loc[cids, sym].to_numpy(dtype=float)
            det = int(np.sum(rv > 0.0))
            rows.append(
                {
                    "dataset_accession": "GSE303064",
                    "disease": "MCL",
                    "patient_id": str(patient),
                    "sample_label": str(sample_lbl),
                    "timepoint": str(tp),
                    "tissue_origin": str(grp["tissue_origin"].iloc[0]),
                    "has_paired_primary_relapse": bool(paired_flag),
                    "cell_annotation_status": "unsorted_whole_sample_no_author_cell_labels",
                    "raw_data_access_tier": "processed_geo_10x_h5_fastq_controlled_snd",
                    "gene_symbol": sym,
                    "n_cells": n_cells,
                    "rna_detected_cells": det,
                    "rna_detection_fraction": float(det / n_cells),
                    "rna_mean_raw_counts": float(np.mean(rv)),
                    "rna_mean_log1p_normalized": float(np.mean(nv)),
                }
            )
        d_cd19 = raw_rna.loc[cids, "CD19"].to_numpy(dtype=float) > 0.0
        d_ms4a1 = raw_rna.loc[cids, "MS4A1"].to_numpy(dtype=float) > 0.0
        d_cd22 = raw_rna.loc[cids, "CD22"].to_numpy(dtype=float) > 0.0
        det_map = {"CD19": d_cd19, "MS4A1": d_ms4a1, "CD22": d_cd22}
        for a, b, clabel in combos:
            both = int(np.sum(det_map[a] & det_map[b]))
            either = int(np.sum(det_map[a] | det_map[b]))
            co_rows.append(
                {
                    "dataset_accession": "GSE303064",
                    "disease": "MCL",
                    "patient_id": str(patient),
                    "sample_label": str(sample_lbl),
                    "timepoint": str(tp),
                    "has_paired_primary_relapse": bool(paired_flag),
                    "cell_annotation_status": "unsorted_whole_sample_no_author_cell_labels",
                    "combination_label": clabel,
                    "n_cells": n_cells,
                    "co_detected_cells": both,
                    "co_detection_fraction": float(both / n_cells),
                    "either_rna_detected_fraction": float(either / n_cells),
                    "surface_protein_coexpression_inferred": False,
                }
            )
        triple = int(np.sum(d_cd19 & d_ms4a1 & d_cd22))
        either3 = int(np.sum(d_cd19 | d_ms4a1 | d_cd22))
        co_rows.append(
            {
                "dataset_accession": "GSE303064",
                "disease": "MCL",
                "patient_id": str(patient),
                "sample_label": str(sample_lbl),
                "timepoint": str(tp),
                "has_paired_primary_relapse": bool(paired_flag),
                "cell_annotation_status": "unsorted_whole_sample_no_author_cell_labels",
                "combination_label": "CD19+MS4A1+CD22",
                "n_cells": n_cells,
                "co_detected_cells": triple,
                "co_detection_fraction": float(triple / n_cells),
                "either_rna_detected_fraction": float(either3 / n_cells),
                "surface_protein_coexpression_inferred": False,
            }
        )
    return pd.DataFrame(rows), pd.DataFrame(co_rows)


def analyze_gse153697_post_cart_case(
    h5ad_path: Path | str = PROJECT_ROOT / "data" / "processed" / "gse153697_ball_post_cart_reconstructed.h5ad",
) -> pd.DataFrame:
    """Summarize n=1 post-CD19 CAR-T B-ALL case study across T1/T2 x CD19pos/CD19neg groups."""
    adata = ad.read_h5ad(h5ad_path)
    validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)
    raw_rna, norm_rna = _extract_sparse_cols(adata, list(APPROVED_TARGET_GENES), layer="raw_counts")

    obs = adata.obs.copy()
    obs.index = obs.index.astype(str)
    rows: list[dict[str, Any]] = []
    for (hash_id, tp, sfrac), grp in obs.groupby(["hash_id", "timepoint", "sorting_fraction"], sort=True):
        cids = grp.index
        n_cells = int(len(cids))
        for sym in APPROVED_TARGET_GENES:
            rv = raw_rna.loc[cids, sym].to_numpy(dtype=float)
            nv = norm_rna.loc[cids, sym].to_numpy(dtype=float)
            det = int(np.sum(rv > 0.0))
            rows.append(
                {
                    "dataset_accession": "GSE153697",
                    "donor_id": "GSE153697_Pt1",
                    "case_study_n1_only": True,
                    "statistical_inference_permitted": False,
                    "hash_id": str(hash_id),
                    "timepoint": str(tp),
                    "sorting_fraction": str(sfrac),
                    "gene_symbol": sym,
                    "n_cells": n_cells,
                    "rna_detected_cells": det,
                    "rna_detection_fraction": float(det / n_cells),
                    "rna_mean_raw_counts": float(np.mean(rv)),
                    "rna_mean_log1p_normalized": float(np.mean(nv)),
                }
            )
    return pd.DataFrame(rows)


def analyze_gse132509_pediatric_cohorts(
    ball_h5ad: Path | str = PROJECT_ROOT / "data" / "processed" / "gse132509_pediatric_ball_reconstructed.h5ad",
    healthy_h5ad: Path | str = PROJECT_ROOT / "data" / "processed" / "gse132509_healthy_pediatric_bm_reconstructed.h5ad",
) -> pd.DataFrame:
    """Summarize diagnosis pediatric B-ALL separately from healthy pediatric PBMMC controls."""
    rows: list[dict[str, Any]] = []
    for label, path in [("pediatric_ball_diagnosis_only", ball_h5ad), ("healthy_pediatric_bm_reference", healthy_h5ad)]:
        adata = ad.read_h5ad(path)
        validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)
        raw_rna, norm_rna = _extract_sparse_cols(adata, list(APPROVED_TARGET_GENES), layer="raw_counts")
        obs = adata.obs.copy()
        obs.index = obs.index.astype(str)
        for (donor, subt, ctype), grp in obs.groupby(["donor_id", "subtype", "published_celltype"], sort=True):
            cids = grp.index
            n_cells = int(len(cids))
            for sym in APPROVED_TARGET_GENES:
                rv = raw_rna.loc[cids, sym].to_numpy(dtype=float)
                nv = norm_rna.loc[cids, sym].to_numpy(dtype=float)
                det = int(np.sum(rv > 0.0))
                rows.append(
                    {
                        "dataset_accession": "GSE132509",
                        "cohort_role": label,
                        "diagnosis_only": label == "pediatric_ball_diagnosis_only",
                        "paired_relapse_validation_cohort": False,
                        "pre_t_all_excluded": True,
                        "donor_id": str(donor),
                        "subtype": str(subt),
                        "published_celltype": str(ctype),
                        "gene_symbol": sym,
                        "n_cells": n_cells,
                        "rna_detected_cells": det,
                        "rna_detection_fraction": float(det / n_cells),
                        "rna_mean_raw_counts": float(np.mean(rv)),
                        "rna_mean_log1p_normalized": float(np.mean(nv)),
                        "note": (
                            "Healthy PBMMC 'B cells + Mono' clusters monocytes with B cells."
                            if str(ctype) == "B cells + Mono"
                            else "Author-annotated cell cluster."
                        ),
                    }
                )
    return pd.DataFrame(rows)


def analyze_roider2020_dlbcl_rln(
    h5ad_path: Path | str = PROJECT_ROOT / "data" / "processed" / "roider2020_dlbcl_rln_reconstructed.h5ad",
) -> pd.DataFrame:
    """Summarize unsorted nodal DLBCL1-3 vs reactive LN rLN1-3 B-cell populations."""
    adata = ad.read_h5ad(h5ad_path)
    validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)
    raw_rna, norm_rna = _extract_sparse_cols(adata, list(APPROVED_TARGET_GENES), layer="raw_counts")

    obs = adata.obs.copy()
    obs.index = obs.index.astype(str)
    rows: list[dict[str, Any]] = []
    for (cond, donor, pop), grp in obs.groupby(["condition", "donor_id", "published_population"], sort=True):
        cids = grp.index
        n_cells = int(len(cids))
        for sym in APPROVED_TARGET_GENES:
            rv = raw_rna.loc[cids, sym].to_numpy(dtype=float)
            nv = norm_rna.loc[cids, sym].to_numpy(dtype=float)
            det = int(np.sum(rv > 0.0))
            rows.append(
                {
                    "dataset_accession": "ROIDER_2020_HEIDATA",
                    "disease_context": "LBCL_unsorted_cross_check",
                    "condition": str(cond),
                    "donor_id": str(donor),
                    "published_population": str(pop),
                    "sorting_fraction": "unsorted_lymph_node",
                    "gene_symbol": sym,
                    "n_cells": n_cells,
                    "rna_detected_cells": det,
                    "rna_detection_fraction": float(det / n_cells),
                    "rna_mean_raw_counts": float(np.mean(rv)),
                    "rna_mean_log1p_normalized": float(np.mean(nv)),
                }
            )
    return pd.DataFrame(rows)


def analyze_gated_secondary_targets(
    processed_dir: Path | str = PROJECT_ROOT / "data" / "processed",
    eligibility_csv: Path | str = PROJECT_ROOT / "docs" / "release" / "stage3_target_data_eligibility.csv",
) -> pd.DataFrame:
    """Evaluate ONLY disease-target pairs passing Stage 3 eligibility (ELIGIBLE_FOR_EXPRESSION_REVIEW)."""
    p_dir = Path(processed_dir)
    elig_df, eligible_map = load_eligible_secondary_pairs(eligibility_csv)
    rows: list[dict[str, Any]] = []

    def _add_sc_summary(
        *,
        disease: str,
        accession: str,
        h5ad_name: str,
        cohort_note: str,
        filter_fn=None,
    ) -> None:
        genes = eligible_map.get(disease, [])
        if not genes:
            return
        adata = ad.read_h5ad(p_dir / h5ad_name)
        validate_data_contract(adata, require_raw_counts=True)
        if filter_fn is not None:
            mask = filter_fn(adata.obs)
            adata = adata[mask]
        raw_rna, norm_rna = _extract_sparse_cols(adata, genes, layer="raw_counts")
        donors = adata.obs["donor_id"].astype(str) if "donor_id" in adata.obs.columns else adata.obs["patient_id"].astype(str)
        for sym in genes:
            rv_all = raw_rna[sym].to_numpy(dtype=float)
            nv_all = norm_rna[sym].to_numpy(dtype=float)
            donor_fracs = []
            for d_val in donors.unique():
                m = (donors == d_val).to_numpy()
                donor_fracs.append(float(np.mean(rv_all[m] > 0.0)))
            rows.append(
                {
                    "layer": "secondary_conditional_gated",
                    "disease": disease,
                    "gene_symbol": sym,
                    "dataset_accession": accession,
                    "platform_type": "scrna_seq",
                    "metric_name": "donor_mean_rna_detection_fraction_raw_counts_gt_0",
                    "metric_value": float(np.mean(donor_fracs)),
                    "cell_level_detection_fraction": float(np.mean(rv_all > 0.0)),
                    "mean_log1p_normalized": float(np.mean(nv_all)),
                    "n_donors": int(donors.nunique()),
                    "n_cells": int(adata.n_obs),
                    "stage3_eligibility": "ELIGIBLE_FOR_EXPRESSION_REVIEW",
                    "caveat": cohort_note,
                }
            )

    # 1. LBCL eligible: TNFRSF13C, CD79B, ROR1, CD37
    _add_sc_summary(
        disease="LBCL",
        accession="GSE182434",
        h5ad_name="gse182434_lbcl_malignant_bcells_reconstructed.h5ad",
        cohort_note="FACS-sorted CD19+/CD20+ malignant DLBCL B cells (4 donors).",
    )
    _add_sc_summary(
        disease="LBCL",
        accession="ROIDER_2020_HEIDATA",
        h5ad_name="roider2020_dlbcl_rln_reconstructed.h5ad",
        cohort_note="Unsorted DLBCL1-3 MalignantB population only.",
        filter_fn=lambda o: (o["condition"] == "DLBCL") & (o["published_population"] == "MalignantB"),
    )

    # 2. MCL eligible: TNFRSF13C, CD79B, ROR1 (CD37 explicitly excluded = PENDING_VERIFICATION)
    mcl_genes = eligible_map.get("MCL", [])
    if mcl_genes:
        mcl_ad = ad.read_h5ad(p_dir / "gse32018_mcl_bulk_reconstructed.h5ad")
        validate_data_contract(mcl_ad, expected_assay_type="bulk_microarray", require_raw_counts=False)
        is_mcl = (mcl_ad.obs["condition"].astype(str) == "malignant").to_numpy()
        is_ctrl = (mcl_ad.obs["condition"].astype(str) == "normal_b_cell").to_numpy()
        X_arr = np.asarray(mcl_ad.X, dtype=float)
        for sym in mcl_genes:
            gi = _find_gene_col_idx(mcl_ad, sym)
            if gi is None:
                continue
            m_mean = float(np.mean(X_arr[is_mcl, gi]))
            c_mean = float(np.mean(X_arr[is_ctrl, gi]))
            rows.append(
                {
                    "layer": "secondary_conditional_gated",
                    "disease": "MCL",
                    "gene_symbol": sym,
                    "dataset_accession": "GSE32018",
                    "platform_type": "bulk_microarray",
                    "metric_name": "mcl_minus_all_ctrl_log2_ratio_diff",
                    "metric_value": float(m_mean - c_mean),
                    "cell_level_detection_fraction": np.nan,
                    "mean_log1p_normalized": m_mean,
                    "n_donors": int(np.sum(is_mcl)),
                    "n_cells": 0,
                    "stage3_eligibility": "ELIGIBLE_FOR_EXPRESSION_REVIEW",
                    "caveat": f"Bulk log2 ratio MCL mean={m_mean:.3f} vs Ctrl={c_mean:.3f}; CD37 excluded pending MCL subgroup verification.",
                }
            )
        _add_sc_summary(
            disease="MCL",
            accession="GSE303064",
            h5ad_name="gse303064_mcl_scrna_reconstructed.h5ad",
            cohort_note="Unsorted 20 MCL samples (11 patients; no author cell-type labels).",
        )

    # 3. R/R B-ALL eligible: TNFRSF13C ONLY (CD79B, ROR1, CD37 excluded per Stage 3 eligibility CSV)
    _add_sc_summary(
        disease="R/R B-ALL",
        accession="GSE130116",
        h5ad_name="gse130116_rr_ball_bcells_reconstructed.h5ad",
        cohort_note="1:5 CD19+/CD19-CD45+ sorted B-lineage ALL (7 patients); CD79B/CD37/ROR1 excluded.",
        filter_fn=lambda o: o["treatment_status"].isin(["diagnosis", "relapse"]),
    )
    _add_sc_summary(
        disease="R/R B-ALL",
        accession="GSE132509",
        h5ad_name="gse132509_pediatric_ball_reconstructed.h5ad",
        cohort_note="Diagnosis-only pediatric B-ALL blast clusters (ETV6-RUNX1, HHD).",
        filter_fn=lambda o: o["published_celltype"].astype(str).str.startswith(("ETV6", "HHD")),
    )

    return pd.DataFrame(rows).sort_values(
        ["disease", "gene_symbol", "dataset_accession"], kind="mergesort"
    ).reset_index(drop=True)


def run_all_stage4_complementary_analyses(
    *,
    processed_dir: Path | str = PROJECT_ROOT / "data" / "processed",
    tables_dir: Path | str = PROJECT_ROOT / "results" / "tables",
) -> dict[str, Path]:
    """Execute all Stage 4 complementary cohort and gated secondary-target analyses."""
    p_dir = Path(processed_dir)
    t_dir = Path(tables_dir)
    t_dir.mkdir(parents=True, exist_ok=True)

    df_153 = analyze_gse153358_rna_and_adt(p_dir / "gse153358_ball_citeseq_reconstructed.h5ad")
    df_303, df_303_co = analyze_gse303064_mcl_scrna(p_dir / "gse303064_mcl_scrna_reconstructed.h5ad")
    df_153697 = analyze_gse153697_post_cart_case(p_dir / "gse153697_ball_post_cart_reconstructed.h5ad")
    df_132 = analyze_gse132509_pediatric_cohorts(
        p_dir / "gse132509_pediatric_ball_reconstructed.h5ad",
        p_dir / "gse132509_healthy_pediatric_bm_reconstructed.h5ad",
    )
    df_roi = analyze_roider2020_dlbcl_rln(p_dir / "roider2020_dlbcl_rln_reconstructed.h5ad")
    df_sec = analyze_gated_secondary_targets(processed_dir=p_dir)

    out_paths = {
        "gse153358_rna_adt": t_dir / "stage4_gse153358_ball_rna_adt_summary.csv",
        "gse303064_primary": t_dir / "stage4_gse303064_mcl_primary_targets_summary.csv",
        "gse303064_codetection": t_dir / "stage4_gse303064_mcl_codetection_summary.csv",
        "gse153697_case": t_dir / "stage4_gse153697_post_cart_case_summary.csv",
        "gse132509_pediatric": t_dir / "stage4_gse132509_pediatric_ball_and_healthy_summary.csv",
        "roider2020_dlbcl_rln": t_dir / "stage4_roider2020_dlbcl_rln_summary.csv",
        "secondary_eligible": t_dir / "stage4_secondary_targets_eligible_summary.csv",
    }
    df_153.to_csv(out_paths["gse153358_rna_adt"], index=False)
    df_303.to_csv(out_paths["gse303064_primary"], index=False)
    df_303_co.to_csv(out_paths["gse303064_codetection"], index=False)
    df_153697.to_csv(out_paths["gse153697_case"], index=False)
    df_132.to_csv(out_paths["gse132509_pediatric"], index=False)
    df_roi.to_csv(out_paths["roider2020_dlbcl_rln"], index=False)
    df_sec.to_csv(out_paths["secondary_eligible"], index=False)

    prov_path = t_dir / "stage4_complementary_provenance.json"
    record_analysis_provenance(
        analysis_name="stage4_complementary_and_gated_secondary_analyses",
        output_path=prov_path,
        input_files=[
            p_dir / "gse153358_ball_citeseq_reconstructed.h5ad",
            p_dir / "gse303064_mcl_scrna_reconstructed.h5ad",
            p_dir / "gse153697_ball_post_cart_reconstructed.h5ad",
            p_dir / "gse132509_pediatric_ball_reconstructed.h5ad",
            p_dir / "gse132509_healthy_pediatric_bm_reconstructed.h5ad",
            p_dir / "roider2020_dlbcl_rln_reconstructed.h5ad",
        ],
        config_files=[
            PROJECT_ROOT / "config" / "dataset_manifest.yaml",
            PROJECT_ROOT / "docs" / "release" / "stage3_target_data_eligibility.csv",
        ],
        parameters={
            "primary_targets": list(APPROVED_TARGET_GENES),
            "secondary_gate": "ELIGIBLE_FOR_EXPRESSION_REVIEW_only",
        },
        datasets=[
            "GSE153358",
            "GSE303064",
            "GSE153697",
            "GSE132509",
            "ROIDER_2020_HEIDATA",
        ],
        extra_metadata={k: str(v.relative_to(PROJECT_ROOT)) for k, v in out_paths.items()},
    )
    out_paths["provenance"] = prov_path
    return out_paths
