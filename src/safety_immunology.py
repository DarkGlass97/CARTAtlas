"""Normal-tissue on-target/off-tumor safety profiler and TME/CAR-T context module for CARTAtlas."""

import argparse
from pathlib import Path
import sys
from typing import Any, Sequence

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.development_atlas import normalize_input_data, normalize_tissue_name  # noqa: E402
from src.disease_analysis import (  # noqa: E402
    _check_single_cohort_integrity,
    validate_approved_disease,
    validate_cohort_dataset,
)
from src.panels import (  # noqa: E402
    APPROVED_DISEASES,
    DEFAULT_CONFIG_DIR,
    get_primary_reference_targets,
    validate_cart_target_candidate,
)
from src.provenance import record_analysis_provenance  # noqa: E402


DEFAULT_TABLES_DIR = PROJECT_ROOT / "results" / "tables"
DEFAULT_FIGURES_DIR = PROJECT_ROOT / "results" / "figures"
DEFAULT_SAFETY_FILENAME = "safety_normal_tissue_profile.csv"
DEFAULT_TME_FILENAME = "immunology_tme_cart_context.csv"
DEFAULT_PROVENANCE_FILENAME = "safety_immunology_provenance.json"
DEFAULT_FIGURE_FILENAME = "09_safety_and_tme_context.png"

MISSING_PROTEIN_EVIDENCE = "missing_protein_evidence"
TISSUE_NOT_SAMPLED = "tissue_not_sampled"

SAFETY_CAVEAT_FLAGS = (
    "rna_absence_does_not_prove_protein_absence",
    "low_normal_tissue_rna_does_not_guarantee_safety",
    "missing_protein_evidence_never_implies_safety",
    "research_and_educational_use_only_not_for_clinical_decision_support",
)

ALLOWED_ENGINEERING_EVIDENCE_TIERS = (
    "computational_observation",
    "preclinical_evidence",
    "clinical_evidence",
    "mechanistic_hypothesis",
)

TME_SIGNATURE_GENES: dict[str, tuple[str, ...]] = {
    "t_cell_activation_cytotoxicity": (
        "CD3D",
        "CD3E",
        "CD8A",
        "CD4",
        "GZMB",
        "PRF1",
        "IFNG",
        "IL2RA",
    ),
    "t_cell_exhaustion_checkpoints": (
        "PDCD1",
        "LAG3",
        "HAVCR2",
        "TIGIT",
        "TOX",
        "CTLA4",
    ),
    "t_cell_memory_persistence": (
        "TCF7",
        "LEF1",
        "CCR7",
        "SELL",
        "IL7R",
    ),
    "immunosuppressive_tme": (
        "FOXP3",
        "IL10",
        "TGFB1",
        "IDO1",
        "CD274",
    ),
}

CRITICAL_NORMAL_TISSUES: tuple[str, ...] = (
    "brain_cortex",
    "heart_left_ventricle",
    "lung",
    "liver",
    "kidney_cortex",
    "pancreas",
    "colon_transverse",
    "whole_blood",
    "bone_marrow",
    "spleen",
    "lymph_node",
    "granulocytes_neutrophils",
    "activated_t_cells",
    "vascular_endothelium",
)

_UNIPROT_TOPOLOGY_AND_LIABILITIES: dict[str, dict[str, Any]] = {
    "CD19": {
        "extracellular_topology": "Single-pass type I membrane protein; extracellular Ig-like domains (aa 20-291)",
        "b_lineage_depletion_liability": "Normal B-cell aplasia and hypogammaglobulinemia (Pro-B through Memory B / Plasmablast).",
        "non_bcell_off_tumor_liability": "Minimal non-B-cell somatic expression; neurotoxicity/ICANS mechanism remains under investigation.",
        "non_bcell_liability_flag": False,
    },
    "MS4A1": {
        "extracellular_topology": "Four-pass transmembrane protein; two extracellular loops (ECL1, ECL2 aa 142-184)",
        "b_lineage_depletion_liability": "Normal B-cell depletion from Small Pre-BII through Memory B (spares Pro-B and Plasma Cell).",
        "non_bcell_off_tumor_liability": "Minor CD20dim T-cell subset reported in peripheral blood; minimal solid-organ expression.",
        "non_bcell_liability_flag": False,
    },
    "CD22": {
        "extracellular_topology": "Single-pass type I membrane protein; 7 extracellular Ig-like domains (aa 20-687)",
        "b_lineage_depletion_liability": "Normal B-cell aplasia across Pre-BI through Memory B.",
        "non_bcell_off_tumor_liability": "Low expression reported on basophils/mast-cell or microglia subsets in select studies.",
        "non_bcell_liability_flag": False,
    },
}

_HPA_TISSUE_ALIAS_MAP: dict[str, str] = {
    "cerebral_cortex": "brain_cortex",
    "heart_muscle": "heart_left_ventricle",
    "kidney": "kidney_cortex",
    "colon": "colon_transverse",
}

_PROTEIN_LEVEL_RANK: dict[str, int] = {
    "high": 4,
    "medium": 3,
    "low": 2,
    "ascending": 1,
    "not detected": 1,
}


def normalize_hpa_tissue_key(tissue: Any) -> str:
    norm = normalize_tissue_name(tissue)
    return _HPA_TISSUE_ALIAS_MAP.get(norm, norm)


def _read_tabular_input(path_or_df: Path | str | pd.DataFrame) -> pd.DataFrame:
    if isinstance(path_or_df, pd.DataFrame):
        return path_or_df.copy()
    path = Path(path_or_df)
    if not path.exists():
        raise FileNotFoundError(f"Input table not found: {path}")
    sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    return pd.read_csv(path, sep=sep)


def load_tissue_expression_table(path_or_df: Path | str | pd.DataFrame) -> pd.DataFrame:
    """
    Load a standardized GTEx-style normal tissue RNA table from CSV/TSV or DataFrame.
    Supports either long format (gene_symbol, tissue, tpm/rna_expression) or wide format
    (gene_symbol column or index, tissue columns).
    """
    df = _read_tabular_input(path_or_df)
    if df.empty:
        raise ValueError("Normal tissue RNA expression table is empty.")

    cols_lower = {c.lower(): c for c in df.columns}
    if "tissue" in cols_lower and (
        "tpm" in cols_lower
        or "gtex_rna_tpm" in cols_lower
        or "median_tpm" in cols_lower
        or "rna_expression" in cols_lower
        or "expression" in cols_lower
    ):
        gene_col = cols_lower.get("gene_symbol", cols_lower.get("gene"))
        if gene_col is None:
            raise ValueError("Long-format tissue table requires 'gene_symbol' (or 'gene') column.")
        val_col = (
            cols_lower.get("tpm")
            or cols_lower.get("gtex_rna_tpm")
            or cols_lower.get("median_tpm")
            or cols_lower.get("rna_expression")
            or cols_lower.get("expression")
        )
        tissue_col = cols_lower["tissue"]
        out = df[[gene_col, tissue_col, val_col]].copy()
        out.columns = ["gene_symbol", "tissue", "gtex_rna_tpm"]
        out["gene_symbol"] = out["gene_symbol"].astype(str).str.strip()
        out["tissue"] = out["tissue"].map(normalize_tissue_name)
        out["gtex_rna_tpm"] = pd.to_numeric(out["gtex_rna_tpm"], errors="coerce")
        return out

    # Wide format
    wide = df.copy()
    if "gene_symbol" in cols_lower:
        g_col = cols_lower["gene_symbol"]
        wide = wide.set_index(g_col)
    wide.index = wide.index.astype(str).str.strip()
    wide.columns = [normalize_tissue_name(c) for c in wide.columns]
    long_df = wide.stack(future_stack=True).reset_index()
    long_df.columns = ["gene_symbol", "tissue", "gtex_rna_tpm"]
    long_df["gtex_rna_tpm"] = pd.to_numeric(long_df["gtex_rna_tpm"], errors="coerce")
    return long_df


def load_hpa_protein_table(
    path_or_df: Path | str | pd.DataFrame,
    *,
    default_source_release: str = "unspecified_hpa_release",
) -> pd.DataFrame:
    """
    Load a standardized HPA protein/IHC table preserving tissue, cell_type,
    protein_evidence level, antibody reliability, source_release, and missing_data_status.
    """
    df = _read_tabular_input(path_or_df)
    if df.empty:
        raise ValueError("HPA protein table is empty.")

    cols_lower = {c.lower(): c for c in df.columns}
    gene_col = cols_lower.get("gene_symbol", cols_lower.get("gene"))
    tissue_col = cols_lower.get("tissue")
    level_col = cols_lower.get(
        "protein_level",
        cols_lower.get("hpa_protein_level", cols_lower.get("level")),
    )
    if not (gene_col and tissue_col and level_col):
        raise ValueError(
            "HPA protein table must include 'gene_symbol', 'tissue', and 'protein_level' columns."
        )

    rel_col = cols_lower.get(
        "reliability_score",
        cols_lower.get("reliability", cols_lower.get("hpa_reliability")),
    )
    cell_col = cols_lower.get("cell_type")
    src_rel_col = cols_lower.get("source_release", cols_lower.get("hpa_source_release"))
    miss_col = cols_lower.get("missing_data_status")
    hpa_orig_col = cols_lower.get("hpa_tissue_name")
    summary_lvl_col = cols_lower.get("tissue_summary_level")

    lvl_series = df[level_col].fillna(MISSING_PROTEIN_EVIDENCE).astype(str).str.strip()
    out = pd.DataFrame(
        {
            "gene_symbol": df[gene_col].astype(str).str.strip(),
            "tissue": df[tissue_col].map(normalize_hpa_tissue_key),
            "hpa_tissue_name": (
                df[hpa_orig_col].fillna("").astype(str).str.strip()
                if hpa_orig_col
                else df[tissue_col].astype(str).str.strip()
            ),
            "cell_type": (
                df[cell_col].fillna("tissue_summary_unspecified_cell_type").astype(str).str.strip()
                if cell_col
                else "tissue_summary_unspecified_cell_type"
            ),
            "hpa_protein_level": lvl_series,
            "tissue_summary_level": (
                df[summary_lvl_col].fillna(lvl_series).astype(str).str.strip()
                if summary_lvl_col
                else lvl_series
            ),
            "hpa_reliability": (
                df[rel_col].fillna(MISSING_PROTEIN_EVIDENCE).astype(str).str.strip()
                if rel_col
                else MISSING_PROTEIN_EVIDENCE
            ),
            "hpa_source_release": (
                df[src_rel_col].fillna(default_source_release).astype(str).str.strip()
                if src_rel_col
                else str(default_source_release)
            ),
            "missing_data_status": (
                df[miss_col].fillna("measured").astype(str).str.strip()
                if miss_col
                else np.where(lvl_series == MISSING_PROTEIN_EVIDENCE, MISSING_PROTEIN_EVIDENCE, "measured")
            ),
        }
    )
    return out


def profile_normal_tissue_safety(
    *,
    targets: Sequence[str] | None = None,
    disease: str | None = None,
    gtex_df: pd.DataFrame | None = None,
    gtex_path: Path | str | None = None,
    hpa_df: pd.DataFrame | None = None,
    hpa_path: Path | str | None = None,
    hpa_source_release: str | None = None,
    rna_source_database: str = "GTEx_v10",
    uniprot_topology: dict[str, str] | None = None,
    tissues: Sequence[str] | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """
    Profile normal-tissue on-target/off-tumor liabilities across CD19, MS4A1, and CD22.
    Separates RNA evidence (GTEx) from HPA IHC protein/cell-type evidence, records explicit
    HPA source_release and missing_data_status, and never infers safety from missing protein data.
    """
    if disease is not None:
        validate_approved_disease(disease, config_dir=config_dir)

    if targets is not None:
        validated_targets = [
            validate_cart_target_candidate(sym, disease=disease, config_dir=config_dir)
            for sym in targets
        ]
    else:
        validated_targets = [
            validate_cart_target_candidate(item["gene_symbol"], disease=disease, config_dir=config_dir)
            for item in get_primary_reference_targets(config_dir=config_dir)
        ]

    gtex_long: pd.DataFrame | None = None
    if gtex_df is not None:
        gtex_long = load_tissue_expression_table(gtex_df)
    elif gtex_path is not None:
        gtex_long = load_tissue_expression_table(gtex_path)

    hpa_default_rel = hpa_source_release or "unspecified_hpa_release"
    hpa_long: pd.DataFrame | None = None
    if hpa_df is not None:
        hpa_long = load_hpa_protein_table(hpa_df, default_source_release=hpa_default_rel)
    elif hpa_path is not None:
        hpa_long = load_hpa_protein_table(hpa_path, default_source_release=hpa_default_rel)

    approved_set = {t["gene_symbol"] for t in validated_targets}
    if hpa_long is not None:
        hpa_long = hpa_long[hpa_long["gene_symbol"].isin(approved_set)].copy()

    tissue_list: list[str] = [normalize_tissue_name(t) for t in (tissues or CRITICAL_NORMAL_TISSUES)]
    if gtex_long is not None:
        for t in gtex_long[gtex_long["gene_symbol"].isin(approved_set)]["tissue"].unique().tolist():
            if t not in tissue_list:
                tissue_list.append(t)
    if hpa_long is not None:
        for t in hpa_long["tissue"].unique().tolist():
            if t not in tissue_list:
                tissue_list.append(t)

    gtex_lookup: dict[tuple[str, str], float] = {}
    if gtex_long is not None:
        for _, r in gtex_long.iterrows():
            if pd.notna(r["gtex_rna_tpm"]):
                gtex_lookup[(r["gene_symbol"], r["tissue"])] = float(r["gtex_rna_tpm"])

    hpa_records_by_key: dict[tuple[str, str], list[dict[str, str]]] = {}
    if hpa_long is not None:
        for _, r in hpa_long.iterrows():
            key = (str(r["gene_symbol"]), str(r["tissue"]))
            hpa_records_by_key.setdefault(key, []).append(
                {
                    "hpa_tissue_name": str(r["hpa_tissue_name"]),
                    "cell_type": str(r["cell_type"]),
                    "hpa_protein_level": str(r["hpa_protein_level"]),
                    "tissue_summary_level": str(r["tissue_summary_level"]),
                    "hpa_reliability": str(r["hpa_reliability"]),
                    "hpa_source_release": str(r["hpa_source_release"]),
                    "missing_data_status": str(r["missing_data_status"]),
                }
            )

    caveats_joined = ";".join(SAFETY_CAVEAT_FLAGS)
    topo_overrides = uniprot_topology or {}
    rna_rows: list[dict[str, Any]] = []
    protein_cell_rows: list[dict[str, Any]] = []
    rows: list[dict[str, Any]] = []

    for t_entry in validated_targets:
        sym = t_entry["gene_symbol"]
        ref_info = _UNIPROT_TOPOLOGY_AND_LIABILITIES.get(sym, {})
        topology = topo_overrides.get(
            sym,
            ref_info.get("extracellular_topology", "plasma_membrane_topology_pending_curation"),
        )
        b_liab = ref_info.get(
            "b_lineage_depletion_liability",
            "Expected on-target normal B-lineage depletion.",
        )
        non_b_liab = ref_info.get(
            "non_bcell_off_tumor_liability",
            "Non-B-cell tissue distribution requires empirical protein verification.",
        )
        non_b_flag = bool(ref_info.get("non_bcell_liability_flag", False))

        for tissue in tissue_list:
            key = (sym, tissue)
            if key in gtex_lookup:
                gtex_status = "measured"
                gtex_tpm = gtex_lookup[key]
            else:
                gtex_status = TISSUE_NOT_SAMPLED
                gtex_tpm = np.nan

            rna_rows.append(
                {
                    "target_symbol": sym,
                    "target_antigen": t_entry["target_antigen"],
                    "uniprot_id": t_entry["uniprot_id"],
                    "tissue": tissue,
                    "rna_source_database": rna_source_database,
                    "gtex_rna_status": gtex_status,
                    "gtex_rna_tpm": gtex_tpm,
                    "missing_data_status": gtex_status,
                    "rna_absence_proves_protein_absence": False,
                    "clinical_safety_guaranteed": False,
                    "caveat_flags": caveats_joined,
                }
            )

            recs = hpa_records_by_key.get(key, [])
            measured_recs = [
                r for r in recs
                if r["hpa_protein_level"] and r["hpa_protein_level"] != MISSING_PROTEIN_EVIDENCE
            ]
            if measured_recs:
                for mr in measured_recs:
                    protein_cell_rows.append(
                        {
                            "target_symbol": sym,
                            "target_antigen": t_entry["target_antigen"],
                            "uniprot_id": t_entry["uniprot_id"],
                            "tissue": tissue,
                            "hpa_tissue_name": mr["hpa_tissue_name"],
                            "cell_type": mr["cell_type"],
                            "hpa_protein_status": "measured",
                            "hpa_protein_level": mr["hpa_protein_level"],
                            "hpa_reliability": mr["hpa_reliability"],
                            "hpa_source_release": mr["hpa_source_release"],
                            "missing_data_status": mr["missing_data_status"],
                            "safety_inferred_from_missing_protein": False,
                            "clinical_safety_guaranteed": False,
                            "caveat_flags": caveats_joined,
                        }
                    )
                # Tissue-level summary selects tissue_summary_level if uniform/present, else highest ranked cell-type level
                best_rec = max(
                    measured_recs,
                    key=lambda r: _PROTEIN_LEVEL_RANK.get(r["hpa_protein_level"].lower(), 0),
                )
                hpa_status = "measured"
                hpa_level = (
                    measured_recs[0]["tissue_summary_level"]
                    if measured_recs[0]["tissue_summary_level"] not in {"", MISSING_PROTEIN_EVIDENCE}
                    else best_rec["hpa_protein_level"]
                )
                hpa_rel = best_rec["hpa_reliability"]
                src_rel = best_rec["hpa_source_release"]
                miss_prot_status = "measured"
                ct_summary = "; ".join(f"{r['cell_type']}:{r['hpa_protein_level']}" for r in measured_recs)
            else:
                hpa_status = MISSING_PROTEIN_EVIDENCE
                hpa_level = MISSING_PROTEIN_EVIDENCE
                hpa_rel = MISSING_PROTEIN_EVIDENCE
                src_rel = hpa_source_release or (
                    hpa_long["hpa_source_release"].iloc[0]
                    if (hpa_long is not None and not hpa_long.empty)
                    else hpa_default_rel
                )
                miss_prot_status = MISSING_PROTEIN_EVIDENCE
                ct_summary = MISSING_PROTEIN_EVIDENCE
                protein_cell_rows.append(
                    {
                        "target_symbol": sym,
                        "target_antigen": t_entry["target_antigen"],
                        "uniprot_id": t_entry["uniprot_id"],
                        "tissue": tissue,
                        "hpa_tissue_name": tissue,
                        "cell_type": MISSING_PROTEIN_EVIDENCE,
                        "hpa_protein_status": MISSING_PROTEIN_EVIDENCE,
                        "hpa_protein_level": MISSING_PROTEIN_EVIDENCE,
                        "hpa_reliability": MISSING_PROTEIN_EVIDENCE,
                        "hpa_source_release": src_rel,
                        "missing_data_status": MISSING_PROTEIN_EVIDENCE,
                        "safety_inferred_from_missing_protein": False,
                        "clinical_safety_guaranteed": False,
                        "caveat_flags": caveats_joined,
                    }
                )

            rows.append(
                {
                    "target_symbol": sym,
                    "target_antigen": t_entry["target_antigen"],
                    "target_role": t_entry["role"],
                    "uniprot_id": t_entry["uniprot_id"],
                    "extracellular_topology": topology,
                    "tissue": tissue,
                    "gtex_rna_status": gtex_status,
                    "gtex_rna_tpm": gtex_tpm,
                    "hpa_protein_status": hpa_status,
                    "hpa_protein_level": hpa_level,
                    "hpa_reliability": hpa_rel,
                    "hpa_source_release": src_rel,
                    "cell_types_evaluated": ct_summary,
                    "missing_data_status": miss_prot_status,
                    "b_lineage_depletion_liability": b_liab,
                    "non_bcell_off_tumor_liability": non_b_liab,
                    "non_bcell_liability_flag": non_b_flag,
                    "safety_flag": t_entry.get("safety_flag", ""),
                    "rna_absence_proves_protein_absence": False,
                    "safety_inferred_from_missing_protein": False,
                    "clinical_safety_guaranteed": False,
                    "caveat_flags": caveats_joined,
                }
            )

    safety_df = pd.DataFrame(rows)
    rna_safety_df = pd.DataFrame(rna_rows)
    protein_safety_df = pd.DataFrame(protein_cell_rows)

    summary_rows = []
    for sym, grp in safety_df.groupby("target_symbol", sort=False):
        measured_rna = grp[grp["gtex_rna_status"] == "measured"]["gtex_rna_tpm"]
        measured_prot = grp[grp["hpa_protein_status"] == "measured"]
        summary_rows.append(
            {
                "target_symbol": sym,
                "uniprot_id": grp["uniprot_id"].iloc[0],
                "hpa_source_release": grp["hpa_source_release"].iloc[0],
                "tissues_evaluated": int(len(grp)),
                "gtex_tissues_sampled": int(len(measured_rna)),
                "gtex_tissues_not_sampled": int((grp["gtex_rna_status"] == TISSUE_NOT_SAMPLED).sum()),
                "gtex_max_tpm": float(measured_rna.max()) if not measured_rna.empty else np.nan,
                "hpa_tissues_with_protein_data": int(len(measured_prot)),
                "hpa_tissues_missing_protein": int(
                    (grp["hpa_protein_status"] == MISSING_PROTEIN_EVIDENCE).sum()
                ),
                "non_bcell_liability_flag": bool(grp["non_bcell_liability_flag"].iloc[0]),
                "rna_absence_proves_protein_absence": False,
                "safety_inferred_from_missing_protein": False,
                "clinical_safety_guaranteed": False,
            }
        )

    return {
        "safety_df": safety_df,
        "rna_safety_df": rna_safety_df,
        "protein_safety_df": protein_safety_df,
        "target_summary_df": pd.DataFrame(summary_rows),
        "tissues_evaluated": tissue_list,
        "caveat_flags": list(SAFETY_CAVEAT_FLAGS),
    }


def _iqr(series: pd.Series) -> float:
    vals = pd.to_numeric(series, errors="coerce").dropna().to_numpy(dtype=float)
    if vals.size == 0:
        return np.nan
    return float(np.percentile(vals, 75) - np.percentile(vals, 25))


def analyze_tme_context(
    disease: str,
    *,
    adata: Any = None,
    h5ad_path: Path | str | None = None,
    expression_df: pd.DataFrame | None = None,
    metadata_df: pd.DataFrame | None = None,
    layer: str | None = None,
    dataset_accession: str = "UNSPECIFIED_TME",
    platform_type: str = "scrna_seq",
    tme_only_mode: bool = False,
    donor_col: str = "donor_id",
    subtype_col: str | None = "subtype",
    treatment_col: str | None = "treatment_status",
    expr_threshold: float = 0.0,
    config_dir: Path | str | None = None,
    manifest_path: Path | str | None = None,
    require_manifest: bool = False,
) -> dict[str, Any]:
    """
    Evaluate donor-aware TME immune-cell transcriptional signatures (activation, exhaustion,
    memory/persistence, immunosuppression). Supports tme_only_mode=True for CD19-depleted
    datasets like GSE184031 while never claiming malignant B-cell target quantification.
    """
    _, disease_category = validate_approved_disease(disease, config_dir=config_dir)
    _, analytical_role = validate_cohort_dataset(
        dataset_accession,
        disease=disease,
        tme_only=tme_only_mode,
        manifest_path=manifest_path,
        require_manifest=require_manifest,
    )

    tme_genes = sorted({g for sig_genes in TME_SIGNATURE_GENES.values() for g in sig_genes})
    expr_df, meta_raw, _ = normalize_input_data(
        adata=adata,
        h5ad_path=h5ad_path,
        expression_df=expression_df,
        metadata_df=metadata_df,
        layer=layer,
        genes=tme_genes,
    )
    _check_single_cohort_integrity(meta_raw)

    if donor_col not in meta_raw.columns:
        raise ValueError(f"Required donor column '{donor_col}' missing from TME metadata.")
    missing_donors = meta_raw[donor_col].isna() | (meta_raw[donor_col].astype(str).str.strip() == "")
    if missing_donors.any():
        raise ValueError(
            f"Donor column '{donor_col}' contains {int(missing_donors.sum())} missing/empty values."
        )

    meta = meta_raw.copy()
    meta[donor_col] = meta[donor_col].astype(str).str.strip()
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

    caveats_joined = ";".join(SAFETY_CAVEAT_FLAGS)
    donor_rows: list[dict[str, Any]] = []

    for (subt_val, treat_val, donor_id), grp_meta in meta.groupby(
        ["_subtype", "_treatment_status", donor_col], sort=False
    ):
        obs_ids = grp_meta.index
        n_obs = int(len(obs_ids))
        stratum_parts = [p for p in (subt_val, treat_val) if p and p != "unspecified"]
        stratum_label = " | ".join(stratum_parts) if stratum_parts else "all_samples"

        for sig_name, sig_genes in TME_SIGNATURE_GENES.items():
            measured_genes = [g for g in sig_genes if g in expr_df.columns]
            missing_genes = [g for g in sig_genes if g not in expr_df.columns]

            if measured_genes:
                sub_mat = expr_df.loc[obs_ids, measured_genes].apply(pd.to_numeric, errors="coerce")
                if sub_mat.isna().any().any():
                    raise ValueError(
                        f"TME signature '{sig_name}' contains NaN values in donor '{donor_id}'."
                    )
                per_cell_sig = sub_mat.mean(axis=1).to_numpy(dtype=float)
                sig_score = float(np.mean(per_cell_sig))
                sig_pct_pos = (
                    float(np.mean(per_cell_sig > expr_threshold) * 100.0)
                    if platform_type == "scrna_seq"
                    else np.nan
                )
            else:
                sig_score = np.nan
                sig_pct_pos = np.nan

            donor_rows.append(
                {
                    "record_type": "tme_donor_signature",
                    "disease": disease,
                    "disease_category": disease_category,
                    "dataset_accession": dataset_accession,
                    "platform_type": platform_type,
                    "analytical_role": analytical_role,
                    "tme_only_mode": bool(tme_only_mode),
                    "malignant_bcell_quantification_permitted": not bool(tme_only_mode),
                    "subtype": subt_val,
                    "treatment_status": treat_val,
                    "stratum_label": stratum_label,
                    "donor_id": donor_id,
                    "cell_count": n_obs if platform_type == "scrna_seq" else 0,
                    "signature_name": sig_name,
                    "measured_gene_count": len(measured_genes),
                    "total_signature_gene_count": len(sig_genes),
                    "missing_genes": ";".join(missing_genes),
                    "signature_score": sig_score,
                    "signature_pct_expressing": sig_pct_pos,
                    "evidence_tier": "computational_observation",
                    "patient_specific_recommendation": False,
                    "simulates_clinical_efficacy": False,
                    "caveat_flags": caveats_joined,
                }
            )

    donor_tme_df = pd.DataFrame(donor_rows)

    summary_rows: list[dict[str, Any]] = []
    group_cols = [
        "disease",
        "disease_category",
        "dataset_accession",
        "platform_type",
        "analytical_role",
        "tme_only_mode",
        "malignant_bcell_quantification_permitted",
        "subtype",
        "treatment_status",
        "stratum_label",
        "signature_name",
        "measured_gene_count",
        "total_signature_gene_count",
        "missing_genes",
    ]
    for keys, grp in donor_tme_df.groupby(group_cols, sort=False):
        (
            dis,
            dis_cat,
            acc,
            plat,
            role,
            tme_flag,
            mal_perm,
            subt_val,
            treat_val,
            stratum,
            sig_name,
            meas_cnt,
            tot_cnt,
            miss_str,
        ) = keys
        scores = pd.to_numeric(grp["signature_score"], errors="coerce").dropna()
        summary_rows.append(
            {
                "record_type": "tme_signature_summary",
                "disease": dis,
                "disease_category": dis_cat,
                "dataset_accession": acc,
                "platform_type": plat,
                "analytical_role": role,
                "tme_only_mode": bool(tme_flag),
                "malignant_bcell_quantification_permitted": bool(mal_perm),
                "subtype": subt_val,
                "treatment_status": treat_val,
                "stratum_label": stratum,
                "signature_name": sig_name,
                "strategy_name": "",
                "evidence_tier": "computational_observation",
                "donor_count": int(grp["donor_id"].nunique()),
                "cell_count": int(grp["cell_count"].sum()),
                "measured_gene_count": int(meas_cnt),
                "total_signature_gene_count": int(tot_cnt),
                "missing_genes": miss_str,
                "signature_mean": float(scores.mean()) if not scores.empty else np.nan,
                "signature_median": float(scores.median()) if not scores.empty else np.nan,
                "signature_iqr": _iqr(scores),
                "rationale_summary": (
                    f"Donor-level {sig_name} RNA signature across {int(grp['donor_id'].nunique())} donors."
                ),
                "patient_specific_recommendation": False,
                "simulates_clinical_efficacy": False,
                "caveat_flags": caveats_joined,
            }
        )

    tme_summary_df = pd.DataFrame(summary_rows)
    return {
        "disease": disease,
        "disease_category": disease_category,
        "dataset_accession": dataset_accession,
        "analytical_role": analytical_role,
        "tme_only_mode": bool(tme_only_mode),
        "tme_donor_df": donor_tme_df,
        "tme_summary_df": tme_summary_df,
        "caveat_flags": list(SAFETY_CAVEAT_FLAGS),
    }


def validate_engineering_evidence_tier(tier: str) -> str:
    """Enforce strict separation among computational, preclinical, clinical, and mechanistic tiers."""
    if tier not in ALLOWED_ENGINEERING_EVIDENCE_TIERS:
        raise ValueError(
            f"Invalid CAR-T engineering evidence_tier '{tier}'; allowed: "
            f"{ALLOWED_ENGINEERING_EVIDENCE_TIERS}."
        )
    return tier


def build_cart_engineering_context(
    diseases: Sequence[str] = APPROVED_DISEASES,
) -> pd.DataFrame:
    """
    Build structured CAR-T engineering strategy annotations with strict separation of
    computational observations, preclinical evidence, clinical evidence, and mechanistic hypotheses.
    """
    for dis in diseases:
        validate_approved_disease(dis)

    caveats_joined = ";".join(SAFETY_CAVEAT_FLAGS)
    entries = [
        {
            "strategy_name": "dual_target_tandem_or_bicistronic",
            "applicable_diseases": ";".join(diseases),
            "example_targets": "CD19+CD22; CD19+MS4A1",
            "evidence_tier": "clinical_evidence",
            "rationale_summary": (
                "Phase 1/2 clinical trials have evaluated CD19/CD22 and CD19/CD20 tandem/bicistronic "
                "CAR-Ts in R/R B-ALL and LBCL to explore single-antigen loss mitigation."
            ),
        },
        {
            "strategy_name": "multi_target_sequential_or_pooled",
            "applicable_diseases": ";".join(diseases),
            "example_targets": "CD19+MS4A1+CD22",
            "evidence_tier": "computational_observation",
            "rationale_summary": (
                "Single-cell RNA co-detection profiling describes overlapping transcript detection across CD19, "
                "MS4A1, and CD22, though serial vs. tandem vs. pooled CAR kinetics remain unvalidated by RNA alone."
            ),
        },
        {
            "strategy_name": "logic_gated_and_or_not_car",
            "applicable_diseases": ";".join(diseases),
            "example_targets": "CD19 OR CD22; CD19/MS4A1 logic-gating",
            "evidence_tier": "preclinical_evidence",
            "rationale_summary": (
                "Preclinical OR/AND/iCAR logic-gating frameworks investigate combinatorial target engagement "
                "using CD19, CD20, and CD22 while monitoring normal B-cell aplasia liabilities."
            ),
        },
        {
            "strategy_name": "armored_car_t",
            "applicable_diseases": ";".join(diseases),
            "example_targets": "IL-12/IL-18-armored or checkpoint-switch CAR-T",
            "evidence_tier": "mechanistic_hypothesis",
            "rationale_summary": (
                "Mechanistic hypothesis that cytokine armoring or PD-1/TGF-beta dominant-negative "
                "receptors may counteract TME exhaustion/immunosuppression observed in lymphoma cohorts."
            ),
        },
    ]

    rows = []
    for entry in entries:
        tier = validate_engineering_evidence_tier(entry["evidence_tier"])
        rows.append(
            {
                "record_type": "cart_engineering_strategy",
                "disease": entry["applicable_diseases"],
                "disease_category": "multi_approved_bcell_malignancies",
                "dataset_accession": "REFERENCE_SYNTHESIS",
                "platform_type": "literature_and_computational_synthesis",
                "analytical_role": "engineering_context",
                "tme_only_mode": False,
                "malignant_bcell_quantification_permitted": False,
                "subtype": "all_approved",
                "treatment_status": "context",
                "stratum_label": entry["applicable_diseases"],
                "signature_name": "",
                "strategy_name": entry["strategy_name"],
                "evidence_tier": tier,
                "donor_count": 0,
                "cell_count": 0,
                "measured_gene_count": 0,
                "total_signature_gene_count": 0,
                "missing_genes": "",
                "signature_mean": np.nan,
                "signature_median": np.nan,
                "signature_iqr": np.nan,
                "rationale_summary": f"{entry['example_targets']} | {entry['rationale_summary']}",
                "patient_specific_recommendation": False,
                "simulates_clinical_efficacy": False,
                "caveat_flags": caveats_joined,
            }
        )
    return pd.DataFrame(rows)


def save_safety_immunology_outputs(
    *,
    safety_result: dict[str, Any] | None = None,
    tme_result: dict[str, Any] | Sequence[dict[str, Any]] | None = None,
    engineering_context_df: pd.DataFrame | None = None,
    output_tables_dir: Path | str = DEFAULT_TABLES_DIR,
    provenance_path: Path | str | None = None,
    input_files: Sequence[Path | str] | None = None,
    generate_figure: bool = False,
    figure_path: Path | str | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Write safety and TME/CAR-T context CSVs, provenance JSON, and optional Figure 9."""
    if safety_result is None and tme_result is None and engineering_context_df is None:
        raise ValueError("Provide at least one of safety_result, tme_result, or engineering_context_df.")

    tables_dir = Path(output_tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)

    safety_path: Path | None = None
    safety_df: pd.DataFrame | None = None
    if safety_result is not None:
        safety_df = safety_result["safety_df"]
        safety_path = tables_dir / DEFAULT_SAFETY_FILENAME
        safety_df.to_csv(safety_path, index=False)

    tme_list: list[dict[str, Any]] = []
    if tme_result is not None:
        if isinstance(tme_result, dict):
            tme_list = [tme_result]
        else:
            tme_list = list(tme_result)

    tme_parts: list[pd.DataFrame] = []
    tme_only_df: pd.DataFrame | None = None
    if tme_list:
        tme_dfs = [r["tme_summary_df"] for r in tme_list if not r["tme_summary_df"].empty]
        if tme_dfs:
            tme_only_df = pd.concat(tme_dfs, ignore_index=True)
            tme_parts.append(tme_only_df)
    if engineering_context_df is None:
        engineering_context_df = build_cart_engineering_context()
    tme_parts.append(engineering_context_df)

    combined_tme_df = pd.concat(tme_parts, ignore_index=True)
    tme_path = tables_dir / DEFAULT_TME_FILENAME
    combined_tme_df.to_csv(tme_path, index=False)

    prov_out = Path(provenance_path) if provenance_path is not None else tables_dir / DEFAULT_PROVENANCE_FILENAME
    cfg_dir = Path(config_dir) if config_dir is not None else DEFAULT_CONFIG_DIR
    datasets: list[str] = []
    for r in tme_list:
        acc = r.get("dataset_accession")
        if acc and acc not in datasets:
            datasets.append(acc)

    prov_record = record_analysis_provenance(
        analysis_name="normal_tissue_safety_and_tme_context",
        output_path=prov_out,
        input_files=list(input_files or []),
        config_files=[
            cfg_dir / "target_panels.yaml",
            cfg_dir / "disease_panels.yaml",
            cfg_dir / "dataset_manifest.yaml",
        ],
        parameters={
            "has_safety_profile": safety_result is not None,
            "has_tme_profile": bool(tme_list),
            "tme_only_mode": (
                [bool(r.get("tme_only_mode")) for r in tme_list]
                if len(tme_list) > 1
                else (tme_list[0].get("tme_only_mode") if tme_list else None)
            ),
            "clinical_decision_support": False,
        },
        datasets=datasets,
        disclaimers=list(SAFETY_CAVEAT_FLAGS),
        extra_metadata={
            "safety_csv": str(safety_path) if safety_path else None,
            "tme_cart_context_csv": str(tme_path),
        },
    )

    rendered_figure: Path | None = None
    if generate_figure:
        from src.visualize import plot_safety_and_tme_context

        fig_out = (
            Path(figure_path)
            if figure_path is not None
            else DEFAULT_FIGURES_DIR / DEFAULT_FIGURE_FILENAME
        )
        rendered_figure = plot_safety_and_tme_context(
            safety_df=safety_df,
            tme_summary_df=tme_only_df,
            output_path=fig_out,
        )

    return {
        "safety_path": safety_path,
        "tme_path": tme_path,
        "provenance_path": prov_out,
        "provenance_record": prov_record,
        "figure_path": rendered_figure,
    }


def generate_phase6_safety_outputs(
    *,
    reference_dir: Path | None = None,
    output_dir: Path | None = None,
    generate_figure: bool = True,
) -> dict[str, Any]:
    """Generate validated Phase 6 normal-tissue RNA & HPA v26.0 safety outputs strictly for CD19/MS4A1/CD22."""
    ref_dir = reference_dir or (PROJECT_ROOT / "data" / "raw" / "reference")
    out_dir = output_dir or DEFAULT_TABLES_DIR
    out_dir.mkdir(parents=True, exist_ok=True)

    gtex_path = ref_dir / "gtex_normal_tissue_tpm.csv"
    hpa_v26_path = ref_dir / "hpa_v26_three_targets_protein.csv"
    hpa_fallback = ref_dir / "hpa_normal_tissue_protein.csv"
    resolved_hpa = hpa_v26_path if hpa_v26_path.exists() else hpa_fallback
    expected_release = "HPA_v26" if hpa_v26_path.exists() else "HPA_v24_archived"

    safety_res = profile_normal_tissue_safety(
        targets=["CD19", "MS4A1", "CD22"],
        gtex_path=gtex_path,
        hpa_path=resolved_hpa,
        hpa_source_release=expected_release,
        rna_source_database="GTEx_v10",
    )

    rna_path = out_dir / "phase6_safety_normal_tissue_rna.csv"
    prot_path = out_dir / "phase6_safety_normal_tissue_protein_hpa_v26.csv"
    prof_path = out_dir / "phase6_safety_normal_tissue_profile.csv"
    safety_res["rna_safety_df"].to_csv(rna_path, index=False)
    safety_res["protein_safety_df"].to_csv(prot_path, index=False)
    safety_res["safety_df"].to_csv(prof_path, index=False)

    fig_path: Path | None = None
    if generate_figure:
        from src.visualize import plot_safety_and_tme_context

        fig_out = DEFAULT_FIGURES_DIR / "phase6_09_normal_tissue_safety.png"
        fig_path = plot_safety_and_tme_context(
            safety_df=safety_res["safety_df"],
            tme_summary_df=None,
            output_path=fig_out,
        )

    return {
        "rna_safety_path": rna_path,
        "protein_safety_path": prot_path,
        "safety_profile_path": prof_path,
        "figure_path": fig_path,
        "safety_result": safety_res,
        "hpa_source_path": resolved_hpa,
        "gtex_source_path": gtex_path,
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments for Phase 7 safety and TME/CAR-T context profiling."""
    parser = argparse.ArgumentParser(
        description="Profile normal-tissue CAR-T target safety and TME immune-state signatures."
    )
    parser.add_argument(
        "--disease",
        choices=["LBCL", "MCL", "R/R B-ALL"],
        default=None,
        help="Optional disease scope (or required when analyzing --h5ad TME cohort).",
    )
    parser.add_argument("--gtex-csv", default=None, help="Optional GTEx bulk tissue TPM CSV/TSV.")
    parser.add_argument("--hpa-csv", default=None, help="Optional HPA protein/IHC CSV/TSV.")
    parser.add_argument("--h5ad", default=None, help="Optional single-cell .h5ad for TME profiling.")
    parser.add_argument("--dataset-accession", default=None, help="GEO accession for --h5ad TME input.")
    parser.add_argument(
        "--tme-only",
        action="store_true",
        help="Explicitly allow CD19-depleted cohorts (e.g., GSE184031) in tme_only_mode.",
    )
    parser.add_argument("--donor-col", default="donor_id", help="Donor ID column in adata.obs.")
    parser.add_argument("--subtype-col", default="subtype", help="Subtype column in adata.obs.")
    parser.add_argument("--treatment-col", default="treatment_status", help="Treatment column in adata.obs.")
    parser.add_argument(
        "--all-surface-safety",
        action="store_true",
        help="Profile all 11 human CAR-T surface targets in Panel A regardless of --disease TME filter.",
    )
    parser.add_argument(
        "--output-tables-dir",
        default=str(DEFAULT_TABLES_DIR),
        help="Directory for output CSVs and provenance JSON.",
    )
    parser.add_argument("--generate-figure", action="store_true", help="Generate Figure 9 PNG.")
    parser.add_argument(
        "--figure-path",
        default=str(DEFAULT_FIGURES_DIR / DEFAULT_FIGURE_FILENAME),
        help="Output PNG path when --generate-figure is set.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    input_files: list[str] = []
    if args.gtex_csv:
        input_files.append(args.gtex_csv)
    if args.hpa_csv:
        input_files.append(args.hpa_csv)

    safety_res = profile_normal_tissue_safety(
        disease=None if args.all_surface_safety else args.disease,
        gtex_path=args.gtex_csv,
        hpa_path=args.hpa_csv,
    )

    tme_res: dict[str, Any] | None = None
    if args.h5ad:
        if not (args.disease and args.dataset_accession):
            raise ValueError("--h5ad requires both --disease and --dataset-accession.")
        input_files.append(args.h5ad)
        tme_res = analyze_tme_context(
            args.disease,
            h5ad_path=args.h5ad,
            dataset_accession=args.dataset_accession,
            tme_only_mode=args.tme_only,
            donor_col=args.donor_col,
            subtype_col=args.subtype_col,
            treatment_col=args.treatment_col,
            require_manifest=True,
        )

    saved = save_safety_immunology_outputs(
        safety_result=safety_res,
        tme_result=tme_res,
        output_tables_dir=args.output_tables_dir,
        input_files=input_files,
        generate_figure=args.generate_figure,
        figure_path=args.figure_path,
    )
    if saved["safety_path"]:
        print(f"[OK] Safety profile saved: {saved['safety_path']}")
    print(f"[OK] TME & CAR-T context saved: {saved['tme_path']}")
    print(f"[OK] Safety/immunology provenance saved: {saved['provenance_path']}")
    if saved["figure_path"]:
        print(f"[OK] Safety/TME figure saved: {saved['figure_path']}")


if __name__ == "__main__":
    main()
