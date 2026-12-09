"""Separate microarray processing adapter for GSE32018 (GPL6480 Agilent 4x44K)."""

import gzip
import hashlib
import os
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd

from src.qc.data_contract import attach_data_contract

PROCESSING_VERSION = "3.0.0"


def preprocess_gse32018_microarray(
    expr_df: pd.DataFrame,
    probe_annot_df: pd.DataFrame,
    sample_meta_df: pd.DataFrame,
    *,
    probe_id_col: str = "ID",
    gene_symbol_col: str = "Gene symbol",
    sample_id_col: str = "sample_id",
    condition_col: str = "condition",
    tissue_col: str = "tissue_origin",
    output_h5ad: Path | str | None = None,
) -> Any:
    """
    Process GSE32018 Agilent GPL6480 microarray log-ratios without altering measurement scale.
    - Validates probe-to-gene mappings.
    - Identifies duplicate probes (multiple probes per HGNC gene) and ambiguous probes
      (empty, '---', or multi-gene '///' mappings) in adata.uns['probe_mapping_audit'].
    - Preserves MCL tumor and normal control tissue metadata.
    - Never performs differential expression analysis.
    """
    for req_col in (probe_id_col, gene_symbol_col):
        if req_col not in probe_annot_df.columns:
            raise ValueError(f"Probe annotation missing required column '{req_col}'.")
    for req_col in (sample_id_col, condition_col, tissue_col):
        if req_col not in sample_meta_df.columns:
            raise ValueError(f"Sample metadata missing required column '{req_col}'.")

    sample_ids = sample_meta_df[sample_id_col].astype(str).str.strip().tolist()
    missing_samples = [s for s in sample_ids if s not in expr_df.columns]
    if missing_samples:
        raise ValueError(f"Expression matrix missing samples from metadata: {missing_samples}.")

    annot = probe_annot_df[[probe_id_col, gene_symbol_col]].copy()
    annot[probe_id_col] = annot[probe_id_col].astype(str).str.strip()
    annot[gene_symbol_col] = annot[gene_symbol_col].fillna("").astype(str).str.strip()

    # Restrict to probes present in expr_df
    expr_probes = set(expr_df.index.astype(str))
    annot = annot[annot[probe_id_col].isin(expr_probes)].copy()
    if annot.empty:
        raise ValueError("No probes in expr_df matched probe_annot_df.")

    is_empty = (annot[gene_symbol_col] == "") | (annot[gene_symbol_col] == "---")
    is_multi = annot[gene_symbol_col].str.contains("///|;", regex=True)
    ambiguous_mask = is_empty | is_multi

    unambig = annot[~ambiguous_mask].copy()
    gene_counts = unambig[gene_symbol_col].value_counts()
    duplicate_genes = sorted(gene_counts[gene_counts > 1].index.tolist())
    duplicate_probe_rows = int(unambig[unambig[gene_symbol_col].isin(duplicate_genes)].shape[0])

    # Deterministic aggregation across duplicate probes: mean of log2-ratios per unambiguously mapped gene
    sub_expr = expr_df.loc[unambig[probe_id_col].tolist(), sample_ids].copy()
    sub_expr["gene_symbol"] = unambig[gene_symbol_col].tolist()
    gene_matrix = sub_expr.groupby("gene_symbol", sort=True).median()

    obs = sample_meta_df.set_index(sample_id_col, drop=False).loc[sample_ids].copy()
    obs.index = obs.index.astype(str)
    obs["donor_id"] = obs.get("donor_id", obs[sample_id_col]).astype(str)
    obs["condition"] = obs[condition_col].astype(str)
    obs["tissue_origin"] = obs[tissue_col].astype(str)

    adata = ad.AnnData(
        X=np.asarray(gene_matrix.T.to_numpy(dtype=float)),
        obs=obs,
        var=pd.DataFrame(index=pd.Index(gene_matrix.index.astype(str), name="gene_symbol")),
    )

    adata.uns["probe_mapping_audit"] = {
        "total_probes_in_matrix": int(len(annot)),
        "ambiguous_or_unmapped_probes_excluded": int(ambiguous_mask.sum()),
        "unambiguous_probes_retained": int(len(unambig)),
        "duplicate_genes_count": len(duplicate_genes),
        "duplicate_genes": duplicate_genes,
        "duplicate_probe_rows_collapsed_by_median": duplicate_probe_rows,
        "aggregation_policy": "median",
        "unique_hgnc_genes_exported": int(adata.n_vars),
    }

    attach_data_contract(
        adata,
        {
            "assay_type": "bulk_microarray",
            "value_scale": "log2_ratio_normalized",
            "normalization_method": "agilent_gpl6480_normalized_log_ratio",
            "log_transform": "log2",
            "genome_build": "hg19_gpl6480",
            "gene_identifier_type": "HGNC_symbol",
            "raw_counts_available": False,
            "raw_counts_layer": None,
            "source_accession": "GSE32018",
            "processing_version": PROCESSING_VERSION,
        },
    )

    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        adata.write_h5ad(out_p)
    return adata


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _parse_gse32018_series_matrix(
    series_path: Path,
    selected_gsms: list[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """
    Parse official GSE32018_series_matrix.txt.gz metadata and probe-level expression matrix.
    Preserves native LOWESS-normalized log2 ratios without re-normalizing.
    """
    gsms: list[str] = []
    titles: list[str] = []
    platforms: list[str] = []
    tissue_chars: list[str] = []
    data_proc: list[str] = []
    matrix_start_line: int | None = None

    with gzip.open(series_path, "rt", encoding="utf-8", errors="replace") as f:
        for i, raw_line in enumerate(f):
            line = raw_line.rstrip("\r\n")
            if line == "!series_matrix_table_begin":
                matrix_start_line = i + 1
                break
            if line.startswith("!Sample_geo_accession\t"):
                gsms = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_title\t"):
                titles = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_platform_id\t"):
                platforms = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t"):
                tissue_chars = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_data_processing\t"):
                data_proc = [x.strip().strip('"') for x in line.split("\t")[1:]]

    if matrix_start_line is None:
        raise ValueError(f"Missing !series_matrix_table_begin in {series_path}")
    if not gsms:
        raise ValueError(f"No !Sample_geo_accession entries in {series_path}")
    if len(set(gsms)) != len(gsms):
        raise ValueError(f"Duplicate !Sample_geo_accession entries in {series_path}")
    if len(titles) != len(gsms):
        raise ValueError("Sample count mismatch between !Sample_geo_accession and !Sample_title.")

    meta_df = pd.DataFrame(
        {
            "gsm_accession": gsms,
            "sample_title": titles,
            "platform": platforms if len(platforms) == len(gsms) else ["GPL6480"] * len(gsms),
            "tissue_char": tissue_chars if len(tissue_chars) == len(gsms) else [""] * len(gsms),
            "data_processing": data_proc if len(data_proc) == len(gsms) else [""] * len(gsms),
        }
    ).set_index("gsm_accession", drop=False)

    if selected_gsms is not None:
        missing_gsms = [g for g in selected_gsms if g not in meta_df.index]
        if missing_gsms:
            raise ValueError(f"Selected GSMs missing from {series_path.name}: {missing_gsms}")
        keep_gsms = list(selected_gsms)
    else:
        keep_gsms = gsms

    usecols = ["ID_REF"] + keep_gsms
    expr_df = pd.read_csv(
        series_path,
        sep="\t",
        skiprows=matrix_start_line,
        comment="!",
        usecols=lambda c: c in set(usecols),
        low_memory=False,
    )
    if "ID_REF" not in expr_df.columns:
        raise ValueError(f"Missing 'ID_REF' column in {series_path}")
    missing_cols = [g for g in keep_gsms if g not in expr_df.columns]
    if missing_cols:
        raise ValueError(f"Expression matrix missing selected sample columns: {missing_cols}")

    expr_df["ID_REF"] = expr_df["ID_REF"].astype(str).str.strip()
    if (expr_df["ID_REF"] == "").any() or expr_df["ID_REF"].isna().any():
        raise ValueError(f"Missing/empty probe ID_REF in {series_path}")
    if expr_df["ID_REF"].nunique() != len(expr_df):
        raise ValueError(f"Duplicate probe ID_REF entries in {series_path}")

    expr_df = expr_df.set_index("ID_REF").loc[:, keep_gsms]
    # Validate numeric float64 values and no NaN/Inf
    for col in keep_gsms:
        expr_df[col] = pd.to_numeric(expr_df[col], errors="raise").astype(np.float64)
    vals = expr_df.to_numpy(dtype=np.float64)
    if not np.isfinite(vals).all():
        raise ValueError(f"Non-finite (NaN/Inf) expression values encountered in {series_path}")

    meta_sub = meta_df.loc[keep_gsms].copy()
    series_audit = {
        "total_geo_samples": int(len(gsms)),
        "selected_samples": int(len(keep_gsms)),
        "total_matrix_probes": int(len(expr_df)),
        "value_min": float(vals.min()),
        "value_max": float(vals.max()),
    }
    return meta_sub, expr_df, series_audit


def _parse_gpl6480_annotation(
    gpl_path: Path,
    matrix_probes: list[str],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """
    Parse GPL6480.annot.gz and classify every matrix probe into:
    - unambiguous 1:1 probe-to-gene
    - unmapped_empty_or_dash
    - ambiguous_multi_gene ('///' or ';')
    - unmapped_absent_from_gpl
    """
    gpl_skip: int | None = None
    with gzip.open(gpl_path, "rt", encoding="utf-8", errors="replace") as f:
        for i, raw_line in enumerate(f):
            if raw_line.startswith("!platform_table_begin"):
                gpl_skip = i + 1
                break
    if gpl_skip is None:
        raise ValueError(f"Missing !platform_table_begin in {gpl_path}")

    gpl_df = pd.read_csv(gpl_path, sep="\t", skiprows=gpl_skip, comment="!", low_memory=False)
    for req in ("ID", "Gene symbol"):
        if req not in gpl_df.columns:
            raise ValueError(f"GPL6480 annotation missing required column '{req}'.")

    gpl_df["ID"] = gpl_df["ID"].astype(str).str.strip()
    if gpl_df["ID"].nunique() != len(gpl_df):
        raise ValueError(f"Duplicate probe IDs in {gpl_path}")

    gpl_indexed = gpl_df.set_index("ID", drop=False)
    in_gpl = [p for p in matrix_probes if p in gpl_indexed.index]
    absent_from_gpl = [p for p in matrix_probes if p not in gpl_indexed.index]

    matched = gpl_indexed.loc[in_gpl, ["ID", "Gene symbol"]].copy()
    matched["gene_symbol"] = matched["Gene symbol"].fillna("").astype(str).str.strip()

    is_empty = (matched["gene_symbol"] == "") | (matched["gene_symbol"] == "---")
    is_multi = matched["gene_symbol"].str.contains("///|;", regex=True)

    unambig = matched[~(is_empty | is_multi)].copy()
    gene_counts = unambig["gene_symbol"].value_counts()
    dup_genes = sorted(gene_counts[gene_counts > 1].index.tolist())

    excluded_rows: list[dict[str, str]] = []
    for pid in absent_from_gpl:
        excluded_rows.append({"probe_id": pid, "raw_gene_symbol": "", "exclusion_reason": "absent_from_gpl"})
    for pid, r in matched[is_empty].iterrows():
        excluded_rows.append({"probe_id": str(pid), "raw_gene_symbol": str(r["gene_symbol"]), "exclusion_reason": "unmapped_empty_or_dash"})
    for pid, r in matched[is_multi & ~is_empty].iterrows():
        excluded_rows.append({"probe_id": str(pid), "raw_gene_symbol": str(r["gene_symbol"]), "exclusion_reason": "ambiguous_multi_gene"})

    gene_to_probes_df = (
        unambig.groupby("gene_symbol", sort=True)["ID"]
        .agg(lambda s: ",".join(s.tolist()))
        .reset_index()
        .rename(columns={"ID": "probe_ids"})
    )
    gene_to_probes_df["probe_count"] = (
        unambig.groupby("gene_symbol", sort=True)["ID"].size().to_numpy(dtype=int)
    )

    audit = {
        "total_gpl_records": int(len(gpl_df)),
        "total_probes_in_matrix": int(len(matrix_probes)),
        "probes_absent_from_gpl": int(len(absent_from_gpl)),
        "unmapped_empty_or_dash_excluded": int(is_empty.sum()),
        "ambiguous_multi_gene_excluded": int((is_multi & ~is_empty).sum()),
        "total_excluded_probes": int(len(excluded_rows)),
        "unambiguous_probes_retained": int(len(unambig)),
        "unique_hgnc_genes_exported": int(len(gene_to_probes_df)),
        "duplicate_genes_count": int(len(dup_genes)),
        "aggregation_policy": "median",
        "excluded_probes_table": pd.DataFrame(excluded_rows),
        "gene_to_probes_table": gene_to_probes_df,
    }
    return unambig[["ID", "gene_symbol"]].reset_index(drop=True), audit


def _load_gse32018_sample_manifest(manifest: pd.DataFrame | list[str] | Path | str) -> tuple[list[str], str]:
    """Load selected GSM accessions from a list, DataFrame, or H5AD (obs_names only)."""
    if isinstance(manifest, (str, Path)):
        p = Path(manifest)
        if not p.exists():
            raise FileNotFoundError(f"Sample manifest H5AD not found: {p}")
        ad_b = ad.read_h5ad(p, backed="r")
        try:
            gsms = ad_b.obs_names.astype(str).tolist()
        finally:
            ad_b.file.close()
        desc = f"h5ad_obs_manifest:{p.name}"
    elif isinstance(manifest, pd.DataFrame):
        col = "gsm_accession" if "gsm_accession" in manifest.columns else "sample_id"
        gsms = manifest[col].astype(str).str.strip().tolist() if col in manifest.columns else manifest.index.astype(str).tolist()
        desc = "dataframe_sample_manifest"
    elif isinstance(manifest, (list, tuple)):
        gsms = [str(x).strip() for x in manifest]
        desc = "list_sample_manifest"
    else:
        raise TypeError(f"Unsupported sample_manifest type: {type(manifest).__name__}")

    if not gsms or any(not g for g in gsms):
        raise ValueError("Sample manifest is empty or contains blank GSM accessions.")
    if len(set(gsms)) != len(gsms):
        raise ValueError("Sample manifest contains duplicate GSM accessions.")
    return gsms, desc


def reconstruct_gse32018_from_geo(
    raw_dir: Path | str,
    sample_manifest: pd.DataFrame | list[str] | Path | str,
    *,
    output_h5ad: Path | str | None = None,
    store_float32: bool = True,
) -> ad.AnnData:
    """
    Reconstruct the 37-sample, 19,528-gene GSE32018 MCL bulk microarray AnnData directly
    from official GEO source files:
    - GSE32018_series_matrix.txt.gz (LOWESS-normalized log2 ratios)
    - GPL6480.annot.gz (probe-to-HGNC mapping)

    Uses sample_manifest strictly for GSM cohort selection; all expression values
    come directly from GSE32018_series_matrix.txt.gz using median() probe aggregation.
    """
    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        if out_p.name == "gse32018_mcl_bulk.h5ad":
            raise ValueError("Refusing to write to protected legacy reference 'gse32018_mcl_bulk.h5ad'.")
        if out_p.exists():
            raise FileExistsError(f"Output H5AD already exists; refusing to overwrite: {out_p}")

    raw_path = Path(raw_dir)
    sm_path = raw_path / "GSE32018_series_matrix.txt.gz"
    gpl_path = raw_path / "GPL6480.annot.gz"
    for req in (sm_path, gpl_path):
        if not req.exists():
            raise FileNotFoundError(f"Required official GEO/GPL source file missing: {req}")

    checksums = {
        sm_path.name: _sha256_file(sm_path),
        gpl_path.name: _sha256_file(gpl_path),
    }

    selected_gsms, manifest_source = _load_gse32018_sample_manifest(sample_manifest)
    meta_df, expr_df, series_audit = _parse_gse32018_series_matrix(sm_path, selected_gsms=selected_gsms)
    unambig_df, probe_audit = _parse_gpl6480_annotation(gpl_path, expr_df.index.astype(str).tolist())

    # Aggregate unambiguous probes by median() per HGNC gene symbol
    sub_expr = expr_df.loc[unambig_df["ID"].tolist(), selected_gsms].copy()
    sub_expr["gene_symbol"] = unambig_df["gene_symbol"].tolist()
    gene_df = sub_expr.groupby("gene_symbol", sort=True).median()

    x_arr = gene_df.T.to_numpy(dtype=np.float32 if store_float32 else np.float64)

    # Preserve verbatim GEO tissue_char separately from title-derived tissue_origin
    obs = pd.DataFrame(index=pd.Index(selected_gsms, name="gsm_accession"))
    obs["sample_title"] = meta_df.loc[selected_gsms, "sample_title"].astype(str).tolist()
    obs["histology_prefix"] = [t.split(" (", 1)[0].strip() for t in obs["sample_title"]]
    obs["tissue_char"] = meta_df.loc[selected_gsms, "tissue_char"].astype(str).tolist()

    conditions: list[str] = []
    subtypes: list[str] = []
    tissue_origins: list[str] = []
    for prefix in obs["histology_prefix"]:
        pl = prefix.lower()
        if "mantle cell lymphoma" in pl:
            conditions.append("malignant")
            subtypes.append("MCL")
            tissue_origins.append("lymph_node")
        elif "lymph-node" in pl or "lymph node" in pl:
            conditions.append("normal_b_cell")
            subtypes.append("normal_lymph_node")
            tissue_origins.append("lymph_node")
        elif "tonsil" in pl:
            conditions.append("normal_b_cell")
            subtypes.append("reactive_tonsil")
            tissue_origins.append("tonsil")
        else:
            raise ValueError(f"Unexpected histology_prefix '{prefix}' in selected GSE32018 sample.")

    obs["condition"] = conditions
    obs["subtype"] = subtypes
    obs["tissue_origin"] = tissue_origins
    obs["donor_id"] = selected_gsms
    obs["sample_id"] = selected_gsms
    obs["treatment_status"] = "not_specified_in_geo_metadata"
    obs["cohort_id"] = "GSE32018"

    var_df = pd.DataFrame(
        {"gene_symbol": gene_df.index.astype(str).tolist()},
        index=pd.Index(gene_df.index.astype(str), name="gene_symbol"),
    )

    adata = ad.AnnData(X=x_arr, obs=obs, var=var_df)
    adata.uns["probe_mapping_audit"] = probe_audit
    adata.uns["source_provenance"] = {
        "original_expression_source": f"official_geo_{sm_path.name}",
        "probe_annotation_source": f"official_geo_{gpl_path.name}",
        "platform": "GPL6480",
        "normalization_description": "Agilent Feature Extraction v9.0 background subtraction and LOWESS normalization (log2 ratio)",
        "aggregation_policy": "median",
        "float32_storage_cast": bool(store_float32),
        "sample_selection_source": manifest_source,
        "total_geo_samples": series_audit["total_geo_samples"],
        "selected_cohort_samples": series_audit["selected_samples"],
        "tissue_metadata_note": "tissue_char preserves verbatim GEO !Sample_characteristics_ch1; tissue_origin distinguishes lymph_node vs tonsil from !Sample_title.",
        "source_file_sha256": checksums,
    }

    attach_data_contract(
        adata,
        {
            "assay_type": "bulk_microarray",
            "value_scale": "log2_ratio_normalized",
            "normalization_method": "agilent_gpl6480_normalized_log_ratio",
            "log_transform": "log2",
            "genome_build": "hg19_gpl6480",
            "gene_identifier_type": "HGNC_symbol",
            "raw_counts_available": False,
            "raw_counts_layer": None,
            "source_accession": "GSE32018",
            "processing_version": PROCESSING_VERSION,
        },
    )

    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        tmp_p = out_p.with_name(f".{out_p.name}.tmp.h5ad")
        if tmp_p.exists():
            tmp_p.unlink()
        adata.write_h5ad(tmp_p)
        os.replace(tmp_p, out_p)

    return adata
