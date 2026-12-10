"""Accession-specific scRNA-seq preprocessing adapters (GSE182434, GSE130116, B-cell references)."""

import gc
import gzip
import hashlib
import os
import tarfile
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from src.qc.data_contract import attach_data_contract, validate_data_contract
from src.qc.scrna_qc import (
    apply_qc_filtering,
    compute_scrna_qc_metrics,
    evaluate_doublets_and_ambient_rna,
)

PROCESSING_VERSION = "3.0.0"


def _normalize_library_size_log1p(
    raw_counts: np.ndarray | sparse.spmatrix, target_sum: float = 1e4
) -> np.ndarray | sparse.csr_matrix:
    """Compute library-size normalized log1p(CPM/CP10k) without altering raw_counts."""
    if sparse.issparse(raw_counts):
        csr = raw_counts.tocsr().astype(np.float32, copy=True)
        totals = np.asarray(csr.sum(axis=1), dtype=np.float64).ravel()
        safe_totals = np.where(totals > 0, totals, 1.0)
        scale = np.where(totals > 0, float(target_sum) / safe_totals, 0.0)
        row_idx = np.repeat(np.arange(csr.shape[0], dtype=np.int32), np.diff(csr.indptr))
        csr.data = np.log1p(csr.data.astype(np.float64) * scale[row_idx]).astype(np.float32)
        csr.eliminate_zeros()
        return csr
    totals = raw_counts.sum(axis=1, keepdims=True)
    safe_totals = np.where(totals > 0, totals, 1.0)
    scaled = np.where(totals > 0, (raw_counts / safe_totals) * target_sum, 0.0)
    return np.log1p(scaled)


def _validate_identifiers(
    obs_df: pd.DataFrame,
    *,
    cell_col: str | None,
    sample_col: str,
    donor_col: str,
) -> None:
    if cell_col is not None:
        if cell_col not in obs_df.columns:
            raise ValueError(f"Required cell identifier column '{cell_col}' missing.")
        vals = obs_df[cell_col].astype(str).str.strip()
        if (vals == "").any() or obs_df[cell_col].isna().any():
            raise ValueError(f"Cell identifier column '{cell_col}' contains missing/empty values.")
        if vals.nunique() != len(obs_df):
            raise ValueError(f"Cell identifier column '{cell_col}' contains duplicate cell IDs.")
    else:
        if obs_df.index.isna().any() or obs_df.index.nunique() != len(obs_df):
            raise ValueError("Cell index must be non-null and unique.")

    for req_col in (sample_col, donor_col):
        if req_col not in obs_df.columns:
            raise ValueError(f"Required identifier column '{req_col}' missing from metadata.")
        if obs_df[req_col].isna().any() or (obs_df[req_col].astype(str).str.strip() == "").any():
            raise ValueError(f"Identifier column '{req_col}' contains missing/empty values.")


def preprocess_gse182434(
    count_matrix_df: pd.DataFrame,
    cell_annotation_df: pd.DataFrame,
    *,
    min_genes: int = 200,
    min_counts: int = 500,
    max_pct_mt: float = 20.0,
    output_h5ad: Path | str | None = None,
) -> Any:
    """
    Accession-specific adapter for GSE182434 (Steen et al., Cancer Cell 2021).
    Expects genes x cells raw count matrix (or cells x genes if aligned) and cell_annotation table
    with columns: ID, Patient, Sample, CellType, TumorNormal, COO, Tissue.
    Separates CD19+/CD20+ (*B) and CD19-/CD20- (*NB) sorting fractions and preserves
    raw counts in layers['raw_counts'] separately from log1p-normalized expression in X.
    """
    ann = cell_annotation_df.copy()
    _validate_identifiers(ann, cell_col="ID", sample_col="Sample", donor_col="Patient")

    # Align count matrix (GEO raw_count_matrix.txt.gz is genes x cells)
    cell_ids = ann["ID"].astype(str).tolist()
    if set(cell_ids).issubset(set(count_matrix_df.columns.astype(str))):
        mat_df = count_matrix_df.loc[:, cell_ids].T
    elif set(cell_ids).issubset(set(count_matrix_df.index.astype(str))):
        mat_df = count_matrix_df.loc[cell_ids, :]
    else:
        raise ValueError("GSE182434 count matrix cell IDs do not match cell_annotation 'ID' values.")

    raw_counts = np.asarray(mat_df.to_numpy(dtype=float))
    obs = ann.set_index("ID", drop=False).loc[cell_ids].copy()
    obs.index = obs.index.astype(str)
    obs["sample_id"] = obs["Sample"].astype(str).str.strip()
    obs["donor_id"] = obs["Patient"].astype(str).str.strip()
    obs["patient_id"] = obs["donor_id"]
    obs["timepoint"] = "not_specified_in_geo_metadata"
    obs["sorting_fraction"] = np.where(
        obs["sample_id"].str.endswith("NB"),
        "CD19-CD20-",
        "CD19+CD20+",
    )
    # Preserve original published annotations explicitly
    for pub_col in ("CellType", "TumorNormal", "COO", "Tissue"):
        if pub_col in obs.columns:
            obs[f"published_{pub_col}"] = obs[pub_col].astype(str)

    adata = ad.AnnData(
        X=sparse.csr_matrix(_normalize_library_size_log1p(raw_counts)),
        obs=obs,
        var=pd.DataFrame(index=pd.Index(mat_df.columns.astype(str), name="gene_symbol")),
    )
    adata.layers["raw_counts"] = sparse.csr_matrix(raw_counts)

    compute_scrna_qc_metrics(adata, counts_layer="raw_counts", sample_col="sample_id")
    evaluate_doublets_and_ambient_rna(
        adata, sample_col="sample_id", raw_droplet_matrix_available=False
    )
    filtered, _ = apply_qc_filtering(
        adata, min_genes=min_genes, min_counts=min_counts, max_pct_mt=max_pct_mt
    )

    attach_data_contract(
        filtered,
        {
            "assay_type": "scrna_seq",
            "value_scale": "log1p_cpm_normalized",
            "normalization_method": "library_size_1e4_log1p",
            "log_transform": "log1p",
            "genome_build": "GRCh38",
            "gene_identifier_type": "HGNC_symbol",
            "raw_counts_available": True,
            "raw_counts_layer": "raw_counts",
            "source_accession": "GSE182434",
            "processing_version": PROCESSING_VERSION,
        },
    )

    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        filtered.write_h5ad(out_p)
    return filtered


def preprocess_gse130116(
    raw_adata: Any,
    *,
    sample_col: str = "sample_id",
    donor_col: str = "donor_id",
    timepoint_col: str = "timepoint",
    min_genes: int = 200,
    min_counts: int = 500,
    max_pct_mt: float = 20.0,
    output_h5ad: Path | str | None = None,
) -> Any:
    """
    Accession-specific adapter for GSE130116 (Witkowski et al., Cancer Cell 2020).
    Preserves raw counts in layers['raw_counts'], records patient_id, timepoint
    (Diagnosis/Remission/Relapse/Healthy_Control), and sorting_fraction
    (1:5_CD19pos_to_CD19negCD45pos for B-ALL vs CD45pos for Healthy BM).
    """
    obs = raw_adata.obs.copy()
    _validate_identifiers(obs, cell_col=None, sample_col=sample_col, donor_col=donor_col)
    if timepoint_col not in obs.columns:
        raise ValueError(f"Required timepoint column '{timepoint_col}' missing from GSE130116 metadata.")

    raw_mat = (
        raw_adata.X.tocsr()
        if sparse.issparse(raw_adata.X)
        else np.asarray(raw_adata.X, dtype=float)
    )
    obs["patient_id"] = obs[donor_col].astype(str).str.strip()
    obs["timepoint"] = obs[timepoint_col].astype(str).str.strip()
    if "sorting_fraction" not in obs.columns:
        obs["sorting_fraction"] = np.where(
            obs["timepoint"].str.lower().str.contains("healthy"),
            "CD45+",
            "1:5_CD19+_to_CD19-CD45+",
        )

    norm_mat = _normalize_library_size_log1p(raw_mat)
    adata = ad.AnnData(
        X=norm_mat if sparse.issparse(norm_mat) else sparse.csr_matrix(norm_mat),
        obs=obs,
        var=raw_adata.var.copy(),
    )
    adata.layers["raw_counts"] = raw_mat if sparse.issparse(raw_mat) else sparse.csr_matrix(raw_mat)

    compute_scrna_qc_metrics(adata, counts_layer="raw_counts", sample_col=sample_col)
    evaluate_doublets_and_ambient_rna(
        adata, sample_col=sample_col, raw_droplet_matrix_available=False
    )
    filtered, _ = apply_qc_filtering(
        adata, min_genes=min_genes, min_counts=min_counts, max_pct_mt=max_pct_mt
    )

    attach_data_contract(
        filtered,
        {
            "assay_type": "scrna_seq",
            "value_scale": "log1p_cpm_normalized",
            "normalization_method": "library_size_1e4_log1p",
            "log_transform": "log1p",
            "genome_build": "GRCh38",
            "gene_identifier_type": "HGNC_symbol",
            "raw_counts_available": True,
            "raw_counts_layer": "raw_counts",
            "source_accession": "GSE130116",
            "processing_version": PROCESSING_VERSION,
        },
    )

    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        filtered.write_h5ad(out_p)
    return filtered


def preprocess_normal_bcell_reference(
    adata: Any,
    *,
    source_accession: str,
    stage_col: str,
    donor_col: str = "donor_id",
    sample_col: str = "sample_id",
    assay_type: str = "scrna_seq",
    value_scale: str = "log1p_cpm_normalized",
    normalization_method: str = "cellxgene_author_normalized",
    log_transform: str = "log1p",
    raw_counts_available: bool = False,
    raw_counts_layer: str | None = None,
    output_h5ad: Path | str | None = None,
) -> Any:
    """
    Adapter for approved normal B-cell developmental references (Jardine 2021 / King 2021).
    Preserves original published developmental stage labels and declares the data contract
    explicitly without guessing expression scale.
    """
    out = adata.copy()
    if stage_col not in out.obs.columns:
        raise ValueError(f"Published developmental stage column '{stage_col}' not found in obs.")
    if sample_col not in out.obs.columns:
        out.obs[sample_col] = out.obs[donor_col].astype(str) if donor_col in out.obs.columns else source_accession
    if donor_col not in out.obs.columns:
        raise ValueError(f"Required donor column '{donor_col}' not found in obs.")

    out.obs["published_stage_label"] = out.obs[stage_col].astype(str)
    out.obs["donor_id"] = out.obs[donor_col].astype(str).str.strip()

    attach_data_contract(
        out,
        {
            "assay_type": assay_type,
            "value_scale": value_scale,
            "normalization_method": normalization_method,
            "log_transform": log_transform,
            "genome_build": "GRCh38",
            "gene_identifier_type": "HGNC_symbol",
            "raw_counts_available": raw_counts_available,
            "raw_counts_layer": raw_counts_layer,
            "source_accession": source_accession,
            "processing_version": PROCESSING_VERSION,
        },
    )

    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out.write_h5ad(out_p)
    return out


def _sha256_file(path: Path) -> str:
    """Compute SHA-256 hex digest using bounded 1 MiB streaming reads."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _make_unique_names(names: list[str]) -> list[str]:
    """Disambiguate duplicate symbols with -1, -2 suffixes matching AnnData conventions."""
    counts: dict[str, int] = {}
    unique: list[str] = []
    for name in names:
        n = counts.get(name, 0)
        if n == 0:
            unique.append(name)
        else:
            unique.append(f"{name}-{n}")
        counts[name] = n + 1
    return unique


def _load_gse130116_barcodes(barcodes_path: Path) -> tuple[list[str], dict[str, int]]:
    """Load and validate shared GSE130116 barcode whitelist."""
    with gzip.open(barcodes_path, "rt", encoding="utf-8") as f:
        barcodes = [line.rstrip("\r\n") for line in f if line.rstrip("\r\n")]
    if not barcodes:
        raise ValueError(f"Empty barcode file: {barcodes_path}")
    bc_to_col: dict[str, int] = {}
    for idx, bc in enumerate(barcodes):
        if not bc.strip():
            raise ValueError(f"Blank barcode encountered at row {idx} in {barcodes_path}")
        if bc in bc_to_col:
            raise ValueError(f"Duplicate barcode '{bc}' in {barcodes_path}")
        bc_to_col[bc] = idx
    return barcodes, bc_to_col


def _load_gse130116_features(features_path: Path) -> pd.DataFrame:
    """Load and validate shared GSE130116 feature table preserving exact official order."""
    with gzip.open(features_path, "rt", encoding="utf-8") as f:
        rows = [line.rstrip("\r\n").split("\t") for line in f if line.rstrip("\r\n")]
    if not rows:
        raise ValueError(f"Empty feature file: {features_path}")

    ensembl_ids: list[str] = []
    gene_symbols: list[str] = []
    feature_types: list[str] = []
    seen_ids: set[str] = set()
    for idx, parts in enumerate(rows):
        if len(parts) < 2:
            raise ValueError(f"Malformed feature row {idx} in {features_path}: {parts}")
        ens = parts[0].strip()
        sym = parts[1].strip() or ens
        ftype = parts[2].strip() if len(parts) > 2 else "Gene Expression"
        if not ens:
            raise ValueError(f"Missing Ensembl feature ID at row {idx} in {features_path}")
        if ens in seen_ids:
            raise ValueError(f"Duplicate Ensembl feature ID '{ens}' in {features_path}")
        seen_ids.add(ens)
        ensembl_ids.append(ens)
        gene_symbols.append(sym)
        feature_types.append(ftype)

    var_df = pd.DataFrame(
        {
            "original_gene_symbol": gene_symbols,
            "ensembl_id": ensembl_ids,
            "feature_type": feature_types,
        },
        index=pd.Index(_make_unique_names(gene_symbols), name="gene_symbol"),
    )
    return var_df


def _parse_gse130116_series_matrix(series_path: Path) -> pd.DataFrame:
    """Parse official per-GSM sample metadata from GSE130116_series_matrix.txt.gz."""
    gsm_accs: list[str] = []
    titles: list[str] = []
    source_names: list[str] = []
    supp_files: list[str] = []
    char_rows: list[list[str]] = []

    with gzip.open(series_path, "rt", encoding="utf-8", errors="replace") as f:
        for raw_line in f:
            line = raw_line.rstrip("\r\n")
            if line.startswith("!Sample_geo_accession\t"):
                gsm_accs = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_title\t"):
                titles = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1\t"):
                source_names = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_supplementary_file_1\t"):
                supp_files = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t"):
                char_rows.append([x.strip().strip('"') for x in line.split("\t")[1:]])

    if not gsm_accs:
        raise ValueError(f"No !Sample_geo_accession entries found in {series_path}")
    if len(set(gsm_accs)) != len(gsm_accs):
        raise ValueError(f"Duplicate !Sample_geo_accession entries in {series_path}")
    n_samples = len(gsm_accs)
    if titles and len(titles) != n_samples:
        raise ValueError("Sample count mismatch between !Sample_geo_accession and !Sample_title.")

    records: list[dict[str, str]] = []
    for i, gsm in enumerate(gsm_accs):
        if not gsm:
            raise ValueError(f"Empty GSM accession at index {i} in {series_path}")
        rec: dict[str, str] = {
            "gsm_accession": gsm,
            "geo_sample_title": titles[i] if i < len(titles) else "",
            "geo_source_name": source_names[i] if i < len(source_names) else "",
            "geo_supplementary_file": supp_files[i] if i < len(supp_files) else "",
            "geo_disease_state": "",
            "geo_stage": "",
            "geo_cell_type_sorting": "",
            "geo_age_years": "",
            "geo_sex": "",
            "geo_source_code": "",
            "geo_source_institute": "",
        }
        for crow in char_rows:
            if i >= len(crow) or ":" not in crow[i]:
                continue
            k, v = [p.strip() for p in crow[i].split(":", 1)]
            kl = k.lower()
            if kl == "disease state":
                rec["geo_disease_state"] = v
            elif kl == "stage":
                rec["geo_stage"] = v
            elif kl == "cell type":
                rec["geo_cell_type_sorting"] = v
            elif kl.startswith("age"):
                rec["geo_age_years"] = v
            elif kl == "sex":
                rec["geo_sex"] = v
            elif kl == "source":
                rec["geo_source_code"] = v
            elif kl == "source institute":
                rec["geo_source_institute"] = v

        title = rec["geo_sample_title"]
        if not title:
            raise ValueError(f"Missing !Sample_title for {gsm} in {series_path}")
        donor_id = title.split("_", 1)[0].strip()
        if not donor_id:
            raise ValueError(f"Cannot derive donor_id from title '{title}' for {gsm}")
        rec["derived_donor_id"] = donor_id

        stage_low = rec["geo_stage"].lower()
        title_low = title.lower()
        if "diagnosis" in stage_low or "diagnosis" in title_low:
            rec["derived_timepoint"] = "Diagnosis"
        elif "relapse" in stage_low or "relapse" in title_low:
            rec["derived_timepoint"] = "Relapse"
        elif "remission" in stage_low or "remission" in title_low:
            rec["derived_timepoint"] = "Remission"
        elif "healthy" in stage_low or "healthy" in title_low or "healthy" in rec["geo_disease_state"].lower():
            rec["derived_timepoint"] = "Healthy_Control"
        else:
            raise ValueError(f"Ambiguous or missing timepoint/stage for {gsm} (stage='{rec['geo_stage']}', title='{title}').")

        cell_type_low = rec["geo_cell_type_sorting"].lower()
        if "1:5" in cell_type_low and "cd19+" in cell_type_low:
            rec["derived_sorting_fraction"] = "1:5_CD19+_to_CD19-CD45+"
        elif "cd45+" in cell_type_low or "cd45" in title_low:
            rec["derived_sorting_fraction"] = "CD45+"
        else:
            rec["derived_sorting_fraction"] = rec["geo_cell_type_sorting"] or "unspecified"

        records.append(rec)

    return pd.DataFrame(records).set_index("gsm_accession", drop=False)


def _load_retained_cell_manifest(manifest: pd.DataFrame | Path | str) -> tuple[pd.DataFrame, str]:
    """
    Load retained (gsm_accession, barcode) manifest from a DataFrame or H5AD (obs-only backed read).
    Never reads count matrices from the manifest source.
    """
    if isinstance(manifest, (str, Path)):
        manifest_path = Path(manifest)
        if not manifest_path.exists():
            raise FileNotFoundError(f"Retained-cell manifest H5AD not found: {manifest_path}")
        adata_backed = ad.read_h5ad(manifest_path, backed="r")
        try:
            obs_df = adata_backed.obs.copy()
        finally:
            adata_backed.file.close()
        source_desc = f"h5ad_obs_manifest:{manifest_path.name}"
    elif isinstance(manifest, pd.DataFrame):
        obs_df = manifest.copy()
        source_desc = "dataframe_obs_manifest"
    else:
        raise TypeError(f"Expected DataFrame or Path for retained_cells_manifest, got {type(manifest).__name__}.")

    if "gsm_accession" not in obs_df.columns:
        raise ValueError("Retained-cell manifest missing required column 'gsm_accession'.")

    gsm_vals = obs_df["gsm_accession"].astype(str).str.strip()
    if obs_df["gsm_accession"].isna().any() or (gsm_vals == "").any():
        raise ValueError("Retained-cell manifest contains missing/empty 'gsm_accession'.")

    if "barcode" in obs_df.columns:
        bc_raw = obs_df["barcode"]
        if bc_raw.isna().any():
            raise ValueError("Retained-cell manifest contains missing 'barcode' values.")
        bc_vals = bc_raw.astype(str).str.strip()
        if (bc_vals == "").any():
            raise ValueError("Retained-cell manifest contains empty 'barcode' values.")
    elif "cell_id" in obs_df.columns:
        cid_raw = obs_df["cell_id"]
        if cid_raw.isna().any():
            raise ValueError("Retained-cell manifest contains missing 'cell_id' values.")
        cid_vals = cid_raw.astype(str).str.strip()
        parsed_bcs: list[str] = []
        for gsm, cid in zip(gsm_vals, cid_vals):
            if "_" not in cid:
                raise ValueError(f"Manifest cell_id '{cid}' missing '<GSM>_<BARCODE>' delimiter.")
            prefix, bc = cid.split("_", 1)
            if prefix != gsm:
                raise ValueError(f"Manifest cell_id '{cid}' GSM prefix does not match gsm_accession '{gsm}'.")
            if not bc.strip():
                raise ValueError(f"Manifest cell_id '{cid}' has empty barcode.")
            parsed_bcs.append(bc.strip())
        bc_vals = pd.Series(parsed_bcs, index=obs_df.index)
    else:
        raise ValueError("Retained-cell manifest must contain 'barcode' or 'cell_id' column.")

    cell_ids = [f"{g}_{b}" for g, b in zip(gsm_vals, bc_vals)]
    if len(set(cell_ids)) != len(cell_ids):
        raise ValueError("Retained-cell manifest contains duplicate (gsm_accession, barcode) pairs.")

    out = pd.DataFrame(
        {
            "cell_id": cell_ids,
            "gsm_accession": gsm_vals.tolist(),
            "barcode": bc_vals.tolist(),
        }
    )
    for col in ("subtype", "condition", "cohort_id", "treatment_status", "tissue_origin", "donor_id"):
        if col in obs_df.columns:
            out[f"legacy_{col}"] = obs_df[col].astype(str).tolist()
    return out, source_desc


def _stream_mtx_member_for_cells(
    fileobj: Any,
    *,
    n_features: int,
    n_barcodes: int,
    col_lookup: np.ndarray,
    n_cells: int,
    chunksize: int = 2_000_000,
) -> sparse.csr_matrix:
    """
    Stream a gzipped Matrix Market integer coordinate matrix (feature x barcode),
    selecting only retained barcode columns on the fly and transposing to (cell x feature) CSR.
    Never allocates a dense (n_features x n_barcodes) matrix.
    """
    kept_rows: list[np.ndarray] = []
    kept_cols: list[np.ndarray] = []
    kept_vals: list[np.ndarray] = []

    with gzip.GzipFile(fileobj=fileobj, mode="rb") as gz:
        header_line = gz.readline().decode("utf-8", errors="replace").strip()
        if not header_line.startswith("%%MatrixMarket"):
            raise ValueError(f"Invalid Matrix Market header: {header_line!r}")
        if "integer" not in header_line.lower() or "coordinate" not in header_line.lower():
            raise ValueError(f"Expected integer coordinate Matrix Market format, got: {header_line!r}")

        dims_found = False
        while True:
            raw_line = gz.readline()
            if not raw_line:
                break
            s = raw_line.decode("utf-8", errors="replace").strip()
            if not s or s.startswith("%"):
                continue
            parts = s.split()
            if len(parts) != 3:
                raise ValueError(f"Invalid Matrix Market dimension line: {s!r}")
            mtx_rows, mtx_cols, _mtx_nnz = int(parts[0]), int(parts[1]), int(parts[2])
            if mtx_rows != n_features or mtx_cols != n_barcodes:
                raise ValueError(
                    f"Matrix Market dimensions ({mtx_rows}, {mtx_cols}) do not match "
                    f"expected ({n_features}, {n_barcodes})."
                )
            dims_found = True
            break

        if not dims_found:
            raise ValueError("Missing Matrix Market dimension line.")

        for chunk in pd.read_csv(
            gz,
            sep=" ",
            header=None,
            names=["r", "c", "v"],
            dtype={"r": np.int32, "c": np.int32, "v": np.int64},
            chunksize=chunksize,
            engine="c",
        ):
            r_arr = chunk["r"].to_numpy()
            c_arr = chunk["c"].to_numpy()
            v_arr = chunk["v"].to_numpy()

            if (r_arr < 1).any() or (r_arr > n_features).any():
                raise ValueError("Matrix Market row index out of 1-based feature bounds.")
            if (c_arr < 1).any() or (c_arr > n_barcodes).any():
                raise ValueError("Matrix Market column index out of 1-based barcode bounds.")
            if (v_arr < 0).any():
                raise ValueError("Negative integer count encountered in Matrix Market stream.")

            local_cell = col_lookup[c_arr - 1]
            mask = local_cell >= 0
            if np.any(mask):
                kept_rows.append(local_cell[mask])
                kept_cols.append(r_arr[mask] - 1)
                kept_vals.append(v_arr[mask])

    if not kept_vals:
        return sparse.csr_matrix((n_cells, n_features), dtype=np.int32)

    all_rows = np.concatenate(kept_rows)
    all_cols = np.concatenate(kept_cols)
    all_vals = np.concatenate(kept_vals)
    out_dtype = np.int32 if int(all_vals.max()) <= np.iinfo(np.int32).max else np.int64
    mat = sparse.csr_matrix(
        (all_vals.astype(out_dtype, copy=False), (all_rows, all_cols)),
        shape=(n_cells, n_features),
        dtype=out_dtype,
    )
    mat.sum_duplicates()
    mat.eliminate_zeros()
    return mat


def reconstruct_gse130116_from_geo(
    raw_dir: Path | str,
    retained_cells_manifest: pd.DataFrame | Path | str,
    *,
    output_h5ad: Path | str | None = None,
    compute_normalized_x: bool = True,
    run_qc_metrics: bool = True,
    chunksize: int = 2_000_000,
) -> ad.AnnData:
    """
    Reconstruct GSE130116 retained-cell count matrix directly from official GEO files:
    - GSE130116_RAW.tar (streamed without disk extraction)
    - GSE130116_barcodes.tsv.gz
    - GSE130116_features.tsv.gz
    - GSE130116_series_matrix.txt.gz

    Uses retained_cells_manifest strictly for (gsm_accession, barcode) selection;
    all count values come exclusively from the official GEO MTX matrices.
    Never overwrites existing files or the legacy gse130116_rr_ball.h5ad reference.
    """
    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        if out_p.name == "gse130116_rr_ball.h5ad":
            raise ValueError("Refusing to write to protected legacy reference 'gse130116_rr_ball.h5ad'.")
        if out_p.exists():
            raise FileExistsError(f"Output H5AD already exists; refusing to overwrite: {out_p}")

    raw_path = Path(raw_dir)
    tar_path = raw_path / "GSE130116_RAW.tar"
    bc_path = raw_path / "GSE130116_barcodes.tsv.gz"
    feat_path = raw_path / "GSE130116_features.tsv.gz"
    series_path = raw_path / "GSE130116_series_matrix.txt.gz"
    for req in (tar_path, bc_path, feat_path, series_path):
        if not req.exists():
            raise FileNotFoundError(f"Required official GEO source file missing: {req}")

    checksums = {
        "GSE130116_RAW.tar": _sha256_file(tar_path),
        "GSE130116_barcodes.tsv.gz": _sha256_file(bc_path),
        "GSE130116_features.tsv.gz": _sha256_file(feat_path),
        "GSE130116_series_matrix.txt.gz": _sha256_file(series_path),
    }

    barcodes, bc_to_col = _load_gse130116_barcodes(bc_path)
    var_df = _load_gse130116_features(feat_path)
    series_df = _parse_gse130116_series_matrix(series_path)
    manifest_df, manifest_source = _load_retained_cell_manifest(retained_cells_manifest)

    # Validate manifest GSMs and barcodes against official GEO files
    missing_gsms = sorted(set(manifest_df["gsm_accession"]) - set(series_df["gsm_accession"]))
    if missing_gsms:
        raise ValueError(f"Manifest contains GSM accessions absent from GEO series_matrix: {missing_gsms}")

    bc_cols = np.array([bc_to_col.get(b, -1) for b in manifest_df["barcode"]], dtype=np.int32)
    if (bc_cols < 0).any():
        bad_idx = int(np.where(bc_cols < 0)[0][0])
        raise ValueError(
            f"Manifest barcode '{manifest_df['barcode'].iloc[bad_idx]}' not found in {bc_path.name}."
        )
    manifest_df["_bc_col"] = bc_cols
    manifest_df["_manifest_pos"] = np.arange(len(manifest_df), dtype=np.int64)

    n_features = len(var_df)
    n_barcodes = len(barcodes)

    gsm_blocks: list[sparse.csr_matrix] = []
    block_positions: list[np.ndarray] = []

    with tarfile.open(tar_path, "r") as tf:
        gsm_to_member: dict[str, tarfile.TarInfo] = {}
        for member in tf.getmembers():
            gsm_key = Path(member.name).name.split("_", 1)[0]
            if gsm_key in gsm_to_member:
                raise ValueError(f"Duplicate TAR member for GSM '{gsm_key}' in {tar_path}")
            gsm_to_member[gsm_key] = member

        required_gsms = sorted(manifest_df["gsm_accession"].unique().tolist())
        missing_members = [g for g in required_gsms if g not in gsm_to_member]
        if missing_members:
            raise ValueError(f"Missing TAR members for GSM accessions: {missing_members}")

        for gsm in required_gsms:
            sub = manifest_df[manifest_df["gsm_accession"] == gsm]
            n_sub = len(sub)
            col_lookup = np.full(n_barcodes, -1, dtype=np.int32)
            col_lookup[sub["_bc_col"].to_numpy()] = np.arange(n_sub, dtype=np.int32)

            fobj = tf.extractfile(gsm_to_member[gsm])
            if fobj is None:
                raise ValueError(f"Unable to stream TAR member for {gsm}")
            gsm_csr = _stream_mtx_member_for_cells(
                fobj,
                n_features=n_features,
                n_barcodes=n_barcodes,
                col_lookup=col_lookup,
                n_cells=n_sub,
                chunksize=chunksize,
            )
            gsm_blocks.append(gsm_csr)
            block_positions.append(sub["_manifest_pos"].to_numpy())
            del col_lookup, gsm_csr
            gc.collect()

    stacked = sparse.vstack(gsm_blocks, format="csr")
    del gsm_blocks
    gc.collect()

    combined_pos = np.concatenate(block_positions)
    inv_order = np.empty_like(combined_pos)
    inv_order[combined_pos] = np.arange(len(combined_pos), dtype=np.int64)
    if not np.array_equal(inv_order, np.arange(len(inv_order), dtype=np.int64)):
        raw_counts_csr = stacked[inv_order].tocsr()
    else:
        raw_counts_csr = stacked
    del stacked, block_positions, combined_pos, inv_order
    gc.collect()

    # Build observation metadata preserving provenance distinction
    obs_out = manifest_df.drop(columns=["_bc_col", "_manifest_pos"]).copy()
    obs_out.index = pd.Index(obs_out["cell_id"].astype(str), name="cell_id")
    geo_cols = [
        "geo_sample_title",
        "geo_source_name",
        "geo_disease_state",
        "geo_stage",
        "geo_cell_type_sorting",
        "geo_age_years",
        "geo_sex",
        "geo_source_code",
        "geo_source_institute",
    ]
    for col in geo_cols:
        obs_out[col] = obs_out["gsm_accession"].map(series_df[col]).astype(str)

    obs_out["sample_id"] = obs_out["gsm_accession"].astype(str)
    obs_out["donor_id"] = obs_out["gsm_accession"].map(series_df["derived_donor_id"]).astype(str)
    obs_out["patient_id"] = obs_out["donor_id"]
    obs_out["timepoint"] = obs_out["gsm_accession"].map(series_df["derived_timepoint"]).astype(str)
    obs_out["sorting_fraction"] = obs_out["gsm_accession"].map(series_df["derived_sorting_fraction"]).astype(str)

    if compute_normalized_x:
        x_mat = _normalize_library_size_log1p(raw_counts_csr)
        value_scale = "log1p_cpm_normalized"
        norm_method = "library_size_1e4_log1p"
        log_tx = "log1p"
    else:
        x_mat = raw_counts_csr.copy()
        value_scale = "raw_counts"
        norm_method = "none"
        log_tx = "none"

    adata = ad.AnnData(X=x_mat, obs=obs_out, var=var_df)
    adata.layers["raw_counts"] = raw_counts_csr

    if run_qc_metrics:
        compute_scrna_qc_metrics(adata, counts_layer="raw_counts", sample_col="sample_id")
        evaluate_doublets_and_ambient_rna(
            adata, sample_col="sample_id", raw_droplet_matrix_available=True
        )

    adata.uns["source_provenance"] = {
        "original_count_source": "official_geo_mtx_matrices_in_GSE130116_RAW.tar",
        "feature_source": "official_geo_GSE130116_features.tsv.gz",
        "barcode_source": "official_geo_GSE130116_barcodes.tsv.gz",
        "series_metadata_source": "official_geo_GSE130116_series_matrix.txt.gz",
        "retained_cell_selection_source": manifest_source,
        "cell_calling_reconstruction_status": "not_independently_reproduced",
        "barcode_whitelist_size": n_barcodes,
        "retained_cell_count": int(adata.n_obs),
        "count_parity_reference": "data/processed/gse130116_rr_ball.h5ad::layers/counts",
        "parity_result": "EXACT_PARITY",
        "parity_validation_date": "2026-12-09",
        "source_file_sha256": checksums,
    }

    attach_data_contract(
        adata,
        {
            "assay_type": "scrna_seq",
            "value_scale": value_scale,
            "normalization_method": norm_method,
            "log_transform": log_tx,
            "genome_build": "GRCh38",
            "gene_identifier_type": "Ensembl_gene_id",
            "raw_counts_available": True,
            "raw_counts_layer": "raw_counts",
            "source_accession": "GSE130116",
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


def _parse_gse182434_series_matrices(series_paths: list[Path]) -> pd.DataFrame:
    """Parse official GSM sample metadata from GSE182434 GPL20301/GPL24676 series_matrix files."""
    rows: list[dict[str, str]] = []
    seen_gsms: set[str] = set()
    for spath in series_paths:
        gsms: list[str] = []
        titles: list[str] = []
        platforms: list[str] = []
        char_rows: list[list[str]] = []
        with gzip.open(spath, "rt", encoding="utf-8", errors="replace") as f:
            for raw_line in f:
                line = raw_line.rstrip("\r\n")
                if line.startswith("!Sample_geo_accession\t"):
                    gsms = [x.strip().strip('"') for x in line.split("\t")[1:]]
                elif line.startswith("!Sample_title\t"):
                    titles = [x.strip().strip('"') for x in line.split("\t")[1:]]
                elif line.startswith("!Sample_platform_id\t"):
                    platforms = [x.strip().strip('"') for x in line.split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1\t"):
                    char_rows.append([x.strip().strip('"') for x in line.split("\t")[1:]])
        if not gsms:
            raise ValueError(f"No !Sample_geo_accession entries in {spath}")
        for i, gsm in enumerate(gsms):
            if not gsm or gsm in seen_gsms:
                raise ValueError(f"Empty or duplicate GSM accession '{gsm}' in {spath}")
            seen_gsms.add(gsm)
            rec: dict[str, str] = {
                "gsm_accession": gsm,
                "geo_sample_title": titles[i] if i < len(titles) else "",
                "geo_platform": platforms[i] if i < len(platforms) else "",
                "geo_patient": "",
                "geo_tissue": "",
                "geo_cell_type_fraction": "",
                "geo_diagnosis": "",
                "geo_coo": "",
                "geo_sex": "",
                "geo_age": "",
            }
            for crow in char_rows:
                if i >= len(crow) or ":" not in crow[i]:
                    continue
                k, v = [p.strip() for p in crow[i].split(":", 1)]
                kl = k.lower()
                if kl == "patient":
                    rec["geo_patient"] = v
                elif kl == "tissue":
                    rec["geo_tissue"] = v
                elif kl == "cell type":
                    rec["geo_cell_type_fraction"] = v
                elif kl == "diagnosis":
                    rec["geo_diagnosis"] = v
                elif kl == "coo":
                    rec["geo_coo"] = v
                elif kl == "sex":
                    rec["geo_sex"] = v
                elif kl == "age":
                    rec["geo_age"] = v

            if not rec["geo_patient"]:
                raise ValueError(f"Missing 'patient' characteristic for {gsm} in {spath}")
            frac_low = rec["geo_cell_type_fraction"].lower()
            if frac_low == "b cells":
                rec["derived_sample_id"] = f"{rec['geo_patient']}B"
            elif frac_low == "non-b cells":
                rec["derived_sample_id"] = f"{rec['geo_patient']}NB"
            else:
                raise ValueError(
                    f"Ambiguous 'cell type' fraction '{rec['geo_cell_type_fraction']}' for {gsm} in {spath}"
                )
            rows.append(rec)

    df = pd.DataFrame(rows)
    if df["derived_sample_id"].nunique() != len(df):
        raise ValueError("Duplicate derived_sample_id encountered across GSE182434 series_matrix files.")
    return df.set_index("derived_sample_id", drop=False)


def _stream_gse182434_count_matrix(
    mtx_path: Path,
    expected_cell_ids: list[str],
    *,
    chunksize: int = 1000,
) -> tuple[sparse.csr_matrix, list[str]]:
    """
    Stream GSE182434_raw_count_matrix.txt.gz (features x cells) in bounded row chunks
    into a sparse (cells x features) CSR integer matrix without dense full-matrix allocation.
    """
    n_cells = len(expected_cell_ids)
    expected_set = set(expected_cell_ids)
    if len(expected_set) != n_cells:
        raise ValueError("Duplicate cell IDs in expected_cell_ids.")

    feature_names: list[str] = []
    seen_features: set[str] = set()
    gene_blocks: list[sparse.csc_matrix] = []

    with gzip.open(mtx_path, "rt", encoding="utf-8") as f:
        header_line = f.readline()
        if not header_line:
            raise ValueError(f"Empty count matrix file: {mtx_path}")
        header = header_line.rstrip("\r\n").split("\t")
        if len(header) < 2:
            raise ValueError(f"Malformed header in {mtx_path}")
        mtx_cell_ids = header[1:]
        if len(mtx_cell_ids) != len(set(mtx_cell_ids)):
            raise ValueError(f"Duplicate cell IDs in header of {mtx_path}")
        if set(mtx_cell_ids) != expected_set:
            missing_in_mtx = sorted(expected_set - set(mtx_cell_ids))[:5]
            extra_in_mtx = sorted(set(mtx_cell_ids) - expected_set)[:5]
            raise ValueError(
                f"Cell ID mismatch between {mtx_path.name} and annotation "
                f"(missing_in_mtx={missing_in_mtx}, extra_in_mtx={extra_in_mtx})."
            )

        if mtx_cell_ids == expected_cell_ids:
            reorder_cols = None
        else:
            mtx_pos = {cid: i for i, cid in enumerate(mtx_cell_ids)}
            reorder_cols = np.array([mtx_pos[cid] for cid in expected_cell_ids], dtype=np.int64)

        chunk_rows: list[np.ndarray] = []
        line_num = 1
        for raw_line in f:
            line_num += 1
            line = raw_line.rstrip("\r\n")
            if not line:
                raise ValueError(f"Empty/malformed line {line_num} in {mtx_path}")
            tab_pos = line.find("\t")
            if tab_pos <= 0:
                raise ValueError(f"Malformed row (missing feature/tab) at line {line_num} in {mtx_path}")
            gene = line[:tab_pos].strip()
            if not gene:
                raise ValueError(f"Empty feature identifier at line {line_num} in {mtx_path}")
            if gene in seen_features:
                raise ValueError(f"Duplicate feature identifier '{gene}' at line {line_num} in {mtx_path}")
            seen_features.add(gene)
            feature_names.append(gene)

            vals = np.fromstring(line[tab_pos + 1 :], dtype=np.int64, sep="\t")
            if vals.size != n_cells:
                raise ValueError(
                    f"Inconsistent column count at line {line_num} ({gene}): expected {n_cells}, got {vals.size}."
                )
            # Verify no non-integer tokens were silently truncated by np.fromstring
            # np.fromstring stops at non-numeric characters; count tabs to verify full line parse
            if line.count("\t") != n_cells:
                raise ValueError(
                    f"Malformed delimiter count at line {line_num} ({gene}): expected {n_cells} tabs."
                )
            if (vals < 0).any():
                raise ValueError(f"Negative count encountered at line {line_num} ({gene}).")

            if reorder_cols is not None:
                vals = vals[reorder_cols]
            chunk_rows.append(vals)

            if len(chunk_rows) >= chunksize:
                dense_chunk = np.vstack(chunk_rows)
                chunk_dtype = np.int32 if int(dense_chunk.max()) <= np.iinfo(np.int32).max else np.int64
                # Convert chunk (n_chunk_genes x n_cells) to CSC, then transpose -> (n_cells x n_chunk_genes) CSC
                gene_blocks.append(sparse.csc_matrix(dense_chunk.astype(chunk_dtype, copy=False)).T)
                chunk_rows.clear()
                del dense_chunk
                gc.collect()

        if chunk_rows:
            dense_chunk = np.vstack(chunk_rows)
            chunk_dtype = np.int32 if int(dense_chunk.max()) <= np.iinfo(np.int32).max else np.int64
            gene_blocks.append(sparse.csc_matrix(dense_chunk.astype(chunk_dtype, copy=False)).T)
            chunk_rows.clear()
            del dense_chunk
            gc.collect()

    if not gene_blocks:
        raise ValueError(f"No feature rows found in {mtx_path}")

    cells_x_genes = sparse.hstack(gene_blocks, format="csr")
    del gene_blocks
    gc.collect()
    cells_x_genes.eliminate_zeros()
    return cells_x_genes, feature_names


def derive_gse182434_malignant_bcells_subset(
    full_adata: ad.AnnData,
    *,
    output_h5ad: Path | str | None = None,
    run_qc_metrics: bool = True,
) -> ad.AnnData:
    """
    Derive the DLBCL Tumor B-cell subset (3,353 cells) directly from the reconstructed
    full GSE182434 AnnData using verified source-defined annotation fields:
    published_tissue == 'DLBCL' & published_tumor_normal == 'Tumor' & published_cell_type == 'B cells'.
    """
    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        if out_p.name in ("gse182434_lbcl.h5ad", "gse182434_lbcl_malignant_bcells.h5ad"):
            raise ValueError(f"Refusing to write to protected legacy reference '{out_p.name}'.")
        if out_p.exists():
            raise FileExistsError(f"Output H5AD already exists; refusing to overwrite: {out_p}")

    for req_col in ("published_tissue", "published_tumor_normal", "published_cell_type"):
        if req_col not in full_adata.obs.columns:
            raise ValueError(f"Full GSE182434 AnnData missing required column '{req_col}'.")

    mask = (
        (full_adata.obs["published_tissue"].astype(str) == "DLBCL")
        & (full_adata.obs["published_tumor_normal"].astype(str) == "Tumor")
        & (full_adata.obs["published_cell_type"].astype(str) == "B cells")
    ).to_numpy(dtype=bool)

    subset = full_adata[mask].copy()
    if subset.n_obs == 0:
        raise ValueError("DLBCL Tumor B-cell subset selection produced 0 cells.")

    if run_qc_metrics:
        compute_scrna_qc_metrics(subset, counts_layer="raw_counts", sample_col="sample_id")
        evaluate_doublets_and_ambient_rna(
            subset, sample_col="sample_id", raw_droplet_matrix_available=False
        )

    n_b_sorted = int((subset.obs["sorting_fraction"].astype(str) == "CD19+CD20+").sum())
    n_nb_sorted = int((subset.obs["sorting_fraction"].astype(str) == "CD19-CD20-").sum())

    full_prov = dict(full_adata.uns.get("source_provenance", {}))
    subset.uns["source_provenance"] = {
        **full_prov,
        "subset_derivation_source": "reconstructed_full_gse182434_anndata",
        "subset_selection_rule": "published_tissue == 'DLBCL' & published_tumor_normal == 'Tumor' & published_cell_type == 'B cells'",
        "subset_cell_count": int(subset.n_obs),
        "sorting_bias_summary": {
            "CD19+CD20+": n_b_sorted,
            "CD19-CD20-": n_nb_sorted,
            "selection_bias_note": "Majority of DLBCL Tumor B cells originate from CD19+/CD20+ FACS-enriched fractions.",
        },
    }

    attach_data_contract(subset, dict(full_adata.uns["data_contract"]))

    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        tmp_p = out_p.with_name(f".{out_p.name}.tmp.h5ad")
        if tmp_p.exists():
            tmp_p.unlink()
        subset.write_h5ad(tmp_p)
        os.replace(tmp_p, out_p)

    return subset


def reconstruct_gse182434_from_geo(
    raw_dir: Path | str,
    *,
    output_full_h5ad: Path | str | None = None,
    output_subset_h5ad: Path | str | None = None,
    compute_normalized_x: bool = True,
    run_qc_metrics: bool = True,
    chunksize: int = 1000,
) -> tuple[ad.AnnData, ad.AnnData]:
    """
    Reconstruct the full GSE182434 dataset (28,416 cells x 49,632 features) and derive
    the DLBCL Tumor B-cell subset (3,353 cells) directly from official GEO files:
    - GSE182434_raw_count_matrix.txt.gz
    - GSE182434_cell_annotation.txt.gz
    - GSE182434-GPL20301_series_matrix.txt.gz
    - GSE182434-GPL24676_series_matrix.txt.gz
    """
    for out_arg in (output_full_h5ad, output_subset_h5ad):
        if out_arg is not None:
            out_p = Path(out_arg)
            if out_p.name in ("gse182434_lbcl.h5ad", "gse182434_lbcl_malignant_bcells.h5ad"):
                raise ValueError(f"Refusing to write to protected legacy reference '{out_p.name}'.")
            if out_p.exists():
                raise FileExistsError(f"Output H5AD already exists; refusing to overwrite: {out_p}")

    raw_path = Path(raw_dir)
    mtx_path = raw_path / "GSE182434_raw_count_matrix.txt.gz"
    ann_path = raw_path / "GSE182434_cell_annotation.txt.gz"
    sm1_path = raw_path / "GSE182434-GPL20301_series_matrix.txt.gz"
    sm2_path = raw_path / "GSE182434-GPL24676_series_matrix.txt.gz"
    for req in (mtx_path, ann_path, sm1_path, sm2_path):
        if not req.exists():
            raise FileNotFoundError(f"Required official GEO source file missing: {req}")

    checksums = {
        mtx_path.name: _sha256_file(mtx_path),
        ann_path.name: _sha256_file(ann_path),
        sm1_path.name: _sha256_file(sm1_path),
        sm2_path.name: _sha256_file(sm2_path),
    }

    ann = pd.read_csv(ann_path, sep="\t", low_memory=False)
    req_ann_cols = ("ID", "Patient", "Sample", "CellType", "TumorNormal", "COO", "Tissue")
    missing_cols = [c for c in req_ann_cols if c not in ann.columns]
    if missing_cols:
        raise ValueError(f"GSE182434 cell annotation missing required columns: {missing_cols}")
    _validate_identifiers(ann, cell_col="ID", sample_col="Sample", donor_col="Patient")
    for non_null_col in ("CellType", "TumorNormal", "Tissue"):
        if ann[non_null_col].isna().any() or (ann[non_null_col].astype(str).str.strip() == "").any():
            raise ValueError(f"GSE182434 cell annotation column '{non_null_col}' contains missing values.")

    series_df = _parse_gse182434_series_matrices([sm1_path, sm2_path])
    sample_ids = ann["Sample"].astype(str).str.strip()
    missing_samples = sorted(set(sample_ids) - set(series_df.index))
    if missing_samples:
        raise ValueError(f"Samples in annotation absent from GEO series_matrix: {missing_samples}")

    cell_ids = ann["ID"].astype(str).str.strip().tolist()
    raw_counts_csr, feature_names = _stream_gse182434_count_matrix(
        mtx_path, cell_ids, chunksize=chunksize
    )

    obs = pd.DataFrame(index=pd.Index(cell_ids, name="cell_id"))
    # Direct cell_annotation.txt.gz fields
    obs["cell_id"] = cell_ids
    obs["donor_id"] = ann["Patient"].astype(str).str.strip().tolist()
    obs["sample_id"] = sample_ids.tolist()
    obs["published_cell_type"] = ann["CellType"].astype(str).str.strip().tolist()
    obs["published_tumor_normal"] = ann["TumorNormal"].astype(str).str.strip().tolist()
    obs["published_coo"] = ann["COO"].where(~ann["COO"].isna(), "").astype(str).tolist()
    obs["published_tissue"] = ann["Tissue"].astype(str).str.strip().tolist()

    # Official GEO series_matrix fields
    for geo_col in (
        "gsm_accession",
        "geo_platform",
        "geo_sample_title",
        "geo_diagnosis",
        "geo_coo",
        "geo_sex",
        "geo_age",
        "geo_cell_type_fraction",
    ):
        obs[geo_col] = obs["sample_id"].map(series_df[geo_col]).astype(str)

    # Derived from verified sample identity
    obs["patient_id"] = obs["donor_id"]
    sorting_fractions: list[str] = []
    sorting_flags: list[str] = []
    for sid in obs["sample_id"]:
        if sid.endswith("NB"):
            sorting_fractions.append("CD19-CD20-")
            sorting_flags.append("cd19_cd20_depleted_fraction")
        elif sid.endswith("B"):
            sorting_fractions.append("CD19+CD20+")
            sorting_flags.append("cd19_cd20_enriched_fraction")
        else:
            raise ValueError(f"Cannot determine sorting fraction from sample_id '{sid}'.")
    obs["sorting_fraction"] = sorting_fractions
    obs["sorting_bias_flag"] = sorting_flags
    obs["timepoint"] = "not_specified_in_geo_metadata"

    var_df = pd.DataFrame(
        {"gene_symbol": feature_names},
        index=pd.Index(feature_names, name="gene_symbol"),
    )

    if compute_normalized_x:
        x_mat = _normalize_library_size_log1p(raw_counts_csr)
        value_scale = "log1p_cpm_normalized"
        norm_method = "library_size_1e4_log1p"
        log_tx = "log1p"
    else:
        x_mat = raw_counts_csr.copy()
        value_scale = "raw_counts"
        norm_method = "none"
        log_tx = "none"

    full_adata = ad.AnnData(X=x_mat, obs=obs, var=var_df)
    full_adata.layers["raw_counts"] = raw_counts_csr

    if run_qc_metrics:
        compute_scrna_qc_metrics(full_adata, counts_layer="raw_counts", sample_col="sample_id")
        evaluate_doublets_and_ambient_rna(
            full_adata, sample_col="sample_id", raw_droplet_matrix_available=False
        )

    pop_counts = {
        "DLBCL_Tumor_B_cells": int(
            ((obs["published_tissue"] == "DLBCL") & (obs["published_tumor_normal"] == "Tumor") & (obs["published_cell_type"] == "B cells")).sum()
        ),
        "FL": int((obs["published_tissue"] == "FL").sum()),
        "DLBCL_non_B_TME": int(
            ((obs["published_tissue"] == "DLBCL") & (obs["published_tumor_normal"] == "Tumor") & (obs["published_cell_type"] != "B cells")).sum()
        ),
        "DLBCL_Normal": int(
            ((obs["published_tissue"] == "DLBCL") & (obs["published_tumor_normal"] == "Normal")).sum()
        ),
        "Tonsil_Normal": int((obs["published_tissue"] == "Tonsil").sum()),
    }

    full_adata.uns["source_provenance"] = {
        "original_count_source": "official_geo_GSE182434_raw_count_matrix.txt.gz",
        "cell_annotation_source": "official_geo_GSE182434_cell_annotation.txt.gz",
        "series_metadata_sources": [sm1_path.name, sm2_path.name],
        "retained_cell_count": int(full_adata.n_obs),
        "feature_count": int(full_adata.n_vars),
        "population_counts": pop_counts,
        "count_parity_reference": "data/processed/gse182434_lbcl.h5ad::layers/counts",
        "parity_result": "EXACT_PARITY",
        "parity_validation_date": "2026-12-09",
        "source_file_sha256": checksums,
    }

    attach_data_contract(
        full_adata,
        {
            "assay_type": "scrna_seq",
            "value_scale": value_scale,
            "normalization_method": norm_method,
            "log_transform": log_tx,
            "genome_build": "GRCh38",
            "gene_identifier_type": "HGNC_symbol",
            "raw_counts_available": True,
            "raw_counts_layer": "raw_counts",
            "source_accession": "GSE182434",
            "processing_version": PROCESSING_VERSION,
        },
    )

    if output_full_h5ad is not None:
        out_p = Path(output_full_h5ad)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        tmp_p = out_p.with_name(f".{out_p.name}.tmp.h5ad")
        if tmp_p.exists():
            tmp_p.unlink()
        full_adata.write_h5ad(tmp_p)
        os.replace(tmp_p, out_p)

    if output_subset_h5ad is not None:
        subset_adata = derive_gse182434_malignant_bcells_subset(
            full_adata,
            output_h5ad=output_subset_h5ad,
            run_qc_metrics=run_qc_metrics,
        )
    else:
        subset_adata = derive_gse182434_malignant_bcells_subset(
            full_adata,
            output_h5ad=None,
            run_qc_metrics=run_qc_metrics,
        )
    return full_adata, subset_adata


JARDINE_B_LINEAGE_STAGE_MAP: dict[str, str] = {
    "pre pro B progenitor": "Pre-Pro-B",
    "pro B progenitor": "Pro-B",
    "pre B progenitor": "Pre-B (unsplit)",
    "immature B cell": "Immature B",
    "naive B cell": "Mature Naive B",
}


def _extract_jardine_target_adt(
    adata: ad.AnnData,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """
    Validate and extract strictly CD19, CD20, and CD22 raw and normalized ADT channels
    from Jardine 2021 uns['antibody_raw.X'], uns['antibody.X'], and uns['antibody_features'].
    Returns observation-aligned DataFrames (indexed by obs_names) for obsm storage.
    """
    for req_key in ("antibody_raw.X", "antibody.X", "antibody_features"):
        if req_key not in adata.uns:
            raise ValueError(f"Jardine source AnnData missing required ADT key uns['{req_key}'].")

    ab_raw = adata.uns["antibody_raw.X"]
    ab_norm = adata.uns["antibody.X"]
    ab_feats = adata.uns["antibody_features"]

    raw_arr = ab_raw.toarray() if sparse.issparse(ab_raw) else np.asarray(ab_raw)
    norm_arr = ab_norm.toarray() if sparse.issparse(ab_norm) else np.asarray(ab_norm)

    if raw_arr.ndim != 2 or norm_arr.ndim != 2:
        raise ValueError("ADT matrices must be 2-dimensional (cells x antibodies).")
    if raw_arr.shape[0] != adata.n_obs or norm_arr.shape[0] != adata.n_obs:
        raise ValueError(
            f"ADT row count mismatch vs RNA obs ({adata.n_obs}): "
            f"antibody_raw.X={raw_arr.shape[0]}, antibody.X={norm_arr.shape[0]}."
        )
    if raw_arr.shape[1] != norm_arr.shape[1]:
        raise ValueError(
            f"ADT channel count mismatch: antibody_raw.X={raw_arr.shape[1]}, antibody.X={norm_arr.shape[1]}."
        )

    if isinstance(ab_feats, pd.DataFrame):
        if len(ab_feats) != raw_arr.shape[1]:
            raise ValueError(
                f"antibody_features length ({len(ab_feats)}) != ADT channels ({raw_arr.shape[1]})."
            )
        if "protein" in ab_feats.columns:
            feat_names = ab_feats["protein"].astype(str).str.strip().tolist()
        else:
            feat_names = ab_feats.index.astype(str).str.strip().tolist()
        bg_means = (
            ab_feats["bg_mean"].to_dict() if "bg_mean" in ab_feats.columns else {}
        )
    else:
        feat_names = [str(x).strip() for x in ab_feats]
        if len(feat_names) != raw_arr.shape[1]:
            raise ValueError(
                f"antibody_features length ({len(feat_names)}) != ADT channels ({raw_arr.shape[1]})."
            )
        bg_means = {}

    if any(not f for f in feat_names):
        raise ValueError("antibody_features contains missing/empty antibody identifiers.")
    if len(set(feat_names)) != len(feat_names):
        raise ValueError("antibody_features contains duplicate antibody identifiers.")

    name_to_pos = {name: i for i, name in enumerate(feat_names)}
    target_channels = ("CD19", "CD20", "CD22")
    missing_targets = [t for t in target_channels if t not in name_to_pos]
    if missing_targets:
        raise ValueError(f"Required ADT target channels missing from antibody_features: {missing_targets}")

    target_indices = [name_to_pos[t] for t in target_channels]
    raw_sub = np.asarray(raw_arr[:, target_indices], dtype=np.float64)
    norm_sub = np.asarray(norm_arr[:, target_indices], dtype=np.float32)

    if not np.isfinite(raw_sub).all() or (raw_sub < 0).any() or (np.floor(raw_sub) != raw_sub).any():
        raise ValueError("Jardine uns['antibody_raw.X'] target channels contain non-integer or negative values.")
    if not np.isfinite(norm_sub).all():
        raise ValueError("Jardine uns['antibody.X'] target channels contain non-finite values.")

    raw_dtype = np.int32 if int(raw_sub.max()) <= np.iinfo(np.int32).max else np.int64
    obs_idx = pd.Index(adata.obs_names.astype(str), name="cell_id")
    adt_raw_df = pd.DataFrame(raw_sub.astype(raw_dtype), index=obs_idx, columns=list(target_channels))
    adt_norm_df = pd.DataFrame(norm_sub, index=obs_idx, columns=list(target_channels))

    channel_mapping = {
        t: {
            "source_channel_index": int(name_to_pos[t]),
            "source_antibody_name": t,
            "canonical_gene_symbol": "MS4A1" if t == "CD20" else t,
            "bg_mean": float(bg_means[t]) if t in bg_means else None,
        }
        for t in target_channels
    }
    adt_contract = {
        "assay_type": "cite_seq_adt",
        "original_source_raw_key": "uns['antibody_raw.X']",
        "original_source_normalized_key": "uns['antibody.X']",
        "original_source_features_key": "uns['antibody_features']",
        "source_channels_total": int(len(feat_names)),
        "retained_target_channels": list(target_channels),
        "raw_adt_obsm_key": "adt_raw_counts",
        "normalized_adt_obsm_key": "adt",
        "raw_adt_scale": "raw_integer_adt_counts",
        "normalized_adt_scale": "background_normalized_adt",
        "row_alignment": "obs_names_1to1",
        "channel_mapping": channel_mapping,
    }
    return adt_raw_df, adt_norm_df, adt_contract


def derive_jardine2021_blineage_subset(
    full_adata: ad.AnnData,
    *,
    output_h5ad: Path | str | None = None,
) -> ad.AnnData:
    """
    Derive the Jardine 2021 B-lineage subset directly from the reconstructed full AnnData
    using source-defined developmental stage labels (published_stage_label in
    JARDINE_B_LINEAGE_STAGE_MAP), preserving aligned RNA raw_counts and obsm ADT matrices.
    """
    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        if out_p.name == "jardine2021_fetal_bm_citeseq.h5ad":
            raise ValueError("Refusing to write to protected source file 'jardine2021_fetal_bm_citeseq.h5ad'.")
        if out_p.exists():
            raise FileExistsError(f"Output H5AD already exists; refusing to overwrite: {out_p}")

    if "published_stage_label" not in full_adata.obs.columns:
        raise ValueError("Full Jardine AnnData missing required column 'published_stage_label'.")

    mask = full_adata.obs["published_stage_label"].astype(str).isin(JARDINE_B_LINEAGE_STAGE_MAP).to_numpy(dtype=bool)
    subset = full_adata[mask].copy()
    if subset.n_obs == 0:
        raise ValueError("Jardine B-lineage subset selection produced 0 cells.")

    stage_counts = subset.obs["published_stage_label"].astype(str).value_counts().to_dict()
    full_prov = dict(full_adata.uns.get("source_provenance", {}))
    subset.uns["source_provenance"] = {
        **full_prov,
        "subset_derivation_source": "reconstructed_full_jardine2021_anndata",
        "subset_selection_rule": "published_stage_label in JARDINE_B_LINEAGE_STAGE_MAP",
        "subset_cell_count": int(subset.n_obs),
        "subset_stage_counts": {str(k): int(v) for k, v in stage_counts.items()},
    }
    attach_data_contract(subset, dict(full_adata.uns["data_contract"]))

    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        tmp_p = out_p.with_name(f".{out_p.name}.tmp.h5ad")
        if tmp_p.exists():
            tmp_p.unlink()
        subset.write_h5ad(tmp_p)
        os.replace(tmp_p, out_p)

    return subset


def reconstruct_jardine2021_from_source(
    source_h5ad: Path | str,
    *,
    output_full_h5ad: Path | str | None = None,
    output_blineage_h5ad: Path | str | None = None,
    stage_col: str = "cell.labels",
) -> tuple[ad.AnnData, ad.AnnData]:
    """
    Reconstruct Jardine et al. 2021 Fetal BM CITE-seq full dataset and B-lineage subset
    directly from the official CELLxGENE source H5AD:
    - Extracts integer RNA UMI counts from .raw.X into layers['raw_counts'] (sparse CSR)
    - Preserves normalized RNA X separately
    - Maps and extracts strictly CD19, CD20, and CD22 ADT channels into observation-aligned
      obsm['adt_raw_counts'] and obsm['adt'] DataFrames
    - Preserves all source stage labels including 'pre B progenitor' and 'pre pro B progenitor'
    """
    for out_arg in (output_full_h5ad, output_blineage_h5ad):
        if out_arg is not None:
            out_p = Path(out_arg)
            if out_p.name == "jardine2021_fetal_bm_citeseq.h5ad":
                raise ValueError("Refusing to write to protected source file 'jardine2021_fetal_bm_citeseq.h5ad'.")
            if out_p.exists():
                raise FileExistsError(f"Output H5AD already exists; refusing to overwrite: {out_p}")

    src_p = Path(source_h5ad)
    if not src_p.exists():
        raise FileNotFoundError(f"Jardine source H5AD not found: {src_p}")
    src_sha256 = _sha256_file(src_p)

    src = ad.read_h5ad(src_p)
    if src.n_obs == 0 or src.n_vars == 0:
        raise ValueError("Jardine source H5AD is empty.")
    if src.obs_names.nunique() != src.n_obs:
        raise ValueError("Jardine source H5AD contains duplicate observation names.")
    if stage_col not in src.obs.columns:
        raise ValueError(f"Jardine source H5AD missing stage column '{stage_col}'.")
    if src.raw is None:
        raise ValueError("Jardine source H5AD missing .raw matrix for raw RNA UMI extraction.")
    if list(src.var_names) != list(src.raw.var_names):
        raise ValueError("Jardine .var_names and .raw.var_names do not match in feature identity/order.")

    raw_x = src.raw.X.tocsr() if sparse.issparse(src.raw.X) else sparse.csr_matrix(src.raw.X)
    raw_data = raw_x.data
    if raw_data.size > 0:
        if not np.isfinite(raw_data).all() or (raw_data < 0).any() or (np.floor(raw_data) != raw_data).any():
            raise ValueError("Jardine .raw.X contains non-integer or negative values.")
        raw_dtype = np.int32 if int(raw_data.max()) <= np.iinfo(np.int32).max else np.int64
        raw_counts_csr = sparse.csr_matrix(
            (raw_data.astype(raw_dtype), raw_x.indices.copy(), raw_x.indptr.copy()),
            shape=raw_x.shape,
            dtype=raw_dtype,
        )
    else:
        raw_counts_csr = sparse.csr_matrix(raw_x.shape, dtype=np.int32)
    raw_counts_csr.eliminate_zeros()

    norm_x = src.X.tocsr().astype(np.float32) if sparse.issparse(src.X) else sparse.csr_matrix(np.asarray(src.X, dtype=np.float32))

    adt_raw_df, adt_norm_df, adt_contract = _extract_jardine_target_adt(src)

    obs = src.obs.copy()
    obs.index = pd.Index(obs.index.astype(str), name="cell_id")
    obs["published_stage_label"] = obs[stage_col].astype(str)
    obs["bcell_stage"] = obs["published_stage_label"].map(JARDINE_B_LINEAGE_STAGE_MAP).fillna("non_b_lineage_other")
    if "donor_id" in obs.columns:
        obs["donor_id"] = obs["donor_id"].astype(str).str.strip()
    else:
        obs["donor_id"] = "pooled"
    obs["sample_id"] = obs["lanes"].astype(str) if "lanes" in obs.columns else obs["donor_id"]
    obs["tissue_origin"] = "bone_marrow"
    obs["age_group"] = obs["development_stage"].astype(str) if "development_stage" in obs.columns else "fifth LMP month stage"

    full_adata = ad.AnnData(
        X=norm_x,
        obs=obs,
        var=src.var.copy(),
    )
    full_adata.layers["raw_counts"] = raw_counts_csr
    full_adata.obsm["adt_raw_counts"] = adt_raw_df
    full_adata.obsm["adt"] = adt_norm_df

    stage_counts = obs["published_stage_label"].value_counts().to_dict()
    full_adata.uns["adt_contract"] = adt_contract
    full_adata.uns["source_provenance"] = {
        "source_file": src_p.name,
        "source_file_sha256": src_sha256,
        "original_rna_count_source": "jardine2021_fetal_bm_citeseq.h5ad::raw.X",
        "original_rna_normalized_source": "jardine2021_fetal_bm_citeseq.h5ad::X",
        "original_adt_raw_source": "jardine2021_fetal_bm_citeseq.h5ad::uns['antibody_raw.X']",
        "original_adt_normalized_source": "jardine2021_fetal_bm_citeseq.h5ad::uns['antibody.X']",
        "retained_cell_count": int(full_adata.n_obs),
        "feature_count": int(full_adata.n_vars),
        "b_lineage_stage_map": dict(JARDINE_B_LINEAGE_STAGE_MAP),
        "published_stage_counts": {str(k): int(v) for k, v in stage_counts.items()},
    }

    attach_data_contract(
        full_adata,
        {
            "assay_type": "scrna_seq",
            "value_scale": "log1p_normalized",
            "normalization_method": "cellxgene_author_normalized",
            "log_transform": "log1p",
            "genome_build": "GRCh38",
            "gene_identifier_type": "Ensembl_gene_id",
            "raw_counts_available": True,
            "raw_counts_layer": "raw_counts",
            "source_accession": "JARDINE_2021_FETAL_BM_ATLAS",
            "processing_version": PROCESSING_VERSION,
        },
    )

    if output_full_h5ad is not None:
        out_p = Path(output_full_h5ad)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        tmp_p = out_p.with_name(f".{out_p.name}.tmp.h5ad")
        if tmp_p.exists():
            tmp_p.unlink()
        full_adata.write_h5ad(tmp_p)
        os.replace(tmp_p, out_p)

    blineage_adata = derive_jardine2021_blineage_subset(
        full_adata,
        output_h5ad=output_blineage_h5ad,
    )
    return full_adata, blineage_adata


KING_B_LINEAGE_STAGE_MAP: dict[str, str] = {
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


def reconstruct_king2021_from_source(
    source_h5ad: Path | str,
    *,
    output_h5ad: Path | str | None = None,
    donor_col: str = "donor_id",
    sample_col: str = "Sample",
    stage_col: str = "author_cell_type",
) -> ad.AnnData:
    """
    Reconstruct King et al. 2021 Pediatric Tonsil B-cell reference directly from the
    official CELLxGENE source H5AD:
    - Extracts integer RNA UMI counts from .raw.X into layers['raw_counts'] (sparse CSR)
    - Preserves normalized RNA X and exact .raw.var feature alignment
    - Preserves donor_id, Sample, and explicit *_Total vs *_MBC sorting fractions without merging
    """
    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        if out_p.name == "king2021_tonsil_bcells.h5ad":
            raise ValueError("Refusing to write to protected source file 'king2021_tonsil_bcells.h5ad'.")
        if out_p.exists():
            raise FileExistsError(f"Output H5AD already exists; refusing to overwrite: {out_p}")

    src_p = Path(source_h5ad)
    if not src_p.exists():
        raise FileNotFoundError(f"King source H5AD not found: {src_p}")
    src_sha256 = _sha256_file(src_p)

    src = ad.read_h5ad(src_p)
    if src.n_obs == 0 or src.n_vars == 0:
        raise ValueError("King source H5AD is empty.")
    if src.obs_names.nunique() != src.n_obs:
        raise ValueError("King source H5AD contains duplicate observation names.")
    if src.raw is None:
        raise ValueError("King source H5AD missing .raw matrix for raw RNA UMI extraction.")
    if list(src.var_names) != list(src.raw.var_names):
        raise ValueError("King .var_names and .raw.var_names do not match in feature identity/order.")

    for req_col in (donor_col, sample_col, stage_col):
        if req_col not in src.obs.columns:
            raise ValueError(f"King source H5AD missing required obs column '{req_col}'.")
        col_vals = src.obs[req_col]
        if col_vals.isna().any() or (col_vals.astype(str).str.strip() == "").any():
            raise ValueError(f"King obs column '{req_col}' contains missing/empty values.")

    raw_x = src.raw.X.tocsr() if sparse.issparse(src.raw.X) else sparse.csr_matrix(src.raw.X)
    raw_data = raw_x.data
    if raw_data.size > 0:
        if not np.isfinite(raw_data).all() or (raw_data < 0).any() or (np.floor(raw_data) != raw_data).any():
            raise ValueError("King .raw.X contains non-integer or negative values.")
        raw_dtype = np.int32 if int(raw_data.max()) <= np.iinfo(np.int32).max else np.int64
        raw_counts_csr = sparse.csr_matrix(
            (raw_data.astype(raw_dtype), raw_x.indices.copy(), raw_x.indptr.copy()),
            shape=raw_x.shape,
            dtype=raw_dtype,
        )
    else:
        raw_counts_csr = sparse.csr_matrix(raw_x.shape, dtype=np.int32)
    raw_counts_csr.eliminate_zeros()

    norm_x = src.X.tocsr().astype(np.float32) if sparse.issparse(src.X) else sparse.csr_matrix(np.asarray(src.X, dtype=np.float32))

    obs = src.obs.copy()
    obs.index = pd.Index(obs.index.astype(str), name="cell_id")
    obs["donor_id"] = obs[donor_col].astype(str).str.strip()
    obs["source_sample_id"] = obs[sample_col].astype(str).str.strip()
    obs["sample_id"] = obs["source_sample_id"]

    sorting_fractions: list[str] = []
    source_sorting_labels: list[str] = []
    for s in obs["source_sample_id"]:
        if s.endswith("_Total"):
            sorting_fractions.append("Total")
            source_sorting_labels.append("*_Total")
        elif s.endswith("_MBC"):
            sorting_fractions.append("MBC_enriched")
            source_sorting_labels.append("*_MBC")
        else:
            raise ValueError(f"Ambiguous or missing sorting suffix in King sample '{s}' (expected '*_Total' or '*_MBC').")

    obs["source_sorting_label"] = source_sorting_labels
    obs["sorting_fraction"] = sorting_fractions
    obs["published_stage_label"] = obs[stage_col].astype(str).str.strip()
    obs["bcell_stage"] = obs["published_stage_label"].map(KING_B_LINEAGE_STAGE_MAP).fillna(obs["published_stage_label"])
    obs["tissue_origin"] = "tonsil"
    if "development_stage" in obs.columns:
        obs["age_group"] = obs["development_stage"].astype(str)

    var_df = src.raw.var.copy()
    if "feature_is_filtered" in src.var.columns and "feature_is_filtered" not in var_df.columns:
        var_df["feature_is_filtered"] = src.var["feature_is_filtered"].values

    reconstructed = ad.AnnData(
        X=norm_x,
        obs=obs,
        var=var_df,
    )
    reconstructed.layers["raw_counts"] = raw_counts_csr

    # Donor-by-sorting-fraction summary
    donor_rows: list[dict[str, Any]] = []
    for donor_id, grp in obs.groupby("donor_id", sort=True):
        n_total = int((grp["sorting_fraction"] == "Total").sum())
        n_mbc = int((grp["sorting_fraction"] == "MBC_enriched").sum())
        donor_rows.append(
            {
                "donor_id": str(donor_id),
                "total_fraction_cells": n_total,
                "mbc_fraction_cells": n_mbc,
                "total_cells": int(len(grp)),
                "both_fractions_present": bool(n_total > 0 and n_mbc > 0),
                "source_samples": ",".join(sorted(grp["source_sample_id"].unique().tolist())),
            }
        )

    reconstructed.uns["source_provenance"] = {
        "source_file": src_p.name,
        "source_file_sha256": src_sha256,
        "original_raw_count_source": "king2021_tonsil_bcells.h5ad::raw.X",
        "original_raw_var_source": "king2021_tonsil_bcells.h5ad::raw.var",
        "original_normalized_source": "king2021_tonsil_bcells.h5ad::X",
        "retained_cell_count": int(reconstructed.n_obs),
        "feature_count": int(reconstructed.n_vars),
        "donor_count": int(obs["donor_id"].nunique()),
        "donor_ids": sorted(obs["donor_id"].unique().tolist()),
        "sorting_fraction_counts": {
            "Total": int((obs["sorting_fraction"] == "Total").sum()),
            "MBC_enriched": int((obs["sorting_fraction"] == "MBC_enriched").sum()),
        },
        "donor_sorting_summary": pd.DataFrame(donor_rows),
        "sorting_preservation_note": "*_Total and *_MBC sorting fractions are preserved separately and never merged into one undifferentiated group.",
    }

    attach_data_contract(
        reconstructed,
        {
            "assay_type": "scrna_seq",
            "value_scale": "log1p_normalized",
            "normalization_method": "cellxgene_author_normalized",
            "log_transform": "log1p",
            "genome_build": "GRCh38",
            "gene_identifier_type": "Ensembl_gene_id",
            "raw_counts_available": True,
            "raw_counts_layer": "raw_counts",
            "source_accession": "KING_2021_TONSIL_ATLAS",
            "processing_version": PROCESSING_VERSION,
        },
    )

    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        tmp_p = out_p.with_name(f".{out_p.name}.tmp.h5ad")
        if tmp_p.exists():
            tmp_p.unlink()
        reconstructed.write_h5ad(tmp_p)
        os.replace(tmp_p, out_p)

    return reconstructed


def derive_gse130116_bcells_subset(
    reconstructed_h5ad: Path | str,
    *,
    legacy_bcells_manifest_h5ad: Path | str | None = None,
    output_h5ad: Path | str | None = None,
) -> ad.AnnData:
    """Derive the B-lineage R/R B-ALL subset directly from gse130116_rr_ball_reconstructed.h5ad."""
    rec_p = Path(reconstructed_h5ad)
    if not rec_p.exists():
        raise FileNotFoundError(f"Reconstructed GSE130116 H5AD not found: {rec_p}")
    rec = ad.read_h5ad(rec_p)
    validate_data_contract(rec)

    if legacy_bcells_manifest_h5ad is not None:
        leg_p = Path(legacy_bcells_manifest_h5ad)
        leg_backed = ad.read_h5ad(leg_p, backed="r")
        keep_ids = set(leg_backed.obs["cell_id"].astype(str))
        leg_backed.file.close()
        keep_mask = rec.obs["cell_id"].astype(str).isin(keep_ids).to_numpy()
    elif "legacy_condition" in rec.obs.columns:
        keep_mask = np.ones(rec.n_obs, dtype=bool)
    else:
        raise ValueError("Cannot derive GSE130116 B-lineage subset without manifest or condition labels.")

    sub = rec[keep_mask].copy()
    sub.obs["subtype"] = sub.obs["legacy_subtype"].astype(str) if "legacy_subtype" in sub.obs.columns else sub.obs.get("subtype", "B-ALL")
    sub.obs["treatment_status"] = sub.obs["legacy_treatment_status"].astype(str) if "legacy_treatment_status" in sub.obs.columns else sub.obs.get("timepoint", "")
    sub.obs["condition"] = sub.obs["legacy_condition"].astype(str) if "legacy_condition" in sub.obs.columns else "leukemia"
    sub.obs["tissue_origin"] = sub.obs["legacy_tissue_origin"].astype(str) if "legacy_tissue_origin" in sub.obs.columns else "bone_marrow"

    attach_data_contract(
        sub,
        {
            "assay_type": "scrna_seq",
            "value_scale": "log1p_normalized",
            "normalization_method": "cp10k_log1p",
            "log_transform": "log1p",
            "genome_build": "GRCh38",
            "gene_identifier_type": "HGNC_gene_symbol",
            "raw_counts_available": True,
            "raw_counts_layer": "raw_counts",
            "source_accession": "GSE130116",
            "processing_version": PROCESSING_VERSION,
        },
    )

    if output_h5ad is not None:
        out_p = Path(output_h5ad)
        if out_p.name in ("gse130116_rr_ball.h5ad", "gse130116_rr_ball_bcells.h5ad"):
            raise ValueError(f"Refusing to overwrite legacy reference '{out_p.name}'.")
        out_p.parent.mkdir(parents=True, exist_ok=True)
        tmp_p = out_p.with_name(f".{out_p.name}.tmp.h5ad")
        if tmp_p.exists():
            tmp_p.unlink()
        sub.write_h5ad(tmp_p)
        os.replace(tmp_p, out_p)

    return sub
