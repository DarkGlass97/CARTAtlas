"""Memory-safe sparse ingestion adapters for Stage 4 complementary CARTAtlas cohorts.

Supports:
1. GSE153358: Pediatric B-ALL CITE-seq (4 patients x 3 timepoints; RNA + CD19/CD20/CD22 ADT;
   non-independent SuperSeries GSE134759 overlap with GSE130116; 1:5 CD19+/CD19-CD45+ sorting).
2. GSE303064: Adult MCL scRNA-seq (20 samples / 11 patients, 4 paired primary/relapse;
   public processed GEO 10x HDF5 matrices; raw FASTQ restricted at SND doi:10.48723/kfy8-5r05).
3. GSE153697: Post-CD19 CAR-T B-ALL case study (n=1 patient across T1/T2 x CD19+/CD19- groups).
4. GSE132509: Pediatric B-ALL diagnosis (ETV6-RUNX1, HHD) separated strictly from Pre-T ALL
   (excluded) and 3 healthy pediatric bone marrow mononuclear cell controls (PBMMC_1..3).
5. ROIDER_2020_HEIDATA (heiDATA doi:10.11588/data/VRJUNV): Unsorted lymph node DLBCL1-3 and
   reactive lymph node rLN1-3 controls (cross-check for GSE182434 FACS sorting bias).
"""

from __future__ import annotations

import gc
import gzip
import os
from pathlib import Path
import re
import tarfile
import tempfile
from typing import Any
import zipfile

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import io as scipy_io
from scipy import sparse

from src.preprocessing.scrna_adapters import (
    PROCESSING_VERSION,
    _normalize_library_size_log1p,
)
from src.qc.data_contract import attach_data_contract, validate_data_contract

APPROVED_ADT_CHANNEL_MAP = {
    "CD19": "ADT-CD19-CD19",
    "CD20": "ADT-CD20-MS4A1",
    "CD22": "ADT-CD22-CD22",
}


def _atomic_write_h5ad(adata: ad.AnnData, output_h5ad: Path | str) -> Path:
    out_p = Path(output_h5ad)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    tmp_p = out_p.with_name(f".{out_p.name}.tmp.h5ad")
    if tmp_p.exists():
        tmp_p.unlink()
    adata.write_h5ad(tmp_p)
    os.replace(tmp_p, out_p)
    return out_p


def _attach_qc_obs_metrics(adata: ad.AnnData, raw_layer: str = "raw_counts") -> None:
    mat = adata.layers[raw_layer]
    totals = np.asarray(mat.sum(axis=1), dtype=np.float64).ravel()
    if sparse.issparse(mat):
        n_genes = np.diff(mat.tocsr().indptr)
    else:
        n_genes = np.sum(mat > 0, axis=1)
    mt_mask = np.asarray(adata.var_names.astype(str).str.upper().str.startswith("MT-"), dtype=bool)
    if not np.any(mt_mask) and "gene_symbol" in adata.var.columns:
        mt_mask = np.asarray(
            adata.var["gene_symbol"].astype(str).str.upper().str.startswith("MT-"), dtype=bool
        )
    if np.any(mt_mask):
        mt_sum = np.asarray(mat[:, mt_mask].sum(axis=1), dtype=np.float64).ravel()
        pct_mt = np.where(totals > 0, (mt_sum / totals) * 100.0, 0.0)
    else:
        pct_mt = np.zeros(adata.n_obs, dtype=np.float64)
    adata.obs["total_counts"] = totals.astype(np.float64)
    adata.obs["n_genes_by_counts"] = np.asarray(n_genes, dtype=np.int32)
    adata.obs["pct_counts_mt"] = pct_mt.astype(np.float64)
    adata.obs["pct_counts_mt_role"] = "technical_qc_only"


def reconstruct_gse153358_from_source(
    raw_dir: Path | str = Path("data/raw/GSE153358"),
    *,
    output_h5ad: Path | str | None = Path("data/processed/gse153358_ball_citeseq_reconstructed.h5ad"),
) -> ad.AnnData:
    """Reconstruct sparse CITE-seq AnnData for GSE153358 with aligned RNA + CD19/CD20/CD22 ADT."""
    rdir = Path(raw_dir)
    meta_p = rdir / "GSE153358_metadata.csv.gz"
    rna_p = rdir / "GSE153358_counts.rna.raw.csv.gz"
    adt_raw_p = rdir / "GSE153358_counts.adt.raw.csv.gz"
    adt_norm_p = rdir / "GSE153358_counts.adt.normalized.csv.gz"
    for p in (meta_p, rna_p, adt_raw_p, adt_norm_p):
        if not p.exists():
            raise FileNotFoundError(f"Missing GSE153358 source file: {p}")

    meta = pd.read_csv(meta_p)
    meta["cell_id"] = meta["cell"].astype(str)
    meta = meta.drop_duplicates(subset=["cell_id"]).set_index("cell_id", drop=False)
    cell_index = pd.Index(meta["cell_id"].astype(str))
    n_cells = len(cell_index)
    cell_to_row = {cid: i for i, cid in enumerate(cell_index)}

    # Stream RNA raw counts CSV (genes x cells) into sparse triplets aligned to meta row order
    rows_idx: list[np.ndarray] = []
    cols_idx: list[np.ndarray] = []
    vals_arr: list[np.ndarray] = []
    gene_names: list[str] = []
    with gzip.open(rna_p, "rt", encoding="utf-8") as handle:
        header = [tok.strip().strip('"') for tok in handle.readline().rstrip("\n\r").split(",")]
        rna_cell_cols = header[1:]
        if set(rna_cell_cols) != set(cell_index):
            raise ValueError("GSE153358 RNA CSV columns do not match metadata cell IDs.")
        col_to_cell_row = np.array([cell_to_row[c] for c in rna_cell_cols], dtype=np.int32)
        for g_idx, line in enumerate(handle):
            comma = line.find(",")
            gene = line[:comma].strip().strip('"')
            gene_names.append(gene)
            arr = np.fromstring(line[comma + 1 :], sep=",", dtype=np.int32)
            nz = np.flatnonzero(arr)
            if nz.size:
                rows_idx.append(col_to_cell_row[nz])
                cols_idx.append(np.full(nz.size, g_idx, dtype=np.int32))
                vals_arr.append(arr[nz])

    raw_csr = sparse.coo_matrix(
        (np.concatenate(vals_arr), (np.concatenate(rows_idx), np.concatenate(cols_idx))),
        shape=(n_cells, len(gene_names)),
        dtype=np.int32,
    ).tocsr()
    del rows_idx, cols_idx, vals_arr
    gc.collect()

    # Read ONLY target ADT channels (CD19, CD20, CD22), reindexed strictly to cell_index
    def _extract_adt_targets(csv_gz_path: Path, dtype: Any) -> np.ndarray:
        target_set = set(APPROVED_ADT_CHANNEL_MAP.values())
        found: dict[str, np.ndarray] = {}
        with gzip.open(csv_gz_path, "rt", encoding="utf-8") as handle:
            hdr = [tok.strip().strip('"') for tok in handle.readline().rstrip("\n\r").split(",")]
            adt_cells = hdr[1:]
            if set(adt_cells) != set(cell_index):
                raise ValueError(f"GSE153358 ADT columns in {csv_gz_path.name} do not match metadata.")
            perm = np.array([cell_to_row[c] for c in adt_cells], dtype=np.int32)
            for line in handle:
                comma = line.find(",")
                feat = line[:comma].strip().strip('"')
                if feat in target_set:
                    vals = np.fromstring(line[comma + 1 :], sep=",", dtype=dtype)
                    ordered = np.empty(n_cells, dtype=dtype)
                    ordered[perm] = vals
                    found[feat] = ordered
        missing = sorted(target_set - set(found))
        if missing:
            raise ValueError(f"Missing target ADT channels in {csv_gz_path.name}: {missing}")
        return np.column_stack(
            [
                found[APPROVED_ADT_CHANNEL_MAP["CD19"]],
                found[APPROVED_ADT_CHANNEL_MAP["CD20"]],
                found[APPROVED_ADT_CHANNEL_MAP["CD22"]],
            ]
        )

    adt_raw = _extract_adt_targets(adt_raw_p, np.int32)
    adt_norm = _extract_adt_targets(adt_norm_p, np.float32)

    obs = pd.DataFrame(index=cell_index)
    obs["cell_id"] = cell_index.to_numpy()
    obs["donor_id"] = meta["library"].astype(str).to_numpy()
    obs["sample_name"] = meta["sample_name"].astype(str).to_numpy()
    obs["timepoint"] = [
        s.split("_")[1].lower() if "_" in s else "unspecified"
        for s in obs["sample_name"].astype(str)
    ]
    obs["published_celltype"] = meta["celltype6"].astype(str).to_numpy()
    obs["published_celltype5"] = meta["celltype5"].astype(str).to_numpy()
    obs["published_celltype_cluster"] = meta["celltypeclust"].astype(str).to_numpy()
    obs["sorting_fraction"] = "1:5_CD19+_to_CD19-CD45+"
    obs["sorting_bias_flag"] = "mixture_sorted_1_to_5_cd19_pos_and_neg"
    obs["superseries_accession"] = "GSE134759"
    obs["overlaps_gse130116"] = obs["donor_id"].isin(["ETV003", "PH002"]).to_numpy()
    obs["non_independent_external_cohort_flag"] = True

    var = pd.DataFrame({"gene_symbol": gene_names}, index=pd.Index(gene_names, dtype=str))
    norm_x = _normalize_library_size_log1p(raw_csr, target_sum=1e4)
    adata = ad.AnnData(X=norm_x, obs=obs, var=var)
    adata.layers["raw_counts"] = raw_csr
    adata.obsm["adt_raw_counts"] = adt_raw
    adata.obsm["adt"] = adt_norm
    adata.uns["adt_contract"] = {
        "retained_target_channels": ["CD19", "CD20", "CD22"],
        "source_channel_names": [
            APPROVED_ADT_CHANNEL_MAP["CD19"],
            APPROVED_ADT_CHANNEL_MAP["CD20"],
            APPROVED_ADT_CHANNEL_MAP["CD22"],
        ],
        "row_alignment": "obs_names_1to1",
        "adt_raw_obsm_key": "adt_raw_counts",
        "adt_normalized_obsm_key": "adt",
    }
    _attach_qc_obs_metrics(adata)
    attach_data_contract(
        adata,
        {
            "assay_type": "cite_seq",
            "value_scale": "log1p_normalized",
            "normalization_method": "cp10k_log1p",
            "log_transform": "log1p",
            "genome_build": "GRCh38",
            "gene_identifier_type": "HGNC_gene_symbol",
            "raw_counts_available": True,
            "raw_counts_layer": "raw_counts",
            "source_accession": "GSE153358",
            "processing_version": PROCESSING_VERSION,
        },
    )
    validate_data_contract(adata, expected_assay_type="cite_seq", require_raw_counts=True)
    if output_h5ad is not None:
        _atomic_write_h5ad(adata, output_h5ad)
    return adata


def _parse_gse303064_series_matrix(series_gz: Path) -> list[dict[str, str]]:
    titles, gsms, tissues = [], [], []
    with gzip.open(series_gz, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("!Sample_title\t"):
                titles = [x.strip().strip('"').split(",")[0].strip() for x in line.rstrip("\n\r").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession\t"):
                gsms = [x.strip().strip('"') for x in line.rstrip("\n\r").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t") and '"tissue:' in line:
                tissues = [
                    x.strip().strip('"').replace("tissue:", "").strip()
                    for x in line.rstrip("\n\r").split("\t")[1:]
                ]
    if not (len(titles) == len(gsms) == len(tissues) == 20):
        raise ValueError(f"Expected 20 GSE303064 GEO samples; got {len(gsms)}.")
    out = []
    for gsm, title, tissue in zip(gsms, titles, tissues):
        m = re.match(r"^(MC\d+)([PR])", title)
        if not m:
            raise ValueError(f"Unexpected GSE303064 sample title '{title}'.")
        patient_id = m.group(1)
        tp = "primary" if m.group(2) == "P" else "relapse"
        out.append(
            {
                "gsm_accession": gsm,
                "sample_label": title,
                "patient_id": patient_id,
                "timepoint": tp,
                "tissue_origin": tissue.lower().replace(" ", "_"),
            }
        )
    return out


def _read_10x_h5_csr(h5_path: Path) -> tuple[sparse.csr_matrix, pd.Index, np.ndarray, np.ndarray]:
    with h5py.File(h5_path, "r") as f:
        grp = f["matrix"]
        data = grp["data"][:].astype(np.int32)
        indices = grp["indices"][:].astype(np.int32)
        indptr = grp["indptr"][:].astype(np.int64)
        shape = tuple(int(x) for x in grp["shape"][:])
        barcodes = np.array([b.decode("utf-8") for b in grp["barcodes"][:]])
        feats = grp["features"]
        gene_ids = np.array([g.decode("utf-8") for g in feats["id"][:]])
        gene_syms = np.array([g.decode("utf-8") for g in feats["name"][:]])
    # 10x HDF5 stores CSC (n_genes x n_cells); transpose cleanly to (n_cells x n_genes) CSR
    csc = sparse.csc_matrix((data, indices, indptr), shape=shape, dtype=np.int32)
    csr = csc.T.tocsr()
    return csr, pd.Index(barcodes, dtype=str), gene_ids, gene_syms


def reconstruct_gse303064_from_source(
    raw_dir: Path | str = Path("data/raw/GSE303064"),
    *,
    output_h5ad: Path | str | None = Path("data/processed/gse303064_mcl_scrna_reconstructed.h5ad"),
) -> ad.AnnData:
    """Reconstruct sparse scRNA-seq AnnData across all 20 MCL samples in GSE303064."""
    rdir = Path(raw_dir)
    tar_p = rdir / "GSE303064_RAW.tar"
    ser_p = rdir / "GSE303064_series_matrix.txt.gz"
    if not tar_p.exists() or not ser_p.exists():
        raise FileNotFoundError("Missing GSE303064_RAW.tar or series_matrix.")

    sample_meta = _parse_gse303064_series_matrix(ser_p)
    by_gsm = {row["gsm_accession"]: row for row in sample_meta}
    # Determine patients with both primary and relapse timepoints
    pts_tp = pd.DataFrame(sample_meta).groupby("patient_id")["timepoint"].apply(set).to_dict()
    paired_pts = {pt for pt, tps in pts_tp.items() if {"primary", "relapse"}.issubset(tps)}

    mats: list[sparse.csr_matrix] = []
    obs_frames: list[pd.DataFrame] = []
    ref_gene_ids: np.ndarray | None = None
    ref_gene_syms: np.ndarray | None = None

    with tarfile.open(tar_p, "r") as tf, tempfile.TemporaryDirectory() as tmpdir:
        members = sorted(tf.getnames())
        for mname in members:
            gsm = mname.split("_")[0]
            if gsm not in by_gsm:
                raise ValueError(f"Unrecognized GSM member '{mname}' in GSE303064_RAW.tar")
            smeta = by_gsm[gsm]
            extracted = Path(tmpdir) / Path(mname).name
            with tf.extractfile(mname) as src_f, extracted.open("wb") as dst_f:
                dst_f.write(src_f.read())
            csr, bcs, gids, gsyms = _read_10x_h5_csr(extracted)
            extracted.unlink()
            if ref_gene_ids is None:
                ref_gene_ids, ref_gene_syms = gids, gsyms
            elif not (np.array_equal(ref_gene_ids, gids) and np.array_equal(ref_gene_syms, gsyms)):
                raise ValueError(f"Feature ordering mismatch in GSE303064 sample {mname}.")
            mats.append(csr)
            cids = [f"{gsm}_{smeta['sample_label']}_{bc}" for bc in bcs]
            obs_frames.append(
                pd.DataFrame(
                    {
                        "cell_id": cids,
                        "gsm_accession": gsm,
                        "sample_label": smeta["sample_label"],
                        "donor_id": smeta["patient_id"],
                        "patient_id": smeta["patient_id"],
                        "timepoint": smeta["timepoint"],
                        "tissue_origin": smeta["tissue_origin"],
                        "has_paired_primary_relapse": smeta["patient_id"] in paired_pts,
                        "sorting_fraction": "unsorted_mcl_specimen",
                        "raw_data_access_tier": "processed_geo_10x_h5_fastq_controlled_snd",
                    },
                    index=pd.Index(cids, dtype=str),
                )
            )

    raw_all = sparse.vstack(mats, format="csr", dtype=np.int32)
    del mats
    gc.collect()
    obs_all = pd.concat(obs_frames, axis=0)
    # Build unique var_names (use symbol when unique, else symbol_EnsemblID) preserving exact target names
    sym_counts = pd.Series(ref_gene_syms).value_counts()
    unique_names = [
        f"{sym}_{gid}" if sym_counts[sym] > 1 else sym
        for sym, gid in zip(ref_gene_syms, ref_gene_ids)
    ]
    var_df = pd.DataFrame(
        {"ensembl_id": ref_gene_ids, "gene_symbol": ref_gene_syms},
        index=pd.Index(unique_names, dtype=str),
    )
    norm_x = _normalize_library_size_log1p(raw_all, target_sum=1e4)
    adata = ad.AnnData(X=norm_x, obs=obs_all, var=var_df)
    adata.layers["raw_counts"] = raw_all
    _attach_qc_obs_metrics(adata)
    attach_data_contract(
        adata,
        {
            "assay_type": "scrna_seq",
            "value_scale": "log1p_normalized",
            "normalization_method": "cp10k_log1p",
            "log_transform": "log1p",
            "genome_build": "GRCh38",
            "gene_identifier_type": "HGNC_gene_symbol",
            "raw_counts_available": True,
            "raw_counts_layer": "raw_counts",
            "source_accession": "GSE303064",
            "processing_version": PROCESSING_VERSION,
        },
    )
    validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)
    if output_h5ad is not None:
        _atomic_write_h5ad(adata, output_h5ad)
    return adata


def reconstruct_gse153697_from_source(
    raw_dir: Path | str = Path("data/raw/GSE153697"),
    *,
    output_h5ad: Path | str | None = Path("data/processed/gse153697_ball_post_cart_reconstructed.h5ad"),
) -> ad.AnnData:
    """Reconstruct sparse post-CAR-T B-ALL case study AnnData (n=1 patient, 4 sorted/hash groups)."""
    rdir = Path(raw_dir)
    tar_p = rdir / "GSE153697_RAW.tar"
    meta_p = rdir / "GSE153697_filtered_metadata_matrix.tsv.gz"
    if not tar_p.exists() or not meta_p.exists():
        raise FileNotFoundError("Missing GSE153697_RAW.tar or filtered_metadata_matrix.")

    meta = pd.read_csv(meta_p, sep="\t")
    meta["barcode_clean"] = meta["ID"].astype(str).str.strip()
    keep_set = set(meta["barcode_clean"])

    with tarfile.open(tar_p, "r") as tf:
        with gzip.open(tf.extractfile("GSM4649255_mRNA_barcodes.tsv.gz"), "rt", encoding="utf-8") as bf:
            raw_bcs = [line.strip().split("-")[0] for line in bf]
        with gzip.open(tf.extractfile("GSM4649255_mRNA_features.tsv.gz"), "rt", encoding="utf-8") as ff:
            feat_rows = [line.rstrip("\n\r").split("\t") for line in ff]
        with gzip.open(tf.extractfile("GSM4649255_mRNA_matrix.mtx.gz"), "rb") as mf:
            mtx = scipy_io.mmread(mf)  # genes x barcodes

    raw_csc = mtx.T.tocsc()  # barcodes x genes
    bc_to_idx = {bc: idx for idx, bc in enumerate(raw_bcs)}
    missing_bcs = keep_set - set(bc_to_idx)
    if missing_bcs:
        raise ValueError(f"GSE153697 metadata contains {len(missing_bcs)} barcodes missing from MTX.")
    order_indices = np.array([bc_to_idx[bc] for bc in meta["barcode_clean"]], dtype=np.int32)
    raw_sub = raw_csc.tocsr()[order_indices, :].astype(np.int32)

    gids = [r[0] for r in feat_rows]
    gsyms = [r[1] for r in feat_rows]
    sym_counts = pd.Series(gsyms).value_counts()
    unique_names = [f"{s}_{gid}" if sym_counts[s] > 1 else s for s, gid in zip(gsyms, gids)]
    var_df = pd.DataFrame({"ensembl_id": gids, "gene_symbol": gsyms}, index=pd.Index(unique_names, dtype=str))

    obs = pd.DataFrame(index=pd.Index(meta["barcode_clean"], dtype=str))
    obs["cell_id"] = meta["barcode_clean"].to_numpy()
    obs["donor_id"] = "GSE153697_Pt1"
    obs["hash_id"] = meta["hash.ID"].astype(str).to_numpy()
    obs["timepoint"] = [
        "T1_pre_cart" if h.startswith("T1-") else "T2_post_cart" for h in obs["hash_id"]
    ]
    obs["sorting_fraction"] = [
        "CD19pos" if "CD19pos" in h else "CD19neg" for h in obs["hash_id"]
    ]
    obs["seurat_clusters"] = meta["seurat_clusters"].astype(int).to_numpy()
    obs["case_study_n1_only"] = True

    norm_x = _normalize_library_size_log1p(raw_sub, target_sum=1e4)
    adata = ad.AnnData(X=norm_x, obs=obs, var=var_df)
    adata.layers["raw_counts"] = raw_sub
    _attach_qc_obs_metrics(adata)
    attach_data_contract(
        adata,
        {
            "assay_type": "scrna_seq",
            "value_scale": "log1p_normalized",
            "normalization_method": "cp10k_log1p",
            "log_transform": "log1p",
            "genome_build": "GRCh38",
            "gene_identifier_type": "HGNC_gene_symbol",
            "raw_counts_available": True,
            "raw_counts_layer": "raw_counts",
            "source_accession": "GSE153697",
            "processing_version": PROCESSING_VERSION,
        },
    )
    validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)
    if output_h5ad is not None:
        _atomic_write_h5ad(adata, output_h5ad)
    return adata


def reconstruct_gse132509_from_source(
    raw_dir: Path | str = Path("data/raw/GSE132509"),
    *,
    output_ball_h5ad: Path | str | None = Path("data/processed/gse132509_pediatric_ball_reconstructed.h5ad"),
    output_healthy_h5ad: Path | str | None = Path("data/processed/gse132509_healthy_pediatric_bm_reconstructed.h5ad"),
) -> dict[str, ad.AnnData]:
    """Reconstruct diagnosis B-ALL (excluding Pre-T ALL) and healthy PBMMC pediatric BM separately."""
    rdir = Path(raw_dir)
    tar_p = rdir / "GSE132509_RAW.tar"
    ann_p = rdir / "GSE132509_cell_annotations.tsv.gz"
    if not tar_p.exists() or not ann_p.exists():
        raise FileNotFoundError("Missing GSE132509_RAW.tar or cell_annotations.")

    ann = pd.read_csv(ann_p, sep="\t")
    ann["ident_key"] = ann["orig.ident"].astype(str)
    # Map orig.ident (ETV6.RUNX1.1) -> tar sample prefix (ETV6-RUNX1_1)
    ident_to_tar_prefix = {
        "ETV6.RUNX1.1": "GSM3872434_ETV6-RUNX1_1",
        "ETV6.RUNX1.2": "GSM3872435_ETV6-RUNX1_2",
        "ETV6.RUNX1.3": "GSM3872436_ETV6-RUNX1_3",
        "ETV6.RUNX1.4": "GSM3872437_ETV6-RUNX1_4",
        "HHD.1": "GSM3872438_HHD_1",
        "HHD.2": "GSM3872439_HHD_2",
        "PRE-T.1": "GSM3872440_PRE-T_1",
        "PRE-T.2": "GSM3872441_PRE-T_2",
        "PBMMC.1": "GSM3872442_PBMMC_1",
        "PBMMC.2": "GSM3872443_PBMMC_2",
        "PBMMC.3": "GSM3872444_PBMMC_3",
    }

    def _build_subset(sample_idents: list[str], cohort_role: str, accession_label: str) -> ad.AnnData:
        mats: list[sparse.csr_matrix] = []
        obs_frames: list[pd.DataFrame] = []
        ref_gids: list[str] | None = None
        ref_gsyms: list[str] | None = None
        with tarfile.open(tar_p, "r") as tf:
            for ident in sample_idents:
                pref = ident_to_tar_prefix[ident]
                s_ann = ann[ann["ident_key"] == ident].copy()
                # Barcode in cell_annotations is '<ident>_<16mer>'
                s_ann["barcode_16"] = s_ann["cell_id"].astype(str).str.replace(f"{ident}_", "", n=1, regex=False)
                with gzip.open(tf.extractfile(f"{pref}.barcodes.tsv.gz"), "rt", encoding="utf-8") as bf:
                    raw_bcs_exact = [l.strip() for l in bf]
                if set(s_ann["barcode_16"]).issubset(set(raw_bcs_exact)):
                    bc_to_i = {bc: idx for idx, bc in enumerate(raw_bcs_exact)}
                else:
                    raw_bcs_stripped = [b.split("-")[0] for b in raw_bcs_exact]
                    if len(set(raw_bcs_stripped)) != len(raw_bcs_stripped):
                        raise ValueError(f"Stripping barcode suffixes in {ident} created collisions.")
                    bc_to_i = {bc: idx for idx, bc in enumerate(raw_bcs_stripped)}
                with gzip.open(tf.extractfile(f"{pref}.genes.tsv.gz"), "rt", encoding="utf-8") as gf:
                    g_rows = [l.rstrip("\n\r").split("\t") for l in gf]
                gids = [r[0] for r in g_rows]
                gsyms = [r[1] for r in g_rows]
                if ref_gids is None:
                    ref_gids, ref_gsyms = gids, gsyms
                elif gids != ref_gids or gsyms != ref_gsyms:
                    raise ValueError(f"Feature ordering mismatch in GSE132509 sample {ident}")
                with gzip.open(tf.extractfile(f"{pref}.matrix.mtx.gz"), "rb") as mf:
                    mat = scipy_io.mmread(mf).T.tocsr()
                sel_idx = np.array([bc_to_i[b] for b in s_ann["barcode_16"]], dtype=np.int32)
                mats.append(mat[sel_idx, :].astype(np.int32))
                s_obs = pd.DataFrame(index=pd.Index(s_ann["cell_id"].astype(str), dtype=str))
                s_obs["cell_id"] = s_ann["cell_id"].astype(str).to_numpy()
                s_obs["donor_id"] = ident
                s_obs["gsm_accession"] = pref.split("_")[0]
                s_obs["published_celltype"] = s_ann["celltype"].astype(str).to_numpy()
                s_obs["cohort_role"] = cohort_role
                if ident.startswith("PBMMC"):
                    s_obs["subtype"] = "Healthy_Pediatric_PBMMC"
                    s_obs["diagnosis_only"] = False
                elif ident.startswith("ETV6"):
                    s_obs["subtype"] = "ETV6-RUNX1"
                    s_obs["diagnosis_only"] = True
                else:
                    s_obs["subtype"] = "HHD"
                    s_obs["diagnosis_only"] = True
                s_obs["tissue_origin"] = "bone_marrow_mononuclear_cells"
                s_obs["sorting_fraction"] = "unsorted_ficoll_mononuclear"
                s_obs["paired_relapse_validation_cohort"] = False
                obs_frames.append(s_obs)

        raw_all = sparse.vstack(mats, format="csr", dtype=np.int32)
        del mats
        gc.collect()
        obs_all = pd.concat(obs_frames, axis=0)
        sym_counts = pd.Series(ref_gsyms).value_counts()
        unique_names = [f"{s}_{gid}" if sym_counts[s] > 1 else s for s, gid in zip(ref_gsyms, ref_gids)]
        var_df = pd.DataFrame({"ensembl_id": ref_gids, "gene_symbol": ref_gsyms}, index=pd.Index(unique_names, dtype=str))
        norm_x = _normalize_library_size_log1p(raw_all, target_sum=1e4)
        adata = ad.AnnData(X=norm_x, obs=obs_all, var=var_df)
        adata.layers["raw_counts"] = raw_all
        _attach_qc_obs_metrics(adata)
        attach_data_contract(
            adata,
            {
                "assay_type": "scrna_seq",
                "value_scale": "log1p_normalized",
                "normalization_method": "cp10k_log1p",
                "log_transform": "log1p",
                "genome_build": "GRCh38",
                "gene_identifier_type": "HGNC_gene_symbol",
                "raw_counts_available": True,
                "raw_counts_layer": "raw_counts",
                "source_accession": accession_label,
                "processing_version": PROCESSING_VERSION,
            },
        )
        validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)
        return adata

    # Explicitly exclude PRE-T.1 and PRE-T.2 (5,686 Pre-T ALL cells)
    ball_idents = ["ETV6.RUNX1.1", "ETV6.RUNX1.2", "ETV6.RUNX1.3", "ETV6.RUNX1.4", "HHD.1", "HHD.2"]
    healthy_idents = ["PBMMC.1", "PBMMC.2", "PBMMC.3"]

    ball_adata = _build_subset(ball_idents, "pediatric_ball_diagnosis_only", "GSE132509")
    healthy_adata = _build_subset(healthy_idents, "healthy_pediatric_bm_reference", "GSE132509")
    if output_ball_h5ad is not None:
        _atomic_write_h5ad(ball_adata, output_ball_h5ad)
    if output_healthy_h5ad is not None:
        _atomic_write_h5ad(healthy_adata, output_healthy_h5ad)
    return {"ball_diagnosis": ball_adata, "healthy_pediatric_bm": healthy_adata}


def _read_quoted_semicolon_tab(path: Path) -> pd.DataFrame:
    with path.open("r", encoding="utf-8") as handle:
        rows = [l.strip().strip('"').split(";") for l in handle if l.strip()]
    return pd.DataFrame(rows[1:], columns=rows[0])


def reconstruct_roider2020_dlbcl_rln_from_source(
    raw_dir: Path | str = Path("data/raw/ROIDER_2020_HEIDATA"),
    *,
    output_h5ad: Path | str | None = Path("data/processed/roider2020_dlbcl_rln_reconstructed.h5ad"),
) -> ad.AnnData:
    """Reconstruct unsorted DLBCL (DLBCL1-3) + reactive LN (rLN1-3) B-cell AnnData from heiDATA VRJUNV."""
    rdir = Path(raw_dir)
    samples = ["DLBCL1", "DLBCL2", "DLBCL3", "rLN1", "rLN2", "rLN3"]
    ss_p = rdir / "sample_sheet.tab"
    b_ann_p = rdir / "AnnotationBcells.tab"
    t_ann_p = rdir / "Annotation_Tcells.tab"
    for p in [ss_p, b_ann_p, t_ann_p] + [rdir / f"{s}.zip" for s in samples]:
        if not p.exists():
            raise FileNotFoundError(f"Missing ROIDER heiDATA file: {p}")

    ss = pd.read_csv(ss_p, sep="\t").set_index("SampleName")
    ab = _read_quoted_semicolon_tab(b_ann_p)
    ab_map = {(r["Sample"], r["Barcode"]): r["Population"] for _, r in ab.iterrows()}
    at = _read_quoted_semicolon_tab(t_ann_p)
    at_set = {(r["Sample"], r["Barcode"]) for _, r in at.iterrows()}

    # Align Batch 1 (CellRanger 2.1.1, GRCh38-1.2) & Batch 2 (3.0.2, GRCh38-3.0) by Ensembl ID intersection
    sample_feature_rows: dict[str, list[list[str]]] = {}
    common_id_set: set[str] | None = None
    for s in samples:
        with zipfile.ZipFile(rdir / f"{s}.zip") as zf:
            names = set(zf.namelist())
            feat_member = f"{s}/features.tsv" if f"{s}/features.tsv" in names else f"{s}/genes.tsv"
            with zf.open(feat_member) as ff:
                f_rows = [l.decode("utf-8").rstrip("\n\r").split("\t") for l in ff]
        sample_feature_rows[s] = f_rows
        s_ids = {r[0] for r in f_rows}
        common_id_set = s_ids if common_id_set is None else (common_id_set & s_ids)

    ref_rows = [r for r in sample_feature_rows[samples[0]] if r[0] in (common_id_set or set())]
    ref_gids = [r[0] for r in ref_rows]
    ref_gsyms = [r[1] for r in ref_rows]

    mats: list[sparse.csr_matrix] = []
    obs_frames: list[pd.DataFrame] = []

    for s in samples:
        f_rows = sample_feature_rows[s]
        gid_to_col = {r[0]: idx for idx, r in enumerate(f_rows)}
        gene_col_idx = np.array([gid_to_col[gid] for gid in ref_gids], dtype=np.int32)
        with zipfile.ZipFile(rdir / f"{s}.zip") as zf:
            with zf.open(f"{s}/barcodes.tsv") as bf:
                bcs = [l.decode("utf-8").strip().split("-")[0] for l in bf]
            with zf.open(f"{s}/matrix.mtx") as mf:
                mat = scipy_io.mmread(mf).T.tocsc()[:, gene_col_idx].tocsr()

        # Keep annotated B-cell / TME cells from AnnotationBcells + Annotation_Tcells (or B-cell pops)
        keep_idx = []
        pops = []
        for idx, bc in enumerate(bcs):
            key = (s, bc)
            if key in ab_map:
                keep_idx.append(idx)
                pops.append(ab_map[key])
            elif key in at_set:
                keep_idx.append(idx)
                pops.append("Tcell")
        keep_arr = np.array(keep_idx, dtype=np.int32)
        mats.append(mat[keep_arr, :].astype(np.int32))
        cids = [f"{s}_{bcs[i]}" for i in keep_idx]
        disease_grp = "DLBCL" if s.startswith("DLBCL") else "reactive_lymph_node"
        obs_frames.append(
            pd.DataFrame(
                {
                    "cell_id": cids,
                    "donor_id": s,
                    "condition": disease_grp,
                    "published_population": pops,
                    "tissue_origin": "lymph_node",
                    "sorting_fraction": "unsorted_lymph_node",
                    "batch": str(ss.loc[s, "Batch"]),
                    "cellranger_version": str(ss.loc[s, "CellrangerVersion"]),
                },
                index=pd.Index(cids, dtype=str),
            )
        )

    raw_all = sparse.vstack(mats, format="csr", dtype=np.int32)
    del mats
    gc.collect()
    obs_all = pd.concat(obs_frames, axis=0)
    sym_counts = pd.Series(ref_gsyms).value_counts()
    unique_names = [f"{sym}_{gid}" if sym_counts[sym] > 1 else sym for sym, gid in zip(ref_gsyms, ref_gids)]
    var_df = pd.DataFrame({"ensembl_id": ref_gids, "gene_symbol": ref_gsyms}, index=pd.Index(unique_names, dtype=str))
    norm_x = _normalize_library_size_log1p(raw_all, target_sum=1e4)
    adata = ad.AnnData(X=norm_x, obs=obs_all, var=var_df)
    adata.layers["raw_counts"] = raw_all
    _attach_qc_obs_metrics(adata)
    attach_data_contract(
        adata,
        {
            "assay_type": "scrna_seq",
            "value_scale": "log1p_normalized",
            "normalization_method": "cp10k_log1p",
            "log_transform": "log1p",
            "genome_build": "GRCh38",
            "gene_identifier_type": "HGNC_gene_symbol",
            "raw_counts_available": True,
            "raw_counts_layer": "raw_counts",
            "source_accession": "ROIDER_2020_HEIDATA_VRJUNV",
            "processing_version": PROCESSING_VERSION,
        },
    )
    validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)
    if output_h5ad is not None:
        _atomic_write_h5ad(adata, output_h5ad)
    return adata
