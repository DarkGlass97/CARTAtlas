"""Deterministic offline synthetic tests for the Jardine 2021 RNA + ADT adapter."""

import tempfile
import unittest
from pathlib import Path
import sys

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.preprocessing import reconstruct_jardine2021_from_source  # noqa: E402
from src.qc.data_contract import validate_data_contract  # noqa: E402


def _build_synthetic_jardine_h5ad(
    path: Path,
    *,
    dup_ab: bool = False,
    missing_ab_rows: bool = False,
    non_int_raw: bool = False,
) -> None:
    # 5 cells: pre pro B, pro B, pre B, naive B, and non-B monocyte
    obs = pd.DataFrame(
        {
            "cell.labels": [
                "pre pro B progenitor",
                "pro B progenitor",
                "pre B progenitor",
                "naive B cell",
                "CD14 monocyte",
            ],
            "donor_id": ["pooled"] * 5,
            "lanes": ["L1"] * 5,
            "development_stage": ["fifth LMP month stage"] * 5,
        },
        index=["c1", "c2", "c3", "c4", "c5"],
    )
    var = pd.DataFrame(
        {"gene_symbols": ["CD19", "MS4A1", "CD22"]},
        index=["ENSG1", "ENSG2", "ENSG3"],
    )
    raw_counts = np.array(
        [
            [5, 0, 1],
            [10, 2, 3],
            [20, 8, 6],
            [15, 25, 12],
            [0, 0, 0],
        ],
        dtype=np.float32,
    )
    if non_int_raw:
        raw_counts[0, 0] = 5.5
    norm_x = np.log1p(raw_counts).astype(np.float32)

    adata = ad.AnnData(X=sparse.csr_matrix(norm_x), obs=obs, var=var)
    raw_ad = ad.AnnData(X=sparse.csr_matrix(raw_counts), obs=obs, var=var)
    adata.raw = raw_ad

    # 4 ADT channels in non-hardcoded order: IgG1, CD22, CD19, CD20
    n_adt_rows = 4 if missing_ab_rows else 5
    ab_names = ["IgG1", "CD22", "CD19", "CD19" if dup_ab else "CD20"]
    ab_raw = np.array(
        [
            [1, 10, 20, 2],
            [2, 15, 35, 5],
            [1, 30, 60, 12],
            [3, 45, 80, 90],
            [2, 0, 1, 0],
        ][:n_adt_rows],
        dtype=np.float32,
    )
    ab_norm = (ab_raw * 0.5 - 0.25).astype(np.float32)
    ab_feats = pd.DataFrame(
        {"bg_mean": [0.1, 5.1, 6.3, -0.1], "protein": ab_names},
        index=ab_names if not dup_ab else ["IgG1", "CD22", "CD19", "CD19_dup"],
    )
    adata.uns["antibody_raw.X"] = ab_raw
    adata.uns["antibody.X"] = ab_norm
    adata.uns["antibody_features"] = ab_feats
    adata.write_h5ad(path)


class TestJardine2021Adapter(unittest.TestCase):
    """Offline deterministic tests for Jardine 2021 RNA + ADT reconstruction."""

    def test_reconstruct_full_and_blineage_rna_adt_alignment_and_stages(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            src_path = root / "src_jardine.h5ad"
            out_full = root / "full.h5ad"
            out_sub = root / "blineage.h5ad"
            _build_synthetic_jardine_h5ad(src_path)

            full_ad, sub_ad = reconstruct_jardine2021_from_source(
                src_path,
                output_full_h5ad=out_full,
                output_blineage_h5ad=out_sub,
            )

            self.assertTrue(out_full.exists())
            self.assertTrue(out_sub.exists())
            self.assertEqual(full_ad.shape, (5, 3))
            self.assertEqual(sub_ad.shape, (4, 3))
            self.assertEqual(sub_ad.obs_names.tolist(), ["c1", "c2", "c3", "c4"])

            # Preserve pre B progenitor and pre pro B progenitor
            self.assertEqual(sub_ad.obs.loc["c1", "published_stage_label"], "pre pro B progenitor")
            self.assertEqual(sub_ad.obs.loc["c1", "bcell_stage"], "Pre-Pro-B")
            self.assertEqual(sub_ad.obs.loc["c3", "published_stage_label"], "pre B progenitor")
            self.assertEqual(sub_ad.obs.loc["c3", "bcell_stage"], "Pre-B (unsplit)")
            self.assertEqual(full_ad.obs.loc["c5", "bcell_stage"], "non_b_lineage_other")

            # Raw RNA UMI counts preserved in layers["raw_counts"]
            self.assertTrue(np.issubdtype(full_ad.layers["raw_counts"].dtype, np.integer))
            np.testing.assert_array_equal(
                sub_ad.layers["raw_counts"].toarray(),
                full_ad.layers["raw_counts"][:4].toarray(),
            )

            # ADT: strictly 3 target channels mapped by metadata (not hardcoded order!)
            self.assertEqual(full_ad.obsm["adt_raw_counts"].columns.tolist(), ["CD19", "CD20", "CD22"])
            self.assertEqual(full_ad.obsm["adt"].columns.tolist(), ["CD19", "CD20", "CD22"])
            self.assertEqual(sub_ad.obsm["adt_raw_counts"].shape, (4, 3))
            self.assertEqual(sub_ad.obsm["adt"].shape, (4, 3))
            self.assertEqual(sub_ad.obsm["adt_raw_counts"].index.tolist(), ["c1", "c2", "c3", "c4"])
            self.assertEqual(int(sub_ad.obsm["adt_raw_counts"].loc["c3", "CD19"]), 60)
            self.assertEqual(int(sub_ad.obsm["adt_raw_counts"].loc["c3", "CD20"]), 12)
            self.assertEqual(int(sub_ad.obsm["adt_raw_counts"].loc["c3", "CD22"]), 30)

            # Slicing full_ad automatically slices obsm ADT 1-to-1
            sliced = full_ad[["c2", "c4"]].copy()
            self.assertEqual(sliced.obsm["adt_raw_counts"].index.tolist(), ["c2", "c4"])
            self.assertEqual(int(sliced.obsm["adt_raw_counts"].loc["c4", "CD20"]), 90)

            # Contracts & provenance
            validate_data_contract(full_ad, expected_assay_type="scrna_seq", require_raw_counts=True)
            validate_data_contract(sub_ad, expected_assay_type="scrna_seq", require_raw_counts=True)
            self.assertEqual(full_ad.uns["adt_contract"]["source_channels_total"], 4)
            self.assertEqual(
                full_ad.uns["adt_contract"]["channel_mapping"]["CD19"]["source_channel_index"], 2
            )

    def test_rejects_duplicate_ab_missing_adt_rows_and_nonint_raw(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name, kwargs in [
                ("dup.h5ad", {"dup_ab": True}),
                ("rows.h5ad", {"missing_ab_rows": True}),
                ("nonint.h5ad", {"non_int_raw": True}),
            ]:
                p = root / name
                _build_synthetic_jardine_h5ad(p, **kwargs)
                with self.assertRaises(ValueError, msg=f"Failed to reject {name}"):
                    reconstruct_jardine2021_from_source(p)

    def test_output_safety_refuses_overwrite_and_protected_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            src_path = root / "src_jardine.h5ad"
            _build_synthetic_jardine_h5ad(src_path)
            with self.assertRaises(ValueError):
                reconstruct_jardine2021_from_source(
                    src_path, output_full_h5ad=root / "jardine2021_fetal_bm_citeseq.h5ad"
                )
            existing = root / "already_exists.h5ad"
            existing.write_bytes(b"protected")
            with self.assertRaises(FileExistsError):
                reconstruct_jardine2021_from_source(src_path, output_full_h5ad=existing)
