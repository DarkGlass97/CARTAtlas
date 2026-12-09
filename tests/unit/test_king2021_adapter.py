"""Deterministic offline synthetic tests for the King 2021 tonsil reference adapter."""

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

from src.preprocessing import reconstruct_king2021_from_source  # noqa: E402
from src.qc.data_contract import validate_data_contract  # noqa: E402


def _build_synthetic_king_h5ad(
    path: Path,
    *,
    bad_sorting: bool = False,
    missing_donor: bool = False,
    non_int_raw: bool = False,
) -> None:
    obs = pd.DataFrame(
        {
            "donor_id": ["BCP2", "BCP3", "BCP3", "BCP3"],
            "Sample": [
                "BCP2_Total",
                "BCP3_Total",
                "BCP3_BAD" if bad_sorting else "BCP3_MBC",
                "BCP3_MBC",
            ],
            "author_cell_type": ["Naive", "preGC", "MBC", "prePB"],
            "development_stage": [
                "6-year-old stage",
                "6-year-old stage",
                "6-year-old stage",
                "6-year-old stage",
            ],
        },
        index=["k1", "k2", "k3", "k4"],
    )
    if missing_donor:
        obs.loc["k2", "donor_id"] = ""

    raw_var = pd.DataFrame(
        {"feature_name": ["CD19", "MS4A1", "CD22"]},
        index=["ENSG00000177455", "ENSG00000156738", "ENSG00000012124"],
    )
    var = raw_var.copy()
    var["feature_is_filtered"] = False

    raw_counts = np.array(
        [
            [8, 12, 5],
            [4, 20, 9],
            [10, 30, 15],
            [2, 1, 7],
        ],
        dtype=np.float32,
    )
    if non_int_raw:
        raw_counts[1, 1] = 20.25
    norm_x = np.log1p(raw_counts).astype(np.float32)

    adata = ad.AnnData(X=sparse.csr_matrix(norm_x), obs=obs, var=var)
    adata.raw = ad.AnnData(X=sparse.csr_matrix(raw_counts), obs=obs, var=raw_var)
    adata.write_h5ad(path)


class TestKing2021Adapter(unittest.TestCase):
    """Offline deterministic tests for King 2021 sparse reference reconstruction."""

    def test_reconstruct_raw_counts_sorting_fractions_and_contract(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            src_path = root / "src_king.h5ad"
            out_path = root / "king_recon.h5ad"
            _build_synthetic_king_h5ad(src_path)

            adata = reconstruct_king2021_from_source(src_path, output_h5ad=out_path)
            self.assertTrue(out_path.exists())
            self.assertEqual(adata.shape, (4, 3))
            self.assertTrue(sparse.issparse(adata.layers["raw_counts"]))
            self.assertTrue(sparse.issparse(adata.X))
            self.assertTrue(np.issubdtype(adata.layers["raw_counts"].dtype, np.integer))
            self.assertNotIn("adt_contract", adata.uns)

            # Sorting fractions & original metadata preserved
            self.assertEqual(adata.obs.loc["k1", "sorting_fraction"], "Total")
            self.assertEqual(adata.obs.loc["k1", "source_sorting_label"], "*_Total")
            self.assertEqual(adata.obs.loc["k3", "sorting_fraction"], "MBC_enriched")
            self.assertEqual(adata.obs.loc["k3", "source_sorting_label"], "*_MBC")
            self.assertEqual(adata.obs.loc["k2", "bcell_stage"], "Pre-GC")
            self.assertEqual(adata.obs.loc["k4", "bcell_stage"], "Pre-PB")

            # Donor-by-fraction aggregation
            prov = adata.uns["source_provenance"]
            self.assertEqual(prov["sorting_fraction_counts"], {"Total": 2, "MBC_enriched": 2})
            ds = prov["donor_sorting_summary"].set_index("donor_id")
            self.assertFalse(bool(ds.loc["BCP2", "both_fractions_present"]))
            self.assertTrue(bool(ds.loc["BCP3", "both_fractions_present"]))
            self.assertEqual(int(ds.loc["BCP3", "total_fraction_cells"]), 1)
            self.assertEqual(int(ds.loc["BCP3", "mbc_fraction_cells"]), 2)

            contract = validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)
            self.assertEqual(contract["source_accession"], "KING_2021_TONSIL_ATLAS")
            self.assertEqual(contract["raw_counts_layer"], "raw_counts")

    def test_rejects_bad_sorting_missing_donor_and_nonint_raw(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name, kwargs in [
                ("bad_sort.h5ad", {"bad_sorting": True}),
                ("no_donor.h5ad", {"missing_donor": True}),
                ("nonint.h5ad", {"non_int_raw": True}),
            ]:
                p = root / name
                _build_synthetic_king_h5ad(p, **kwargs)
                with self.assertRaises(ValueError, msg=f"Failed to reject {name}"):
                    reconstruct_king2021_from_source(p)

    def test_output_safety_refuses_overwrite_and_protected_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            src_path = root / "src_king.h5ad"
            _build_synthetic_king_h5ad(src_path)
            with self.assertRaises(ValueError):
                reconstruct_king2021_from_source(
                    src_path, output_h5ad=root / "king2021_tonsil_bcells.h5ad"
                )
            existing = root / "already_exists.h5ad"
            existing.write_bytes(b"protected")
            with self.assertRaises(FileExistsError):
                reconstruct_king2021_from_source(src_path, output_h5ad=existing)
