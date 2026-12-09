"""Deterministic offline synthetic tests for the GSE182434 sparse GEO adapter."""

import gzip
import tempfile
import unittest
from pathlib import Path
import sys

import numpy as np
from scipy import sparse

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.preprocessing import reconstruct_gse182434_from_geo  # noqa: E402
from src.qc.data_contract import validate_data_contract  # noqa: E402


def _write_gz(path: Path, text: str) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as f:
        f.write(text)


def _build_synthetic_gse182434_dir(
    root: Path,
    *,
    bad_row_mode: str | None = None,
) -> Path:
    raw_dir = root / "GSE182434"
    raw_dir.mkdir(parents=True, exist_ok=True)

    # 5 cells across DLBCL Tumor B (2), DLBCL TME (1), FL (1), Tonsil (1)
    ann_rows = [
        "ID\tPatient\tSample\tCellType\tTumorNormal\tCOO\tTissue",
        "C1_DLBCL002B\tDLBCL002\tDLBCL002B\tB cells\tTumor\tABC\tDLBCL",
        "C2_DLBCL002NB\tDLBCL002\tDLBCL002NB\tB cells\tTumor\tABC\tDLBCL",
        "C3_DLBCL007NB\tDLBCL007\tDLBCL007NB\tT cells CD8\tTumor\tGCB\tDLBCL",
        "C4_FL1B\tFL1\tFL1B\tB cells\tTumor\t\tFL",
        "C5_T2B\tT2\tT2B\tB cells\tNormal\t\tTonsil",
    ]
    _write_gz(raw_dir / "GSE182434_cell_annotation.txt.gz", "\n".join(ann_rows) + "\n")

    # Series matrix 1 (GPL20301): DLBCL007, FL1, T2
    sm1 = [
        '!Sample_title\t"CD19-/CD20- non-B cells 2, scRNA-seq"\t"CD19+/CD20+ B cells 5, scRNA-seq"\t"CD19+/CD20+ B cells 8, scRNA-seq"',
        '!Sample_geo_accession\t"GSM5529212"\t"GSM5529217"\t"GSM5529223"',
        '!Sample_platform_id\t"GPL20301"\t"GPL20301"\t"GPL20301"',
        '!Sample_characteristics_ch1\t"patient: DLBCL007"\t"patient: FL1"\t"patient: T2"',
        '!Sample_characteristics_ch1\t"tissue: DLBCL"\t"tissue: FL"\t"tissue: Tonsil"',
        '!Sample_characteristics_ch1\t"cell type: non-B cells"\t"cell type: B cells"\t"cell type: B cells"',
        '!Sample_characteristics_ch1\t"diagnosis: GCB DLBCL"\t"diagnosis: FL"\t"diagnosis: Normal"',
        '!Sample_characteristics_ch1\t"coo: GCB"\t"coo: NA"\t"coo: NA"',
        '!Sample_characteristics_ch1\t"Sex: F"\t"Sex: M"\t"Sex: F"',
        '!Sample_characteristics_ch1\t"age: 42"\t"age: 60"\t"age: 25"',
    ]
    _write_gz(raw_dir / "GSE182434-GPL20301_series_matrix.txt.gz", "\n".join(sm1) + "\n")

    # Series matrix 2 (GPL24676): DLBCL002 B & NB
    sm2 = [
        '!Sample_title\t"CD19+/CD20+ B cells 1, scRNA-seq"\t"CD19-/CD20- non-B cells 1, scRNA-seq"',
        '!Sample_geo_accession\t"GSM5529209"\t"GSM5529210"',
        '!Sample_platform_id\t"GPL24676"\t"GPL24676"',
        '!Sample_characteristics_ch1\t"patient: DLBCL002"\t"patient: DLBCL002"',
        '!Sample_characteristics_ch1\t"tissue: DLBCL"\t"tissue: DLBCL"',
        '!Sample_characteristics_ch1\t"cell type: B cells"\t"cell type: non-B cells"',
        '!Sample_characteristics_ch1\t"diagnosis: ABC DLBCL"\t"diagnosis: ABC DLBCL"',
        '!Sample_characteristics_ch1\t"coo: ABC"\t"coo: ABC"',
        '!Sample_characteristics_ch1\t"Sex: F"\t"Sex: F"',
        '!Sample_characteristics_ch1\t"age: 58"\t"age: 58"',
    ]
    _write_gz(raw_dir / "GSE182434-GPL24676_series_matrix.txt.gz", "\n".join(sm2) + "\n")

    # Matrix (features x cells), intentionally permuted cell order vs annotation to test column mapping!
    mtx_lines = [
        "Gene\tC2_DLBCL002NB\tC1_DLBCL002B\tC3_DLBCL007NB\tC4_FL1B\tC5_T2B",
        "CD19\t4\t10\t0\t8\t6",
        "MS4A1\t5\t20\t0\t12\t9",
        "CD22\t2\t7\t1\t3\t4",
        "MT-CO1\t1\t3\t2\t1\t1",
    ]
    if bad_row_mode == "negative":
        mtx_lines.append("CD19_BAD\t0\t-1\t0\t0\t0")
    elif bad_row_mode == "non_int":
        mtx_lines.append("CD19_BAD\t0\t1.5\t0\t0\t0")
    elif bad_row_mode == "short_row":
        mtx_lines.append("CD19_BAD\t0\t1\t0")
    elif bad_row_mode == "dup_feature":
        mtx_lines.append("CD19\t1\t2\t3\t4\t5")

    _write_gz(raw_dir / "GSE182434_raw_count_matrix.txt.gz", "\n".join(mtx_lines) + "\n")
    return raw_dir


class TestGSE182434SparseAdapter(unittest.TestCase):
    """Offline deterministic tests for sparse GSE182434 reconstruction."""

    def test_reconstruct_full_and_subset_chunked_sparse_provenance_and_contract(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw_dir = _build_synthetic_gse182434_dir(root)
            out_full = root / "full.h5ad"
            out_sub = root / "subset.h5ad"

            full_ad, sub_ad = reconstruct_gse182434_from_geo(
                raw_dir,
                output_full_h5ad=out_full,
                output_subset_h5ad=out_sub,
                chunksize=2,
            )

            self.assertTrue(out_full.exists())
            self.assertTrue(out_sub.exists())
            self.assertEqual(full_ad.shape, (5, 4))
            self.assertEqual(sub_ad.shape, (2, 4))
            self.assertTrue(sparse.issparse(full_ad.layers["raw_counts"]))
            self.assertTrue(sparse.issparse(full_ad.X))
            self.assertTrue(sparse.issparse(sub_ad.layers["raw_counts"]))

            # Annotation order preserved despite permuted matrix header
            self.assertEqual(
                full_ad.obs_names.tolist(),
                ["C1_DLBCL002B", "C2_DLBCL002NB", "C3_DLBCL007NB", "C4_FL1B", "C5_T2B"],
            )
            self.assertEqual(sub_ad.obs_names.tolist(), ["C1_DLBCL002B", "C2_DLBCL002NB"])

            # Exact integer counts & orientation
            expected_full = np.array(
                [
                    [10, 20, 7, 3],
                    [4, 5, 2, 1],
                    [0, 0, 1, 2],
                    [8, 12, 3, 1],
                    [6, 9, 4, 1],
                ],
                dtype=np.int32,
            )
            np.testing.assert_array_equal(full_ad.layers["raw_counts"].toarray(), expected_full)
            np.testing.assert_array_equal(sub_ad.layers["raw_counts"].toarray(), expected_full[:2])

            # Population, GSM, and sorting preservation
            self.assertEqual(full_ad.obs.loc["C1_DLBCL002B", "gsm_accession"], "GSM5529209")
            self.assertEqual(full_ad.obs.loc["C1_DLBCL002B", "geo_platform"], "GPL24676")
            self.assertEqual(full_ad.obs.loc["C1_DLBCL002B", "sorting_fraction"], "CD19+CD20+")
            self.assertEqual(full_ad.obs.loc["C2_DLBCL002NB", "sorting_fraction"], "CD19-CD20-")
            self.assertEqual(full_ad.obs.loc["C4_FL1B", "published_tissue"], "FL")
            self.assertEqual(full_ad.obs.loc["C5_T2B", "published_tissue"], "Tonsil")

            prov = full_ad.uns["source_provenance"]
            self.assertEqual(prov["population_counts"]["DLBCL_Tumor_B_cells"], 2)
            self.assertEqual(prov["population_counts"]["FL"], 1)
            self.assertEqual(prov["population_counts"]["DLBCL_non_B_TME"], 1)
            self.assertEqual(prov["population_counts"]["Tonsil_Normal"], 1)
            self.assertEqual(len(prov["source_file_sha256"]), 4)

            validate_data_contract(full_ad, expected_assay_type="scrna_seq", require_raw_counts=True)
            validate_data_contract(sub_ad, expected_assay_type="scrna_seq", require_raw_counts=True)

    def test_rejects_malformed_rows_negative_nonint_and_duplicate_features(self):
        for mode in ("negative", "non_int", "short_row", "dup_feature"):
            with tempfile.TemporaryDirectory() as tmp:
                raw_dir = _build_synthetic_gse182434_dir(Path(tmp), bad_row_mode=mode)
                with self.assertRaises(ValueError, msg=f"Failed to reject mode={mode}"):
                    reconstruct_gse182434_from_geo(raw_dir, chunksize=2)

    def test_output_safety_refuses_overwrite_and_protected_legacy_names(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw_dir = _build_synthetic_gse182434_dir(root)
            with self.assertRaises(ValueError):
                reconstruct_gse182434_from_geo(raw_dir, output_full_h5ad=root / "gse182434_lbcl.h5ad")
            with self.assertRaises(ValueError):
                reconstruct_gse182434_from_geo(
                    raw_dir, output_subset_h5ad=root / "gse182434_lbcl_malignant_bcells.h5ad"
                )

            existing = root / "already_exists.h5ad"
            existing.write_bytes(b"protected")
            with self.assertRaises(FileExistsError):
                reconstruct_gse182434_from_geo(raw_dir, output_full_h5ad=existing)
