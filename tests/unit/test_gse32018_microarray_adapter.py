"""Deterministic offline synthetic tests for the GSE32018 GEO/GPL microarray adapter."""

import gzip
import tempfile
import unittest
from pathlib import Path
import sys

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.preprocessing import reconstruct_gse32018_from_geo  # noqa: E402
from src.qc.data_contract import validate_data_contract  # noqa: E402


def _write_gz(path: Path, text: str) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as f:
        f.write(text)


def _build_synthetic_gse32018_dir(
    root: Path,
    *,
    bad_mode: str | None = None,
) -> Path:
    raw_dir = root / "GSE32018"
    raw_dir.mkdir(parents=True, exist_ok=True)

    # GPL6480: CD19 (1), MS4A1 (1), CD22 (3 probes), 1 unmapped '---', 1 ambiguous '///'
    gpl_lines = [
        "!platform_table_begin",
        "ID\tGene symbol\tGene ID",
        "P_CD19\tCD19\t930",
        "P_MS4A1\tMS4A1\t931",
        "P_CD22_1\tCD22\t933",
        "P_CD22_2\tCD22\t933",
        "P_CD22_3\tCD22\t933",
        "P_UNMAP\t---\t",
        "P_MULTI\tCD19 /// CD22\t930 /// 933",
        "!platform_table_end",
    ]
    _write_gz(raw_dir / "GPL6480.annot.gz", "\n".join(gpl_lines) + "\n")

    # 4 GEO samples (3 selected: MCL, LN, Tonsil; 1 excluded: FL)
    sm_lines = [
        '!Sample_title\t"Mantle Cell Lymphoma (MCL_1)"\t"Lymph-node (LN_1)"\t"Reactive Tonsils (T_1)"\t"Follicular Lymphoma (FL_1)"',
        '!Sample_geo_accession\t"GSM1"\t"GSM2"\t"GSM3"\t"GSM4"',
        '!Sample_platform_id\t"GPL6480"\t"GPL6480"\t"GPL6480"\t"GPL6480"',
        '!Sample_characteristics_ch1\t"tissue: freshly frozen lymph nodes"\t"tissue: freshly frozen lymph nodes"\t"tissue: freshly frozen lymph nodes"\t"tissue: freshly frozen lymph nodes"',
        '!Sample_data_processing\t"Agilent LOWESS"\t"Agilent LOWESS"\t"Agilent LOWESS"\t"Agilent LOWESS"',
        "!series_matrix_table_begin",
        "ID_REF\tGSM1\tGSM2\tGSM3\tGSM4",
        "P_CD19\t3.5\t4.0\t4.5\t1.0",
        "P_MS4A1\t6.0\t5.5\t6.5\t2.0",
        # CD22 probes: [1.0, 2.0, 9.0] -> median=2.0, mean=4.0 (tests median != mean!)
        "P_CD22_1\t1.0\t2.0\t3.0\t0.0",
        "P_CD22_2\t2.0\t4.0\t5.0\t0.0",
        "P_CD22_3\t9.0\t6.0\t7.0\t0.0",
        "P_UNMAP\t0.5\t0.5\t0.5\t0.5",
        ("P_MULTI\t1.0\tNaN\t1.0\t1.0" if bad_mode == "nan" else "P_MULTI\t1.0\t1.0\t1.0\t1.0"),
    ]
    if bad_mode == "dup_probe":
        sm_lines.append("P_CD19\t1.0\t1.0\t1.0\t1.0")
    sm_lines.append("!series_matrix_table_end")
    _write_gz(raw_dir / "GSE32018_series_matrix.txt.gz", "\n".join(sm_lines) + "\n")
    return raw_dir


class TestGSE32018MicroarrayAdapter(unittest.TestCase):
    """Offline deterministic tests for GSE32018 GEO/GPL reconstruction."""

    def test_reconstruct_median_tissue_audit_and_contract(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw_dir = _build_synthetic_gse32018_dir(root)
            out_path = root / "gse32018_recon.h5ad"
            adata = reconstruct_gse32018_from_geo(
                raw_dir,
                ["GSM1", "GSM2", "GSM3"],
                output_h5ad=out_path,
            )

            self.assertTrue(out_path.exists())
            self.assertEqual(adata.shape, (3, 3))
            self.assertEqual(adata.var_names.tolist(), ["CD19", "CD22", "MS4A1"])
            self.assertNotIn("raw_counts", adata.layers)

            # Median of CD22 [1.0, 2.0, 9.0] = 2.0 (mean would be 4.0)
            self.assertAlmostEqual(float(adata["GSM1", "CD22"].X[0, 0]), 2.0, places=5)
            self.assertNotAlmostEqual(float(adata["GSM1", "CD22"].X[0, 0]), 4.0, places=2)
            self.assertAlmostEqual(float(adata["GSM1", "CD19"].X[0, 0]), 3.5, places=5)

            # Tissue metadata separation
            self.assertTrue((adata.obs["tissue_char"] == "tissue: freshly frozen lymph nodes").all())
            self.assertEqual(adata.obs.loc["GSM1", "tissue_origin"], "lymph_node")
            self.assertEqual(adata.obs.loc["GSM2", "tissue_origin"], "lymph_node")
            self.assertEqual(adata.obs.loc["GSM3", "tissue_origin"], "tonsil")
            self.assertEqual(adata.obs.loc["GSM3", "subtype"], "reactive_tonsil")

            # Probe mapping audit
            audit = adata.uns["probe_mapping_audit"]
            self.assertEqual(audit["total_probes_in_matrix"], 7)
            self.assertEqual(audit["unmapped_empty_or_dash_excluded"], 1)
            self.assertEqual(audit["ambiguous_multi_gene_excluded"], 1)
            self.assertEqual(audit["unambiguous_probes_retained"], 5)
            self.assertEqual(audit["aggregation_policy"], "median")
            self.assertEqual(len(audit["excluded_probes_table"]), 2)
            cd22_row = audit["gene_to_probes_table"].set_index("gene_symbol").loc["CD22"]
            self.assertEqual(int(cd22_row["probe_count"]), 3)

            contract = validate_data_contract(
                adata,
                expected_assay_type="bulk_microarray",
                allowed_value_scales=("log2_ratio_normalized",),
            )
            self.assertFalse(contract["raw_counts_available"])
            self.assertIsNone(contract["raw_counts_layer"])

    def test_rejects_nan_and_duplicate_probes(self):
        for mode in ("nan", "dup_probe"):
            with tempfile.TemporaryDirectory() as tmp:
                raw_dir = _build_synthetic_gse32018_dir(Path(tmp), bad_mode=mode)
                with self.assertRaises(ValueError, msg=f"Failed to reject mode={mode}"):
                    reconstruct_gse32018_from_geo(raw_dir, ["GSM1", "GSM2", "GSM3"])

    def test_output_safety_refuses_overwrite_and_protected_legacy(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw_dir = _build_synthetic_gse32018_dir(root)
            with self.assertRaises(ValueError):
                reconstruct_gse32018_from_geo(
                    raw_dir, ["GSM1"], output_h5ad=root / "gse32018_mcl_bulk.h5ad"
                )
            existing = root / "already_exists.h5ad"
            existing.write_bytes(b"protected")
            with self.assertRaises(FileExistsError):
                reconstruct_gse32018_from_geo(raw_dir, ["GSM1"], output_h5ad=existing)
