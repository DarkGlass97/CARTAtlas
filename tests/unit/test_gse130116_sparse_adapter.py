"""Deterministic offline synthetic tests for the GSE130116 sparse GEO adapter."""

import gzip
import io
import tarfile
import tempfile
import unittest
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import sparse

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.preprocessing import reconstruct_gse130116_from_geo  # noqa: E402
from src.qc.data_contract import validate_data_contract  # noqa: E402


def _write_gz_text(path: Path, text: str) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as f:
        f.write(text)


def _add_mtx_gz_to_tar(
    tf: tarfile.TarFile,
    member_name: str,
    n_features: int,
    n_barcodes: int,
    entries: list[tuple[int, int, int]],
) -> None:
    lines = [
        "%%MatrixMarket matrix coordinate integer general",
        "%",
        f"{n_features} {n_barcodes} {len(entries)}",
    ]
    for r, c, v in entries:
        lines.append(f"{r} {c} {v}")
    payload = ("\n".join(lines) + "\n").encode("utf-8")

    gz_buf = io.BytesIO()
    with gzip.GzipFile(fileobj=gz_buf, mode="wb", mtime=0) as gz:
        gz.write(payload)
    gz_bytes = gz_buf.getvalue()

    info = tarfile.TarInfo(name=member_name)
    info.size = len(gz_bytes)
    tf.addfile(info, io.BytesIO(gz_bytes))


def _build_synthetic_geo_dir(
    root: Path,
    *,
    stage_override: tuple[str, str] | None = None,
    title_override: tuple[str, str] | None = None,
    mtx_dims_override: tuple[int, int] | None = None,
) -> Path:
    raw_dir = root / "GSE130116"
    raw_dir.mkdir(parents=True, exist_ok=True)

    # 4 barcodes in whitelist (only 2 retained per GSM)
    _write_gz_text(raw_dir / "GSE130116_barcodes.tsv.gz", "BC1-1\nBC2-1\nBC3-1\nBC4-1\n")

    # 4 features in exact order (strictly CD19, MS4A1, CD22 + MT-CO1 technical QC)
    _write_gz_text(
        raw_dir / "GSE130116_features.tsv.gz",
        "\n".join(
            [
                "ENSG00000177455\tCD19\tGene Expression",
                "ENSG00000156738\tMS4A1\tGene Expression",
                "ENSG00000012124\tCD22\tGene Expression",
                "ENSG00000198804\tMT-CO1\tGene Expression",
            ]
        )
        + "\n",
    )

    s1_stage, s2_stage = stage_override if stage_override else ("Stage: Diagnosis", "Stage: Relapse")
    s1_title, s2_title = title_override if title_override else ("ETV001_NYU_DIAGNOSIS", "ETV001_NYU_RELAPSE")
    series_lines = [
        f'!Sample_title\t"{s1_title}"\t"{s2_title}"',
        '!Sample_geo_accession\t"GSM3732336"\t"GSM3732337"',
        '!Sample_source_name_ch1\t"bone marrow"\t"bone marrow"',
        '!Sample_characteristics_ch1\t"disease state: B-ALL"\t"disease state: B-ALL"',
        f'!Sample_characteristics_ch1\t"{s1_stage}"\t"{s2_stage}"',
        '!Sample_characteristics_ch1\t"cell type: ratio of 1:5 CD19+:CD19-CD45+ bone marrow cells"\t"cell type: ratio of 1:5 CD19+:CD19-CD45+ bone marrow cells"',
        '!Sample_characteristics_ch1\t"age (years): 11"\t"age (years): 11"',
        '!Sample_characteristics_ch1\t"Sex: male"\t"Sex: male"',
    ]
    _write_gz_text(raw_dir / "GSE130116_series_matrix.txt.gz", "\n".join(series_lines) + "\n")

    n_feat, n_bc = mtx_dims_override if mtx_dims_override else (4, 4)
    with tarfile.open(raw_dir / "GSE130116_RAW.tar", "w") as tf:
        # 1-based (feature_row, barcode_col, count)
        _add_mtx_gz_to_tar(
            tf,
            "GSM3732336_ETV001_NYU_DIAGNOSIS.matrix.mtx.gz",
            n_feat,
            n_bc,
            [(1, 1, 12), (2, 1, 5), (4, 1, 2), (1, 3, 7), (3, 3, 9), (2, 4, 99)],
        )
        _add_mtx_gz_to_tar(
            tf,
            "GSM3732337_ETV001_NYU_RELAPSE.matrix.mtx.gz",
            n_feat,
            n_bc,
            [(1, 2, 3), (3, 2, 15), (4, 2, 1), (2, 4, 8)],
        )
    return raw_dir


class TestGSE130116SparseAdapter(unittest.TestCase):
    """Offline synthetic tests for sparse GSE130116 reconstruction."""

    def test_reconstruct_sparse_orientation_indexing_provenance_and_contract(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw_dir = _build_synthetic_geo_dir(root)
            manifest = pd.DataFrame(
                [
                    {"gsm_accession": "GSM3732337", "barcode": "BC2-1"},
                    {"gsm_accession": "GSM3732336", "barcode": "BC1-1"},
                    {"gsm_accession": "GSM3732336", "barcode": "BC3-1"},
                ]
            )
            out_path = root / "reconstructed.h5ad"
            adata = reconstruct_gse130116_from_geo(raw_dir, manifest, output_h5ad=out_path)

            self.assertTrue(out_path.exists())
            self.assertEqual(adata.shape, (3, 4))
            self.assertTrue(sparse.issparse(adata.layers["raw_counts"]))
            self.assertTrue(sparse.issparse(adata.X))
            self.assertEqual(
                adata.var["ensembl_id"].tolist(),
                ["ENSG00000177455", "ENSG00000156738", "ENSG00000012124", "ENSG00000198804"],
            )
            # Manifest order preserved: (GSM3732337, BC2-1), (GSM3732336, BC1-1), (GSM3732336, BC3-1)
            self.assertEqual(
                adata.obs_names.tolist(),
                ["GSM3732337_BC2-1", "GSM3732336_BC1-1", "GSM3732336_BC3-1"],
            )
            expected_counts = np.array(
                [
                    [3, 0, 15, 1],
                    [12, 5, 0, 2],
                    [7, 0, 9, 0],
                ],
                dtype=np.int32,
            )
            np.testing.assert_array_equal(adata.layers["raw_counts"].toarray(), expected_counts)
            self.assertEqual(adata.obs.loc["GSM3732337_BC2-1", "timepoint"], "Relapse")
            self.assertEqual(adata.obs.loc["GSM3732336_BC1-1", "timepoint"], "Diagnosis")
            self.assertEqual(adata.obs.loc["GSM3732336_BC1-1", "donor_id"], "ETV001")
            self.assertEqual(adata.obs.loc["GSM3732336_BC1-1", "sorting_fraction"], "1:5_CD19+_to_CD19-CD45+")

            prov = adata.uns["source_provenance"]
            self.assertEqual(prov["original_count_source"], "official_geo_mtx_matrices_in_GSE130116_RAW.tar")
            self.assertEqual(prov["cell_calling_reconstruction_status"], "not_independently_reproduced")
            self.assertEqual(prov["parity_result"], "EXACT_PARITY")
            self.assertEqual(len(prov["source_file_sha256"]), 4)

            contract = validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)
            self.assertEqual(contract["source_accession"], "GSE130116")
            self.assertEqual(contract["gene_identifier_type"], "Ensembl_gene_id")

    def test_rejects_duplicate_and_missing_barcodes(self):
        with tempfile.TemporaryDirectory() as tmp:
            raw_dir = _build_synthetic_geo_dir(Path(tmp))
            dup_manifest = pd.DataFrame(
                [
                    {"gsm_accession": "GSM3732336", "barcode": "BC1-1"},
                    {"gsm_accession": "GSM3732336", "barcode": "BC1-1"},
                ]
            )
            with self.assertRaises(ValueError):
                reconstruct_gse130116_from_geo(raw_dir, dup_manifest)

            missing_bc = pd.DataFrame([{"gsm_accession": "GSM3732336", "barcode": "UNKNOWN-1"}])
            with self.assertRaises(ValueError):
                reconstruct_gse130116_from_geo(raw_dir, missing_bc)

    def test_rejects_feature_mismatch_and_ambiguous_metadata(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bad_dims_dir = _build_synthetic_geo_dir(root / "dims", mtx_dims_override=(3, 4))
            manifest = pd.DataFrame([{"gsm_accession": "GSM3732336", "barcode": "BC1-1"}])
            with self.assertRaises(ValueError):
                reconstruct_gse130116_from_geo(bad_dims_dir, manifest)

            ambig_dir = _build_synthetic_geo_dir(
                root / "ambig",
                stage_override=("Stage: Unknown", "Stage: Relapse"),
                title_override=("ETV001_NYU_UNKNOWN", "ETV001_NYU_RELAPSE"),
            )
            with self.assertRaises(ValueError):
                reconstruct_gse130116_from_geo(ambig_dir, manifest)

    def test_output_safety_refuses_overwrite_and_protected_legacy_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw_dir = _build_synthetic_geo_dir(root)
            manifest = pd.DataFrame([{"gsm_accession": "GSM3732336", "barcode": "BC1-1"}])
            with self.assertRaises(ValueError):
                reconstruct_gse130116_from_geo(raw_dir, manifest, output_h5ad=root / "gse130116_rr_ball.h5ad")

            existing = root / "already_here.h5ad"
            existing.write_bytes(b"do_not_overwrite")
            with self.assertRaises(FileExistsError):
                reconstruct_gse130116_from_geo(raw_dir, manifest, output_h5ad=existing)
