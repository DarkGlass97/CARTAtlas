"""Deterministic synthetic unit tests for Phase 3 acquisition, preprocessing, QC, and data contracts."""

import hashlib
from pathlib import Path
import sys
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.data_acquisition.geo_downloader import retrieve_dataset_sources  # noqa: E402
from src.preprocessing import (  # noqa: E402
    preprocess_gse130116,
    preprocess_gse182434,
    preprocess_gse32018_microarray,
    preprocess_normal_bcell_reference,
)
from src.qc.data_contract import REQUIRED_DATA_CONTRACT_FIELDS, validate_data_contract  # noqa: E402


class TestPhase3ReproducibleProcessing(unittest.TestCase):
    """Offline deterministic tests using small synthetic datasets."""

    def test_gse182434_adapter_qc_sorting_fractions_and_h5ad_export(self):
        # 4 cells: 2 from DLBCL002B (CD19+CD20+), 1 from DLBCL002NB (CD19-CD20-), 1 low-QC cell filtered out
        genes = ["CD19", "MS4A1", "CD22", "MT-CO1"]
        counts = pd.DataFrame(
            {
                "cell_1": [100, 80, 60, 10],
                "cell_2": [120, 90, 70, 12],
                "cell_3": [0, 0, 50, 5],
                "cell_low": [1, 0, 0, 50],  # fails min_genes=2 and max_pct_mt=20%
            },
            index=genes,
        )
        ann = pd.DataFrame(
            [
                {"ID": "cell_1", "Patient": "DLBCL002", "Sample": "DLBCL002B", "CellType": "B cells", "TumorNormal": "Tumor", "COO": "ABC", "Tissue": "DLBCL"},
                {"ID": "cell_2", "Patient": "DLBCL002", "Sample": "DLBCL002B", "CellType": "B cells", "TumorNormal": "Tumor", "COO": "ABC", "Tissue": "DLBCL"},
                {"ID": "cell_3", "Patient": "DLBCL002", "Sample": "DLBCL002NB", "CellType": "T cells CD8", "TumorNormal": "Normal", "COO": "ABC", "Tissue": "DLBCL"},
                {"ID": "cell_low", "Patient": "DLBCL002", "Sample": "DLBCL002B", "CellType": "B cells", "TumorNormal": "Tumor", "COO": "ABC", "Tissue": "DLBCL"},
            ]
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            out_h5ad = Path(tmpdir) / "gse182434_test.h5ad"
            adata = preprocess_gse182434(
                counts,
                ann,
                min_genes=2,
                min_counts=10,
                max_pct_mt=20.0,
                output_h5ad=out_h5ad,
            )
            self.assertTrue(out_h5ad.exists())
            self.assertEqual(adata.n_obs, 3)
            self.assertEqual(adata.uns["qc_filtering_audit"]["cells_before_filtering"], 4)
            self.assertEqual(adata.uns["qc_filtering_audit"]["cells_after_filtering"], 3)
            self.assertEqual(adata.uns["doublet_ambient_audit"]["ambient_rna_status"], "not_evaluated_empty_droplets_unavailable")

            # Raw counts stored separately from normalized X
            self.assertIn("raw_counts", adata.layers)
            self.assertEqual(float(adata.layers["raw_counts"][0, 0]), 100.0)
            self.assertNotEqual(float(adata.X[0, 0]), 100.0)

            # Sorting fractions & published annotations preserved
            self.assertEqual(adata.obs.loc["cell_1", "sorting_fraction"], "CD19+CD20+")
            self.assertEqual(adata.obs.loc["cell_3", "sorting_fraction"], "CD19-CD20-")
            self.assertEqual(adata.obs.loc["cell_1", "published_CellType"], "B cells")
            self.assertTrue((adata.obs["pct_counts_mt_role"] == "technical_qc_only").all())

            contract = validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)
            self.assertEqual(contract["source_accession"], "GSE182434")

    def test_gse130116_adapter_preserves_timepoints_and_fractions(self):
        raw = ad.AnnData(
            X=np.array([[50, 20, 30, 5], [40, 10, 25, 4], [60, 30, 35, 3]], dtype=float),
            obs=pd.DataFrame(
                {
                    "sample_id": ["S1_DX", "S1_REL", "HD1"],
                    "donor_id": ["ETV001", "ETV001", "HD1"],
                    "timepoint": ["Diagnosis", "Relapse", "Healthy_Control"],
                },
                index=["b1", "b2", "h1"],
            ),
            var=pd.DataFrame(index=["CD19", "MS4A1", "CD22", "MT-ND1"]),
        )
        adata = preprocess_gse130116(raw, min_genes=2, min_counts=10, max_pct_mt=20.0)
        self.assertEqual(adata.n_obs, 3)
        self.assertEqual(adata.obs.loc["b1", "sorting_fraction"], "1:5_CD19+_to_CD19-CD45+")
        self.assertEqual(adata.obs.loc["h1", "sorting_fraction"], "CD45+")
        self.assertIn("raw_counts", adata.layers)
        validate_data_contract(adata, expected_assay_type="scrna_seq", require_raw_counts=True)

    def test_gse32018_microarray_adapter_scale_and_probe_audit(self):
        # 5 probes: 2 mapping to CD19 (duplicate), 1 to MS4A1, 1 empty/ambiguous, 1 multi-gene '///'
        expr_df = pd.DataFrame(
            {
                "GSM_MCL1": [2.0, 4.0, 3.5, 1.0, 0.5],
                "GSM_CTRL1": [1.0, 1.0, 2.0, 0.2, 0.1],
            },
            index=["P1", "P2", "P3", "P4", "P5"],
        )
        probe_annot = pd.DataFrame(
            [
                {"ID": "P1", "Gene symbol": "CD19"},
                {"ID": "P2", "Gene symbol": "CD19"},
                {"ID": "P3", "Gene symbol": "MS4A1"},
                {"ID": "P4", "Gene symbol": "---"},
                {"ID": "P5", "Gene symbol": "CD22 /// CD79B"},
            ]
        )
        sample_meta = pd.DataFrame(
            [
                {"sample_id": "GSM_MCL1", "condition": "MCL", "tissue_origin": "freshly_frozen_lymph_node"},
                {"sample_id": "GSM_CTRL1", "condition": "normal_control", "tissue_origin": "reactive_tonsil"},
            ]
        )
        adata = preprocess_gse32018_microarray(expr_df, probe_annot, sample_meta)
        audit = adata.uns["probe_mapping_audit"]
        self.assertEqual(audit["total_probes_in_matrix"], 5)
        self.assertEqual(audit["ambiguous_or_unmapped_probes_excluded"], 2)
        self.assertEqual(audit["duplicate_genes"], ["CD19"])
        self.assertEqual(audit["unique_hgnc_genes_exported"], 2)
        # Mean of CD19 probes (2.0, 4.0) = 3.0 in GSM_MCL1
        self.assertAlmostEqual(float(adata["GSM_MCL1", "CD19"].X[0, 0]), 3.0)

        contract = validate_data_contract(
            adata,
            expected_assay_type="bulk_microarray",
            allowed_value_scales=("log2_ratio_normalized",),
        )
        self.assertFalse(contract["raw_counts_available"])
        self.assertIsNone(contract["raw_counts_layer"])

    def test_normal_bcell_reference_and_data_contract_fail_fast(self):
        ref = ad.AnnData(
            X=np.array([[1.2, 0.5, 0.8]], dtype=float),
            obs=pd.DataFrame({"cell.labels": ["pro B progenitor"], "donor_id": ["FBM1"]}, index=["r1"]),
            var=pd.DataFrame(index=["CD19", "MS4A1", "CD22"]),
        )
        out = preprocess_normal_bcell_reference(
            ref,
            source_accession="JARDINE_2021_FETAL_BM_ATLAS",
            stage_col="cell.labels",
        )
        self.assertEqual(out.obs.loc["r1", "published_stage_label"], "pro B progenitor")
        validate_data_contract(out, expected_assay_type="scrna_seq")

        # Missing data_contract must fail fast (never guess scale from numbers)
        no_contract = ad.AnnData(X=np.array([[1.0, 2.0]], dtype=float))
        with self.assertRaises(ValueError):
            validate_data_contract(no_contract)

        # Incompatible raw counts requirement on microarray must fail fast
        with self.assertRaises(ValueError):
            validate_data_contract(
                {
                    field: val
                    for field, val in zip(
                        REQUIRED_DATA_CONTRACT_FIELDS,
                        [
                            "bulk_microarray",
                            "log2_ratio_normalized",
                            "agilent_gpl6480_normalized_log_ratio",
                            "log2",
                            "hg19_gpl6480",
                            "HGNC_symbol",
                            False,
                            None,
                            "GSE32018",
                            "3.0.0",
                        ],
                    )
                },
                require_raw_counts=True,
            )

    def test_geo_downloader_checksum_and_pending_download_gate(self):
        # pending_download GSE132509 must fail fast
        with self.assertRaises(ValueError):
            retrieve_dataset_sources("GSE132509")

        # Mock downloader writes a deterministic file and verifies SHA-256
        payload = b"mock geo matrix bytes\n"
        expected_sha = hashlib.sha256(payload).hexdigest()
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_root = Path(tmpdir)
            manifest_path = tmp_root / "dataset_manifest.yaml"
            manifest_path.write_text(
                f"""schema_version: "2.0"
scope:
  organism: "Homo sapiens"
  tax_id: 9606
required_fields:
  - accession_id
  - source_url
  - downloaded_file_urls
  - publication
  - pmid
  - doi
  - release_date
  - download_date
  - version
  - organism
  - disease_annotation
  - sample_count
  - cell_count
  - donor_ids
  - timepoints
  - sample_types
  - treatment_status
  - tissue_origin
  - sorting_enrichment_protocol
  - cd19_cd20_fraction_separation
  - processing_method
  - inclusion_status
  - inclusion_exclusion_rationale
  - source_files
datasets:
  GSE182434:
    accession_id: "GSE182434"
    source_url: "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE182434"
    downloaded_file_urls:
      - "https://example.org/mock_matrix.txt.gz"
    publication: "Steen et al., Cancer Cell 2021"
    pmid: "34597589"
    doi: "10.1016/j.ccell.2021.09.009"
    release_date: "2021-09-30"
    download_date: "2026-12-08"
    version: "GEO_2021-10-14"
    organism: "Homo sapiens"
    disease_annotation: "LBCL"
    sample_count: 1
    cell_count: 10
    donor_ids: ["D1"]
    timepoints: ["unspecified"]
    sample_types: ["DLBCL"]
    treatment_status: "unspecified"
    tissue_origin: "lymph_node"
    sorting_enrichment_protocol: "CD19+/CD20+ FACS"
    cd19_cd20_fraction_separation: "paired"
    processing_method: "scRNA-seq"
    inclusion_status: "included"
    inclusion_exclusion_rationale: "test fixture"
    source_files:
      - path: "data/raw/GSE182434/mock_matrix.txt.gz"
        sha256: "{expected_sha}"
""",
                encoding="utf-8",
            )

            def _mock_dl(_url: str, dest: Path) -> None:
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(payload)

            res = retrieve_dataset_sources(
                "GSE182434",
                manifest_path=manifest_path,
                project_root=tmp_root,
                downloader=_mock_dl,
            )
            self.assertEqual(len(res["verified_files"]), 1)
            self.assertTrue(res["verified_files"][0]["downloaded_now"])
            self.assertEqual(res["verified_files"][0]["sha256"], expected_sha)


if __name__ == "__main__":
    unittest.main()
