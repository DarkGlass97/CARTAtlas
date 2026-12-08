"""Deterministic offline unit tests for src/provenance.py."""

import copy
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest

import yaml

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.provenance import (  # noqa: E402
    EVIDENCE_GAP_DISCLAIMER,
    REQUIRED_MANIFEST_FIELDS,
    load_dataset_manifest,
    record_analysis_provenance,
    validate_dataset_for_role,
)


class TestDatasetManifestAndProvenance(unittest.TestCase):
    """Validate dataset manifest schema enforcement, exclusion gates, and provenance writing."""

    def test_load_dataset_manifest_validates_all_14_fields(self):
        manifest = load_dataset_manifest()
        datasets = manifest["datasets"]
        self.assertEqual(
            set(datasets.keys()),
            {"GSE182434", "GSE32018", "GSE184031", "GSE130116", "GSE132509"},
        )
        for acc, entry in datasets.items():
            for field in REQUIRED_MANIFEST_FIELDS:
                self.assertIn(field, entry, f"Missing {field} in {acc}")

    def test_missing_required_manifest_field_fails_fast(self):
        manifest = load_dataset_manifest()
        for field in ("publication", "inclusion_exclusion_rationale", "processing_method"):
            with self.subTest(missing_field=field):
                broken = copy.deepcopy(manifest)
                del broken["datasets"]["GSE182434"][field]
                with tempfile.TemporaryDirectory() as tmpdir:
                    tmp_manifest = Path(tmpdir) / "dataset_manifest.yaml"
                    tmp_manifest.write_text(yaml.safe_dump(broken), encoding="utf-8")
                    with self.assertRaises(ValueError) as ctx:
                        load_dataset_manifest(manifest_path=tmp_manifest)
                    self.assertIn(field, str(ctx.exception))

    def test_gse184031_blocked_from_malignant_bcell_quantification(self):
        for role in (
            "malignant_bcell_quantification",
            "malignant_bcell_surface_quantification",
            "surface_target_quantification",
        ):
            with self.subTest(role=role):
                with self.assertRaises(ValueError) as ctx:
                    validate_dataset_for_role("GSE184031", analytical_role=role)
                self.assertIn("excluded_from_malignant_bcell_quantification", str(ctx.exception))
                self.assertIn("CD19+ depletion", str(ctx.exception))

        # Included datasets pass role validation
        lbcl_entry = validate_dataset_for_role("GSE182434", analytical_role="malignant_bcell_quantification")
        self.assertEqual(lbcl_entry["disease_annotation"], "LBCL")
        ball_entry = validate_dataset_for_role("GSE130116", analytical_role="malignant_bcell_quantification")
        self.assertEqual(ball_entry["disease_annotation"], "R/R B-ALL")

    def test_record_analysis_provenance_json_and_csv(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            sample_input = tmp_path / "dummy_input.csv"
            sample_input.write_text("gene,val\nCD19,1.0\n", encoding="utf-8")

            json_out = tmp_path / "provenance.json"
            record = record_analysis_provenance(
                analysis_name="phase1_dry_run",
                output_path=json_out,
                input_files=[sample_input],
                config_files=[PROJECT_ROOT / "config" / "target_panels.yaml"],
                parameters={"panel": "primary", "allow_predicted": False},
                datasets=["GSE182434", "GSE130116"],
            )

            self.assertTrue(json_out.exists())
            loaded_json = json.loads(json_out.read_text(encoding="utf-8"))
            self.assertEqual(loaded_json["pipeline_name"], "CARTAtlas")
            self.assertEqual(loaded_json["repository_url"], "https://github.com/DarkGlass97/CARTAtlas")
            self.assertEqual(loaded_json["analysis_name"], "phase1_dry_run")
            self.assertEqual(loaded_json["tax_id"], 9606)
            self.assertIn(EVIDENCE_GAP_DISCLAIMER, loaded_json["evidence_gap_disclaimers"])
            self.assertEqual(loaded_json["config_versions"][0]["schema_version"], "1.0")
            self.assertTrue(loaded_json["input_files"][0]["exists"])
            self.assertEqual(loaded_json["parameters"], record["parameters"])

            csv_out = tmp_path / "provenance.csv"
            record_analysis_provenance(
                analysis_name="phase1_dry_run_csv",
                output_path=csv_out,
                input_files=[sample_input],
                config_files=[PROJECT_ROOT / "config" / "dataset_manifest.yaml"],
                parameters={"panel": "alternative"},
                datasets=["GSE132509"],
            )
            self.assertTrue(csv_out.exists())
            with csv_out.open("r", encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["pipeline_name"], "CARTAtlas")
            self.assertEqual(rows[0]["repository_url"], "https://github.com/DarkGlass97/CARTAtlas")
            self.assertEqual(rows[0]["analysis_name"], "phase1_dry_run_csv")
            disclaimers = json.loads(rows[0]["evidence_gap_disclaimers_json"])
            self.assertIn(EVIDENCE_GAP_DISCLAIMER, disclaimers)


if __name__ == "__main__":
    unittest.main()
