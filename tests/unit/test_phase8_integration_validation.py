"""Deterministic offline unit tests for Phase 8 validation, portable provenance, and 12-section report."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import tempfile
import unittest

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.generate_report import generate_three_target_scientific_report  # noqa: E402
from src.provenance import record_analysis_provenance  # noqa: E402
from src.validation import (  # noqa: E402
    validate_csv_table,
    validate_markdown_tables,
    validate_provenance_json,
)


class TestPhase8IntegrationAndValidation(unittest.TestCase):
    """Enforce Phase 8 validation rules across CSV bounds, Markdown tables, provenance, and 12-section report."""

    def test_validate_csv_table_bounds_missing_data_and_three_target_scope(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)

            good_csv = tmp / "good.csv"
            pd.DataFrame(
                [
                    {
                        "gene_symbol": "CD19",
                        "rna_pct_expressing": 82.5,
                        "fraction_cells_with_detected_transcript": 0.825,
                        "p_value": 0.041,
                        "fdr_bh": 0.062,
                        "sampling_status": "sampled",
                        "rna_mean_expression": 1.25,
                    },
                    {
                        "gene_symbol": "MS4A1",
                        "rna_pct_expressing": None,
                        "fraction_cells_with_detected_transcript": None,
                        "p_value": None,
                        "fdr_bh": None,
                        "sampling_status": "not_sampled_in_dataset",
                        "rna_mean_expression": None,
                    },
                ]
            ).to_csv(good_csv, index=False)
            res = validate_csv_table(good_csv)
            self.assertEqual(res["status"], "passed")

            # Out-of-range percentage > 100
            bad_pct = tmp / "bad_pct.csv"
            pd.DataFrame([{"gene_symbol": "CD19", "rna_pct_expressing": 104.2}]).to_csv(bad_pct, index=False)
            with self.assertRaises(ValueError):
                validate_csv_table(bad_pct)

            # Out-of-range p_value > 1
            bad_pval = tmp / "bad_pval.csv"
            pd.DataFrame([{"gene_symbol": "CD22", "p_value": 1.25}]).to_csv(bad_pval, index=False)
            with self.assertRaises(ValueError):
                validate_csv_table(bad_pval)

            # Retired alternative target leaked
            bad_gene = tmp / "bad_gene.csv"
            pd.DataFrame([{"gene_symbol": "CD79B", "rna_pct_expressing": 90.0}]).to_csv(bad_gene, index=False)
            with self.assertRaises(ValueError):
                validate_csv_table(bad_gene)

            # Missing-data zero imputation guard
            bad_miss = tmp / "bad_miss.csv"
            pd.DataFrame(
                [
                    {
                        "gene_symbol": "CD19",
                        "sampling_status": "not_sampled_in_dataset",
                        "rna_mean_expression": 0.0,
                    }
                ]
            ).to_csv(bad_miss, index=False)
            with self.assertRaises(ValueError):
                validate_csv_table(bad_miss)

    def test_validate_markdown_tables_catches_ragged_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            good_md = tmp / "good.md"
            good_md.write_text("| A | B |\n| --- | --- |\n| 1 | 2 |\n", encoding="utf-8")
            self.assertEqual(validate_markdown_tables(good_md)["tables_checked"], 1)

            bad_md = tmp / "bad.md"
            bad_md.write_text("| A | B |\n| --- | --- |\n| 1 | 2 | EXTRA |\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                validate_markdown_tables(bad_md)

    def test_record_analysis_provenance_portable_paths_git_and_software(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            prov_path = Path(tmpdir) / "prov.json"
            rec = record_analysis_provenance(
                analysis_name="phase8_unit_test",
                output_path=prov_path,
                input_files=[PROJECT_ROOT / "config" / "target_panels.yaml"],
                config_files=[PROJECT_ROOT / "config" / "dataset_manifest.yaml"],
                parameters={"approved_targets": ["CD19", "MS4A1", "CD22"]},
                datasets=["GSE182434"],
            )
            self.assertEqual(rec["input_files"][0]["path"], "config/target_panels.yaml")
            self.assertEqual(rec["config_versions"][0]["path"], "config/dataset_manifest.yaml")
            self.assertIn("git_commit", rec)
            self.assertIn("execution_date", rec)
            self.assertIn("software_versions", rec)
            self.assertIn("r_limma_environment", rec["software_versions"])
            self.assertEqual(validate_provenance_json(prov_path)["status"], "passed")

            # Non-portable absolute user path must fail validate_provenance_json
            tampered = json.loads(prov_path.read_text(encoding="utf-8"))
            tampered["input_files"][0]["path"] = "/Users/someone/secret/file.csv"
            prov_path.write_text(json.dumps(tampered), encoding="utf-8")
            with self.assertRaises(ValueError):
                validate_provenance_json(prov_path)

    def test_three_target_12_section_report_in_tempdir_from_real_tables(self) -> None:
        # Run strictly if validated Phase 4-7 tables are present (always true locally; gracefully checked)
        req = PROJECT_ROOT / "results" / "tables" / "phase7_transcript_integrity_qc.csv"
        if not req.exists():
            self.skipTest("Phase 4-7 CSV tables not present in workspace.")

        with tempfile.TemporaryDirectory() as tmpdir:
            out_md = Path(tmpdir) / "cartatlas_three_target_scientific_report.md"
            res = generate_three_target_scientific_report(output_path=out_md)
            self.assertTrue(out_md.exists())
            self.assertTrue(res["provenance_path"].exists())
            md_text = out_md.read_text(encoding="utf-8")
            for idx in range(1, 13):
                self.assertIn(f"## {idx}.", md_text)
            for retired in ("CD79B", "CD37", "TNFRSF13C", "CD72", "ROR1", "CD40", "CD38", "CD24"):
                self.assertNotIn(retired, md_text)
            self.assertEqual(validate_provenance_json(res["provenance_path"])["status"], "passed")


if __name__ == "__main__":
    unittest.main()
