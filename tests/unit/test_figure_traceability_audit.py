"""Unit tests verifying figure SHA-256 traceability and absence of stale/5x-stacked counts."""

from __future__ import annotations

import hashlib
import unittest
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
TRACEABILITY_CSV = PROJECT_ROOT / "docs" / "release" / "figure_to_data_traceability.csv"
RETAINED_CSV = PROJECT_ROOT / "docs" / "release" / "final_retained_figures.csv"
VALUE_AUDIT_CSV = PROJECT_ROOT / "docs" / "release" / "figure_value_audit.csv"
VISUALIZE_PY = PROJECT_ROOT / "src" / "visualize.py"


class TestFigureTraceabilityAudit(unittest.TestCase):
    def test_every_png_sha256_matches_traceability_and_retained_manifests(self) -> None:
        t_df = pd.read_csv(TRACEABILITY_CSV)
        r_df = pd.read_csv(RETAINED_CSV)
        retained_sha = dict(zip(r_df["file_path"], r_df["sha256"]))

        self.assertEqual(len(t_df), 10)
        for _, row in t_df.iterrows():
            rel = str(row["png_figure"])
            png_path = PROJECT_ROOT / rel
            self.assertTrue(png_path.exists(), f"Missing PNG: {rel}")
            actual_sha = hashlib.sha256(png_path.read_bytes()).hexdigest()
            self.assertEqual(actual_sha, str(row["png_sha256"]), f"Traceability SHA mismatch for {rel}")
            self.assertEqual(actual_sha, str(retained_sha[rel]), f"Retained manifest SHA mismatch for {rel}")

    def test_no_forbidden_5x_stacked_counts_in_figure_code_or_manifests(self) -> None:
        forbidden = ("140,365", "140365", "16,765", "16765")
        for path in (VISUALIZE_PY, TRACEABILITY_CSV, RETAINED_CSV):
            text = path.read_text(encoding="utf-8")
            for token in forbidden:
                self.assertNotIn(token, text, f"Forbidden 5x count '{token}' found in {path.name}")

    def test_figure_value_audit_csv_has_zero_mismatches(self) -> None:
        df = pd.read_csv(VALUE_AUDIT_CSV)
        self.assertGreaterEqual(len(df), 30)
        mismatches = df[df["status"] != "MATCH"]
        self.assertTrue(mismatches.empty, f"Found non-MATCH rows: {mismatches.to_dict('records')}")


if __name__ == "__main__":
    unittest.main()
