"""Unit tests enforcing safe slice-level cell counting on Phase 5 RNA detection tables."""

from __future__ import annotations

import unittest
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from src.coexpression import analyze_single_cell_rna_detection

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DONOR_CSV = PROJECT_ROOT / "results" / "tables" / "phase5_rna_detection_donor_metrics.csv"
SUMMARY_CSV = PROJECT_ROOT / "results" / "tables" / "phase5_rna_detection_summary.csv"


class TestPhase5SliceSafety(unittest.TestCase):
    def test_saved_phase5_tables_have_slice_id_and_exact_unique_totals(self) -> None:
        expected_totals = {"GSE130116": 28073, "GSE182434": 3353}
        for path in (DONOR_CSV, SUMMARY_CSV):
            df = pd.read_csv(path)
            self.assertIn("slice_id", df.columns, f"Missing slice_id in {path.name}")
            self.assertIn(
                "total_cells_aggregation_rule",
                df.columns,
                f"Missing total_cells_aggregation_rule in {path.name}",
            )
            cd19 = df[df["gene_symbol"] == "CD19"]
            slices = cd19["slice_id"].unique().tolist()
            self.assertEqual(len(slices), 5)
            for sid in slices:
                per_ds = cd19[cd19["slice_id"] == sid].groupby("dataset_accession")["total_cells"].sum().to_dict()
                self.assertEqual(per_ds, expected_totals, f"{path.name} slice {sid} mismatch")

            naive_sum = cd19.groupby("dataset_accession")["total_cells"].sum().to_dict()
            self.assertEqual(naive_sum, {k: v * 5 for k, v in expected_totals.items()})

    def test_no_active_doc_or_report_claims_5x_stacked_cell_totals(self) -> None:
        forbidden = (
            "140,365 cells",
            "140365 cells",
            "16,765 cells",
            "16765 cells",
        )
        for rel in (
            "README.md",
            "results/reports/cartatlas_three_target_scientific_report.md",
            "docs/release/PROJECT_SUMMARY.md",
        ):
            text = (PROJECT_ROOT / rel).read_text(encoding="utf-8")
            for phrase in forbidden:
                self.assertNotIn(phrase, text, f"Stacked 5x count '{phrase}' found in {rel}")

    def test_analyze_single_cell_rna_detection_emits_slice_columns_on_synthetic_data(self) -> None:
        rng = np.random.default_rng(7)
        raw = sp.csr_matrix(rng.integers(0, 5, size=(6, 3), dtype=np.int32))
        norm = sp.csr_matrix(np.log1p(raw.toarray().astype(np.float32)))
        obs = pd.DataFrame(
            {
                "donor_id": ["D1", "D1", "D1", "D2", "D2", "D2"],
                "sorting_fraction": ["CD19+CD20+"] * 6,
                "subtype": ["ABC"] * 6,
                "treatment_status": ["unspecified"] * 6,
            },
            index=[f"c{i}" for i in range(6)],
        )
        var = pd.DataFrame(index=["CD19", "MS4A1", "CD22"])
        adata = ad.AnnData(X=norm, obs=obs, var=var, layers={"raw_counts": raw})
        res = analyze_single_cell_rna_detection(
            disease="LBCL",
            genes=("CD19", "MS4A1", "CD22"),
            adata=adata,
            dataset_accession="SYNTH_TEST",
            donor_col="donor_id",
            sorting_col="sorting_fraction",
            subtype_col="subtype",
            treatment_col="treatment_status",
            detection_basis="raw_counts",
            sensitivity_thresholds=(0.0, 1.0),
        )
        for key in ("donor_metrics_df", "summary_df"):
            out = res[key]
            self.assertIn("slice_id", out.columns)
            self.assertIn("total_cells_aggregation_rule", out.columns)
            self.assertEqual(set(out["slice_id"].unique()), {"raw_counts__gt_0", "raw_counts__gt_1"})


if __name__ == "__main__":
    unittest.main()
