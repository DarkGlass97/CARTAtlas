"""Deterministic offline unit tests for Phase 5 (src/coexpression.py and Figure 7)."""

import json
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

from src.coexpression import (  # noqa: E402
    COEXPRESSION_CAVEAT_FLAGS,
    analyze_target_coexpression,
    save_coexpression_outputs,
)
from src.provenance import EVIDENCE_GAP_DISCLAIMER  # noqa: E402


class TestSingleCellCoexpression(unittest.TestCase):
    """Offline tests for strict single-cell modality, donor-aware math, strata, and outputs."""

    def test_fails_fast_on_bulk_and_donor_aggregated_inputs(self):
        expr = pd.DataFrame({"CD19": [5.0, 6.0], "CD22": [4.0, 5.0]}, index=["s1", "s2"])
        meta = pd.DataFrame({"donor_id": ["D1", "D2"]}, index=["s1", "s2"])

        for bad_modality in ("bulk", "bulk_rna_seq", "microarray", "pseudobulk"):
            with self.subTest(modality=bad_modality):
                with self.assertRaises(ValueError):
                    analyze_target_coexpression(
                        "LBCL",
                        combinations=[("CD19", "CD22")],
                        expression_df=expr,
                        metadata_df=meta,
                        modality=bad_modality,
                    )

        # Metadata carrying platform_type='bulk' must fail even if modality='single_cell'
        bulk_meta = meta.copy()
        bulk_meta["platform_type"] = ["bulk", "bulk"]
        with self.assertRaises(ValueError):
            analyze_target_coexpression(
                "LBCL",
                combinations=[("CD19", "CD22")],
                expression_df=expr,
                metadata_df=bulk_meta,
                modality="single_cell",
            )

        # Donor-aggregated summary tables must fail fast
        agg_meta = meta.copy()
        agg_meta["donor_count"] = [2, 2]
        with self.assertRaises(ValueError):
            analyze_target_coexpression(
                "LBCL",
                combinations=[("CD19", "CD22")],
                expression_df=expr,
                metadata_df=agg_meta,
                modality="single_cell",
            )

    def test_rejects_intracellular_markers_former_alternatives_and_gse184031(self):
        expr = pd.DataFrame(
            {"CD19": [5.0, 6.0], "MS4A1": [4.0, 5.0], "CD22": [7.0, 8.0], "CCND1": [9.0, 9.0]},
            index=["c1", "c2"],
        )
        meta = pd.DataFrame({"donor_id": ["D1", "D2"]}, index=["c1", "c2"])

        for bad_combo in [("CD19", "CCND1"), ("CD19", "SOX11"), ("PAX5", "CD5"), ("CD19", "CD24"), ("CD19", "CD79B"), ("CD19", "ROR1")]:
            with self.subTest(combo=bad_combo):
                with self.assertRaises(ValueError):
                    analyze_target_coexpression(
                        "MCL",
                        combinations=[bad_combo],
                        expression_df=expr,
                        metadata_df=meta,
                    )

        ball_res = analyze_target_coexpression(
            "R/R B-ALL",
            combinations=[("CD19", "MS4A1"), ("CD19", "CD22")],
            expression_df=expr,
            metadata_df=meta,
        )
        self.assertEqual(
            set(ball_res["summary_df"]["combination_label"]),
            {"CD19 + MS4A1", "CD19 + CD22"},
        )

        # GSE184031 blocked from malignant MCL quantification
        with self.assertRaises(ValueError) as ctx:
            analyze_target_coexpression(
                "MCL",
                combinations=[("CD19", "CD22")],
                expression_df=expr,
                metadata_df=meta,
                dataset_accession="GSE184031",
                require_manifest=True,
            )
        self.assertIn("GSE184031", str(ctx.exception))

    def test_exact_pairwise_and_multi_target_arithmetic_unequal_donors(self):
        # Donor 1 (100 cells): 60 (CD19+, CD22+), 20 (CD19+, CD22-), 10 (CD19-, CD22+), 10 (CD19-, CD22-); MS4A1+ in first 90
        # Donor 2 (10 cells):  2 (CD19+, CD22+),  2 (CD19+, CD22-),  4 (CD19-, CD22+),  2 (CD19-, CD22-); MS4A1+ in last 6
        d1_cd19 = [3.0] * 60 + [3.0] * 20 + [0.0] * 10 + [0.0] * 10
        d1_cd22 = [3.0] * 60 + [0.0] * 20 + [3.0] * 10 + [0.0] * 10
        d1_ms4a1 = [1.5] * 90 + [0.0] * 10

        d2_cd19 = [3.0] * 2 + [3.0] * 2 + [0.0] * 4 + [0.0] * 2
        d2_cd22 = [3.0] * 2 + [0.0] * 2 + [3.0] * 4 + [0.0] * 2
        d2_ms4a1 = [0.0] * 4 + [1.5] * 6

        cids = [f"d1_{i}" for i in range(100)] + [f"d2_{i}" for i in range(10)]
        expr = pd.DataFrame(
            {
                "CD19": d1_cd19 + d2_cd19,
                "CD22": d1_cd22 + d2_cd22,
                "MS4A1": d1_ms4a1 + d2_ms4a1,
            },
            index=cids,
        )
        meta = pd.DataFrame(
            {
                "donor_id": ["D1"] * 100 + ["D2"] * 10,
                "subtype": ["precursor_b_all"] * 110,
                "treatment_status": ["relapse"] * 110,
            },
            index=cids,
        )

        res = analyze_target_coexpression(
            "R/R B-ALL",
            combinations=[("CD19", "CD22"), ("CD19", "CD22", "MS4A1")],
            expression_df=expr,
            metadata_df=meta,
            sensitivity_thresholds=[0.0, 2.0],
        )

        donor_df = res["donor_metrics_df"]
        summary_df = res["summary_df"]

        # Check threshold > 0.0 for CD19 + CD22 (strict Phase 5 fractions in [0.0, 1.0])
        d1_pair = donor_df[
            (donor_df["donor_id"] == "D1")
            & (donor_df["combination_label"] == "CD19 + CD22")
            & (donor_df["detection_threshold"] == 0.0)
        ].iloc[0]
        self.assertAlmostEqual(d1_pair["fraction_cells_both_targets_rna_detected"], 0.60)
        self.assertAlmostEqual(d1_pair["fraction_cells_target_a_only_rna_detected"], 0.20)
        self.assertAlmostEqual(d1_pair["fraction_cells_target_b_only_rna_detected"], 0.10)
        self.assertAlmostEqual(d1_pair["fraction_cells_no_target_rna_detected"], 0.10)
        self.assertAlmostEqual(d1_pair["fraction_cells_any_target_rna_detected"], 0.90)
        for forbidden_col in ("union_coverage_pct", "residual_coverage_if_cd19_lost_pct"):
            self.assertNotIn(forbidden_col, donor_df.columns)
            self.assertNotIn(forbidden_col, summary_df.columns)

        d2_pair = donor_df[
            (donor_df["donor_id"] == "D2")
            & (donor_df["combination_label"] == "CD19 + CD22")
            & (donor_df["detection_threshold"] == 0.0)
        ].iloc[0]
        self.assertAlmostEqual(d2_pair["fraction_cells_both_targets_rna_detected"], 0.20)
        self.assertAlmostEqual(d2_pair["fraction_cells_target_a_only_rna_detected"], 0.20)
        self.assertAlmostEqual(d2_pair["fraction_cells_target_b_only_rna_detected"], 0.40)
        self.assertAlmostEqual(d2_pair["fraction_cells_no_target_rna_detected"], 0.20)
        self.assertAlmostEqual(d2_pair["fraction_cells_any_target_rna_detected"], 0.80)

        # Donor-level equal weighting: mean(0.60, 0.20) = 0.40, any-target mean(0.90, 0.80) = 0.85, IQR = 0.05
        sum_pair = summary_df[
            (summary_df["combination_label"] == "CD19 + CD22")
            & (summary_df["detection_threshold"] == 0.0)
        ].iloc[0]
        self.assertEqual(sum_pair["donor_count"], 2)
        self.assertEqual(sum_pair["total_cells"], 110)
        self.assertAlmostEqual(sum_pair["fraction_cells_both_targets_rna_detected_mean"], 0.40)
        self.assertAlmostEqual(sum_pair["fraction_cells_any_target_rna_detected_mean"], 0.85)
        self.assertAlmostEqual(sum_pair["fraction_cells_any_target_rna_detected_iqr"], 0.05)

        # Sensitivity threshold > 2.0 turns MS4A1 (1.5) negative while CD19/CD22 (3.0) stay positive
        sum_tri_hi = summary_df[
            (summary_df["combination_label"] == "CD19 + CD22 + MS4A1")
            & (summary_df["detection_threshold"] == 2.0)
        ].iloc[0]
        self.assertEqual(sum_tri_hi["combo_size"], 3)
        self.assertAlmostEqual(sum_tri_hi["fraction_cells_all_targets_rna_detected_mean"], 0.0)
        self.assertAlmostEqual(sum_tri_hi["fraction_cells_any_target_rna_detected_mean"], 0.85)

    def test_stratification_across_lbcl_subtypes_and_rr_ball_treatment_states(self):
        # LBCL GCB vs ABC
        lbcl_expr = pd.DataFrame(
            {
                "CD19": [5.0, 5.0, 4.0, 4.0],
                "MS4A1": [0.0, 0.0, 5.0, 5.0],
            },
            index=["l1", "l2", "l3", "l4"],
        )
        lbcl_meta = pd.DataFrame(
            {
                "donor_id": ["P1", "P2", "P3", "P4"],
                "subtype": ["GCB", "GCB", "ABC", "ABC"],
                "treatment_status": ["pre_treatment"] * 4,
            },
            index=["l1", "l2", "l3", "l4"],
        )
        lbcl_res = analyze_target_coexpression(
            "LBCL",
            combinations=[("CD19", "MS4A1")],
            expression_df=lbcl_expr,
            metadata_df=lbcl_meta,
            dataset_accession="GSE182434",
            require_manifest=True,
        )
        lbcl_sum = lbcl_res["summary_df"]
        gcb_row = lbcl_sum[lbcl_sum["subtype"] == "GCB"].iloc[0]
        abc_row = lbcl_sum[lbcl_sum["subtype"] == "ABC"].iloc[0]
        self.assertAlmostEqual(gcb_row["fraction_cells_both_targets_rna_detected_mean"], 0.0)
        self.assertAlmostEqual(abc_row["fraction_cells_both_targets_rna_detected_mean"], 1.0)

        # R/R B-ALL pre_treatment vs relapse: CD19 RNA non-detected at relapse while CD22 RNA detected
        ball_expr = pd.DataFrame(
            {
                "CD19": [5.0, 5.0, 0.0, 0.0],
                "CD22": [5.0, 5.0, 5.0, 5.0],
            },
            index=["b1", "b2", "b3", "b4"],
        )
        ball_meta = pd.DataFrame(
            {
                "donor_id": ["A1", "A2", "A1", "A2"],
                "subtype": ["precursor_b_all"] * 4,
                "treatment_status": ["pre_treatment", "pre_treatment", "relapse", "relapse"],
            },
            index=["b1", "b2", "b3", "b4"],
        )
        ball_res = analyze_target_coexpression(
            "R/R B-ALL",
            combinations=[("CD19", "CD22")],
            expression_df=ball_expr,
            metadata_df=ball_meta,
            dataset_accession="GSE130116",
            require_manifest=True,
        )
        ball_sum = ball_res["summary_df"]
        pre_row = ball_sum[ball_sum["treatment_status"] == "pre_treatment"].iloc[0]
        rel_row = ball_sum[ball_sum["treatment_status"] == "relapse"].iloc[0]
        self.assertAlmostEqual(pre_row["fraction_cells_both_targets_rna_detected_mean"], 1.0)
        self.assertAlmostEqual(rel_row["fraction_cells_both_targets_rna_detected_mean"], 0.0)
        self.assertAlmostEqual(rel_row["fraction_cells_target_b_only_rna_detected_mean"], 1.0)
        self.assertAlmostEqual(rel_row["fraction_cells_any_target_rna_detected_mean"], 1.0)
        self.assertFalse(rel_row["rna_non_detection_proves_antigen_loss"])
        self.assertFalse(rel_row["surface_protein_coexpression_inferred"])

    def test_caveat_flags_and_end_to_end_tables_provenance_figure_in_tempdir(self):
        genes = ["CD19", "MS4A1", "CD22"]
        adata = ad.AnnData(
            X=np.array(
                [
                    [4.0, 3.0, 4.0],
                    [4.0, 3.0, 0.0],
                    [0.0, 3.0, 4.0],
                    [0.0, 0.0, 0.0],
                ],
                dtype=float,
            ),
            obs=pd.DataFrame(
                {
                    "donor_id": ["D1", "D1", "D2", "D2"],
                    "subtype": ["ABC", "ABC", "GCB", "GCB"],
                    "treatment_status": ["pre_treatment", "pre_treatment", "pre_treatment", "pre_treatment"],
                },
                index=pd.Index(["c1", "c2", "c3", "c4"], dtype=str),
            ),
            var=pd.DataFrame(index=pd.Index(genes, dtype=str)),
        )

        res = analyze_target_coexpression(
            "LBCL",
            combinations=[("CD19", "MS4A1"), ("CD19", "CD22"), ("CD19", "MS4A1", "CD22")],
            adata=adata,
            dataset_accession="GSE182434",
            require_manifest=True,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            tables_dir = tmp_path / "tables"
            fig_path = tmp_path / "figures" / "07_target_coexpression_combinations.png"

            saved = save_coexpression_outputs(
                res,
                output_tables_dir=tables_dir,
                generate_figure=True,
                figure_path=fig_path,
            )

            self.assertTrue(saved["donor_metrics_path"].exists())
            self.assertTrue(saved["summary_path"].exists())
            self.assertTrue(saved["provenance_path"].exists())
            self.assertTrue(fig_path.exists())
            self.assertEqual(fig_path.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

            sum_csv = pd.read_csv(saved["summary_path"])
            self.assertFalse(sum_csv["rna_proves_surface_antigen_positivity"].any())
            self.assertFalse(sum_csv["rna_non_detection_proves_antigen_loss"].any())
            self.assertFalse(sum_csv["surface_protein_coexpression_inferred"].any())
            self.assertFalse(sum_csv["dual_target_superiority_proven"].any())
            for flag in COEXPRESSION_CAVEAT_FLAGS:
                self.assertIn(flag, sum_csv["caveat_flags"].iloc[0])

            prov = json.loads(saved["provenance_path"].read_text(encoding="utf-8"))
            self.assertIn(EVIDENCE_GAP_DISCLAIMER, prov["evidence_gap_disclaimers"])
            for flag in COEXPRESSION_CAVEAT_FLAGS:
                self.assertIn(flag, prov["evidence_gap_disclaimers"])


if __name__ == "__main__":
    unittest.main()
