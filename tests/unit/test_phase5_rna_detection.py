"""Phase 5 offline unit tests for RNA detection, co-expression, depth sensitivity, and sorting bias."""

from __future__ import annotations

import unittest

import anndata as ad
import numpy as np
import pandas as pd

from src.coexpression import (
    analyze_sequencing_depth_sensitivity,
    analyze_single_cell_rna_detection,
    analyze_target_coexpression,
)


class TestPhase5RNADetectionAndSelectionBias(unittest.TestCase):
    def test_true_zero_counts_vs_missing_genes(self) -> None:
        # CD19 has true zero counts (0), MS4A1 is expressed, CD22 is absent from matrix
        raw_counts = np.array(
            [
                [0, 5],
                [0, 0],
                [0, 3],
                [0, 1],
            ],
            dtype=float,
        )
        adata = ad.AnnData(
            X=np.log1p(raw_counts),
            obs=pd.DataFrame(
                {
                    "donor_id": ["D1", "D1", "D2", "D2"],
                    "subtype": ["ABC"] * 4,
                    "sorting_fraction": ["CD19+CD20+"] * 4,
                },
                index=["c1", "c2", "c3", "c4"],
            ),
            var=pd.DataFrame(index=["CD19", "MS4A1"]),
        )
        adata.layers["raw_counts"] = raw_counts

        det_res = analyze_single_cell_rna_detection(
            "LBCL",
            adata=adata,
            dataset_accession="GSE182434",
            require_manifest=True,
        )
        ddf = det_res["donor_metrics_df"]

        cd19_d1 = ddf[(ddf["donor_id"] == "D1") & (ddf["gene_symbol"] == "CD19")].iloc[0]
        self.assertEqual(cd19_d1["gene_presence_status"], "measured")
        self.assertEqual(cd19_d1["detection_basis"], "raw_counts")
        self.assertEqual(int(cd19_d1["detected_cells"]), 0)
        self.assertEqual(int(cd19_d1["total_cells"]), 2)
        self.assertAlmostEqual(float(cd19_d1["fraction_cells_with_detected_transcript"]), 0.0)
        self.assertFalse(bool(cd19_d1["rna_non_detection_proves_antigen_loss"]))

        cd22_d1 = ddf[(ddf["donor_id"] == "D1") & (ddf["gene_symbol"] == "CD22")].iloc[0]
        self.assertEqual(cd22_d1["gene_presence_status"], "not_measured")
        self.assertTrue(pd.isna(cd22_d1["detected_cells"]))
        self.assertTrue(pd.isna(cd22_d1["fraction_cells_with_detected_transcript"]))

        # Co-expression marks CD22 combinations as missing_target_in_dataset instead of fabricating zeros
        coexp = analyze_target_coexpression(
            "LBCL",
            adata=adata,
            dataset_accession="GSE182434",
            require_manifest=True,
        )["donor_metrics_df"]
        cd19_cd22 = coexp[coexp["combination_label"] == "CD19 + CD22"].iloc[0]
        self.assertEqual(cd19_cd22["combination_measurement_status"], "missing_target_in_dataset")
        self.assertEqual(cd19_cd22["missing_targets"], "CD22")

    def test_unequal_cell_numbers_equal_donor_weighting(self) -> None:
        # Donor 1 has 100 cells (100% detected); Donor 2 has 10 cells (0% detected).
        # Donor-level mean must be 0.50 (NOT cell-pooled 100/110 = 0.9091).
        n1, n2 = 100, 10
        raw = np.vstack(
            [
                np.column_stack([np.full(n1, 3.0), np.full(n1, 2.0), np.full(n1, 1.0)]),
                np.column_stack([np.zeros(n2), np.zeros(n2), np.zeros(n2)]),
            ]
        )
        obs = pd.DataFrame(
            {
                "donor_id": ["D1"] * n1 + ["D2"] * n2,
                "subtype": ["ABC"] * (n1 + n2),
                "sorting_fraction": ["unsorted"] * (n1 + n2),
            },
            index=[f"cell_{i}" for i in range(n1 + n2)],
        )
        adata = ad.AnnData(X=np.log1p(raw), obs=obs, var=pd.DataFrame(index=["CD19", "MS4A1", "CD22"]))
        adata.layers["counts"] = raw

        det_sum = analyze_single_cell_rna_detection(
            "LBCL", adata=adata, dataset_accession="GSE182434"
        )["summary_df"]
        cd19 = det_sum[det_sum["gene_symbol"] == "CD19"].iloc[0]
        self.assertEqual(cd19["donor_count"], 2)
        self.assertEqual(cd19["total_cells"], 110)
        self.assertEqual(int(cd19["detected_cells_total"]), 100)
        self.assertAlmostEqual(float(cd19["donor_level_detection_fraction_mean"]), 0.50, places=6)

    def test_different_sequencing_depths_and_threshold_sensitivity(self) -> None:
        # Low-depth cells (~500 total UMI) drop out CD19; high-depth cells (~10,000 UMI) detect CD19 at 2–6 UMI
        n_cells = 18
        cd19 = np.array([0, 0, 0, 0, 0, 1] + [2, 3, 2, 2, 3, 2] + [6, 8, 10, 7, 9, 12], dtype=float)
        ms4a1 = np.array([1] * 6 + [3] * 6 + [5] * 6, dtype=float)
        cd22 = np.array([0] * 6 + [2] * 6 + [4] * 6, dtype=float)
        totals = np.array([500] * 6 + [2500] * 6 + [10000] * 6, dtype=float)

        adata = ad.AnnData(
            X=np.log1p(np.column_stack([cd19, ms4a1, cd22])),
            obs=pd.DataFrame(
                {
                    "donor_id": ["D1", "D2"] * 9,
                    "subtype": ["ABC"] * n_cells,
                    "sorting_fraction": ["CD19+CD20+"] * n_cells,
                    "total_counts": totals,
                },
                index=[f"c_{i}" for i in range(n_cells)],
            ),
            var=pd.DataFrame(index=["CD19", "MS4A1", "CD22"]),
        )
        adata.layers["counts"] = np.column_stack([cd19, ms4a1, cd22])

        depth_df = analyze_sequencing_depth_sensitivity(
            "LBCL",
            adata=adata,
            dataset_accession="GSE182434",
            detection_basis="raw_counts",
            thresholds=(0.0, 1.0, 4.0),
        )
        self.assertFalse(depth_df.empty)
        self.assertEqual(set(depth_df["depth_bin"]), {"low_depth", "mid_depth", "high_depth"})

        # At threshold > 0, low_depth has lower CD19 RNA detection than high_depth, with positive Spearman correlation
        cd19_t0 = depth_df[(depth_df["gene_symbol"] == "CD19") & (depth_df["detection_threshold"] == 0.0)]
        low_frac = float(cd19_t0[cd19_t0["depth_bin"] == "low_depth"]["fraction_cells_with_detected_transcript"].iloc[0])
        high_frac = float(cd19_t0[cd19_t0["depth_bin"] == "high_depth"]["fraction_cells_with_detected_transcript"].iloc[0])
        self.assertLess(low_frac, high_frac)
        self.assertGreater(float(cd19_t0["depth_detection_spearman_r"].iloc[0]), 0.5)

        # Higher detection threshold (> 4.0 UMIs) drops mid_depth CD19 (2–3 UMIs) to 0.0 while keeping high_depth (6–12 UMIs) at 1.0
        cd19_t4 = depth_df[(depth_df["gene_symbol"] == "CD19") & (depth_df["detection_threshold"] == 4.0)]
        mid_t4 = float(cd19_t4[cd19_t4["depth_bin"] == "mid_depth"]["fraction_cells_with_detected_transcript"].iloc[0])
        high_t4 = float(cd19_t4[cd19_t4["depth_bin"] == "high_depth"]["fraction_cells_with_detected_transcript"].iloc[0])
        self.assertAlmostEqual(mid_t4, 0.0)
        self.assertAlmostEqual(high_t4, 1.0)

    def test_missing_donor_ids_and_duplicate_cell_ids_fail_fast(self) -> None:
        expr = pd.DataFrame({"CD19": [2.0, 3.0], "MS4A1": [1.0, 2.0]}, index=["c1", "c2"])

        # Missing donor_id column
        with self.assertRaises(ValueError):
            analyze_single_cell_rna_detection(
                "LBCL",
                expression_df=expr,
                metadata_df=pd.DataFrame({"subtype": ["ABC", "ABC"]}, index=["c1", "c2"]),
            )

        # NaN/empty donor_id values
        with self.assertRaises(ValueError):
            analyze_target_coexpression(
                "LBCL",
                combinations=[("CD19", "MS4A1")],
                expression_df=expr,
                metadata_df=pd.DataFrame({"donor_id": ["D1", ""]}, index=["c1", "c2"]),
            )

        # Duplicate cell identifiers in index
        dup_expr = pd.DataFrame({"CD19": [2.0, 3.0], "MS4A1": [1.0, 2.0]}, index=["c1", "c1"])
        dup_meta = pd.DataFrame({"donor_id": ["D1", "D1"]}, index=["c1", "c1"])
        with self.assertRaises(ValueError):
            analyze_target_coexpression(
                "LBCL",
                combinations=[("CD19", "MS4A1")],
                expression_df=dup_expr,
                metadata_df=dup_meta,
            )

        # Duplicate cell identifiers in explicit cell_id_col
        col_dup_meta = pd.DataFrame({"donor_id": ["D1", "D2"], "cell_barcode": ["BC1", "BC1"]}, index=["c1", "c2"])
        with self.assertRaises(ValueError):
            analyze_single_cell_rna_detection(
                "LBCL",
                expression_df=expr,
                metadata_df=col_dup_meta,
                cell_id_col="cell_barcode",
            )

    def test_multiple_sorting_fractions_preserved_and_selection_bias_flagged(self) -> None:
        # 1. GSE182434 paired CD19+/CD20+ vs CD19-/CD20- fractions kept strictly separate
        lbcl_expr = pd.DataFrame(
            {"CD19": [3.0, 3.0, 0.0, 0.0], "MS4A1": [4.0, 4.0, 0.0, 0.0], "CD22": [2.0, 2.0, 1.0, 1.0]},
            index=["b1", "b2", "nb1", "nb2"],
        )
        lbcl_meta = pd.DataFrame(
            {
                "donor_id": ["DLBCL007", "DLBCL008", "DLBCL007", "DLBCL008"],
                "subtype": ["GCB", "ABC", "GCB", "ABC"],
                "sample_id": ["DLBCL007B", "DLBCL008B", "DLBCL007NB", "DLBCL008NB"],
            },
            index=lbcl_expr.index,
        )
        lbcl_res = analyze_single_cell_rna_detection(
            "LBCL",
            expression_df=lbcl_expr,
            metadata_df=lbcl_meta,
            dataset_accession="GSE182434",
            require_manifest=True,
        )["summary_df"]
        self.assertEqual(
            set(lbcl_res["sorting_fraction"]),
            {"CD19+CD20+_enriched_B_fraction", "CD19-CD20-_non_B_fraction"},
        )
        self.assertEqual(
            set(lbcl_res["selection_bias_status"]),
            {"selection_biased_cd19_cd20_enrichment", "selection_biased_cd19_cd20_depleted_fraction"},
        )

        # 2. GSE130116 with separate CD19+ and CD19-CD45+ sorted fractions never pooled silently
        ball_expr = pd.DataFrame(
            {"CD19": [5.0, 0.0, 5.0, 0.0], "MS4A1": [2.0, 2.0, 2.0, 2.0], "CD22": [3.0, 3.0, 3.0, 3.0]},
            index=["p1_pos", "p1_neg", "p2_pos", "p2_neg"],
        )
        ball_meta = pd.DataFrame(
            {
                "donor_id": ["ETV001", "ETV001", "ETV002", "ETV002"],
                "treatment_status": ["relapse"] * 4,
                "sorting_fraction": ["CD19+", "CD19-CD45+", "CD19+", "CD19-CD45+"],
            },
            index=ball_expr.index,
        )
        ball_res = analyze_target_coexpression(
            "R/R B-ALL",
            combinations=[("CD19", "CD22")],
            expression_df=ball_expr,
            metadata_df=ball_meta,
            dataset_accession="GSE130116",
            require_manifest=True,
        )["summary_df"]
        self.assertEqual(set(ball_res["sorting_fraction"]), {"CD19+", "CD19-CD45+"})
        self.assertEqual(len(ball_res), 2)

        # Pooling without biological justification must fail fast
        with self.assertRaises(ValueError):
            analyze_target_coexpression(
                "R/R B-ALL",
                combinations=[("CD19", "CD22")],
                expression_df=ball_expr,
                metadata_df=ball_meta,
                dataset_accession="GSE130116",
                allow_fraction_pooling=True,
            )

        # Missing sorting metadata flagged as non-evaluable
        unlabeled_res = analyze_single_cell_rna_detection(
            "MCL",
            expression_df=ball_expr,
            metadata_df=pd.DataFrame({"donor_id": ["M1", "M1", "M2", "M2"]}, index=ball_expr.index),
            dataset_accession="GSE32018",
        )["summary_df"]
        self.assertTrue(
            (unlabeled_res["selection_bias_status"] == "selection_bias_non_evaluable_missing_sorting_metadata").all()
        )

    def test_no_surface_protein_inference_and_strict_three_target_scope(self) -> None:
        expr = pd.DataFrame(
            {"CD19": [4.0, 5.0], "MS4A1": [4.0, 5.0], "CD22": [4.0, 5.0], "CD79B": [9.0, 9.0]},
            index=["c1", "c2"],
        )
        meta = pd.DataFrame({"donor_id": ["D1", "D2"]}, index=["c1", "c2"])

        with self.assertRaises(ValueError):
            analyze_single_cell_rna_detection("LBCL", genes=["CD19", "CD79B"], expression_df=expr, metadata_df=meta)

        res = analyze_target_coexpression("LBCL", expression_df=expr, metadata_df=meta)
        sum_df = res["summary_df"]
        self.assertEqual(
            set(sum_df["combination_label"]),
            {"CD19 + MS4A1", "CD19 + CD22", "MS4A1 + CD22", "CD19 + MS4A1 + CD22"},
        )
        self.assertFalse(bool(sum_df["rna_proves_surface_antigen_positivity"].any()))
        self.assertFalse(bool(sum_df["rna_non_detection_proves_antigen_loss"].any()))
        self.assertFalse(bool(sum_df["surface_protein_coexpression_inferred"].any()))
        self.assertFalse(bool(sum_df["dual_target_superiority_proven"].any()))


if __name__ == "__main__":
    unittest.main()
