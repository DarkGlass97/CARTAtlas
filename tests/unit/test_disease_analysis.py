"""Deterministic offline unit tests for Phase 3 (src/disease_analysis.py and Figure 5)."""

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

from src.disease_analysis import (  # noqa: E402
    analyze_lbcl,
    analyze_mcl,
    analyze_rr_ball,
    combine_cohort_summaries,
    run_disease_analysis,
    save_disease_analysis_outputs,
)
from src.provenance import EVIDENCE_GAP_DISCLAIMER  # noqa: E402


class TestDiseaseBiologyModules(unittest.TestCase):
    """Offline tests for LBCL, MCL, and R/R B-ALL analyzers, guardrails, and outputs."""

    def test_rejects_out_of_scope_diseases_and_rr_ball_is_not_lymphoma(self):
        dummy_expr = pd.DataFrame({"CD19": [5.0, 6.0]}, index=["c1", "c2"])
        dummy_meta = pd.DataFrame(
            {
                "donor_id": ["D1", "D2"],
                "subtype": ["GCB", "ABC"],
                "treatment_status": ["pre_treatment", "relapse"],
            },
            index=["c1", "c2"],
        )
        for bad_disease in ("FL", "CLL", "MM", "Hodgkin"):
            with self.subTest(disease=bad_disease):
                with self.assertRaises(ValueError):
                    run_disease_analysis(
                        bad_disease,
                        expression_df=dummy_expr,
                        metadata_df=dummy_meta,
                    )

        ball_res = analyze_rr_ball(
            expression_df=dummy_expr,
            metadata_df=dummy_meta,
            dataset_accession="GSE130116",
            genes=["CD19"],
        )
        self.assertEqual(ball_res["disease"], "R/R B-ALL")
        self.assertEqual(
            ball_res["disease_category"],
            "B-cell precursor acute lymphoblastic leukemia",
        )
        self.assertNotIn("lymphoma", ball_res["disease_category"].lower())

    def test_blocks_gse184031_for_malignant_mcl_and_allows_tme_only(self):
        expr = pd.DataFrame({"CD19": [1.0, 2.0], "ROR1": [4.0, 5.0]}, index=["c1", "c2"])
        meta = pd.DataFrame(
            {"donor_id": ["D1", "D2"], "condition": ["malignant", "malignant"]},
            index=["c1", "c2"],
        )

        # Default malignant MCL quantification must block CD19-depleted GSE184031
        with self.assertRaises(ValueError) as ctx:
            analyze_mcl(
                expression_df=expr,
                metadata_df=meta,
                dataset_accession="GSE184031",
                genes=["CD19", "ROR1"],
                require_manifest=True,
            )
        self.assertIn("GSE184031", str(ctx.exception))
        self.assertIn("CD19+ depletion", str(ctx.exception))

        # Explicit TME-only mode is permitted
        tme_res = analyze_mcl(
            expression_df=expr,
            metadata_df=meta,
            dataset_accession="GSE184031",
            tme_only=True,
            genes=["CD19", "ROR1"],
            require_manifest=True,
        )
        self.assertEqual(tme_res["analytical_role"], "microenvironment_only")

        # Disease-mismatched manifest accession must fail fast
        with self.assertRaises(ValueError):
            analyze_mcl(
                expression_df=expr,
                metadata_df=meta,
                dataset_accession="GSE182434",  # LBCL dataset passed to MCL
                genes=["CD19"],
                require_manifest=True,
            )

    def test_lbcl_preserves_subtypes_and_treatment_strata(self):
        genes = ["CD19", "MS4A1", "CD22", "CD79B", "BCL6", "IRF4", "CD24"]
        cell_ids = [f"lbcl_{i}" for i in range(8)]
        expr = pd.DataFrame(
            [
                [8.0, 7.0, 6.0, 7.0, 9.0, 1.0, 5.0],
                [8.5, 7.5, 6.5, 7.5, 8.5, 1.5, 5.0],
                [7.0, 6.0, 5.5, 6.5, 8.0, 2.0, 5.0],
                [7.5, 6.5, 6.0, 7.0, 8.2, 1.8, 5.0],
                [6.0, 5.0, 4.5, 8.0, 1.0, 9.0, 5.0],
                [6.5, 5.5, 5.0, 8.5, 1.5, 8.5, 5.0],
                [3.0, 2.0, 4.0, 7.5, 1.2, 8.2, 5.0],
                [3.5, 2.5, 4.2, 7.8, 1.4, 8.4, 5.0],
            ],
            index=cell_ids,
            columns=genes,
        )
        meta = pd.DataFrame(
            {
                "donor_id": ["P1", "P1", "P2", "P2", "P3", "P3", "P4", "P4"],
                "subtype": ["GCB", "GCB", "GCB", "GCB", "ABC", "ABC", "ABC", "ABC"],
                "treatment_status": [
                    "pre_treatment", "pre_treatment", "pre_treatment", "pre_treatment",
                    "pre_treatment", "pre_treatment", "post_treatment", "post_treatment",
                ],
            },
            index=cell_ids,
        )

        res = analyze_lbcl(
            expression_df=expr,
            metadata_df=meta,
            dataset_accession="GSE182434",
            genes=genes,
            require_manifest=True,
        )
        self.assertEqual(res["disease_category"], "B-cell lymphoma")
        self.assertEqual(res["subtypes_observed"], ["ABC", "GCB"])

        summary = res["summary_df"]
        strata = set(summary["stratum_label"].unique())
        self.assertEqual(
            strata,
            {
                "GCB | pre_treatment | malignant",
                "ABC | pre_treatment | malignant",
                "ABC | post_treatment | malignant",
            },
        )
        # CD24 is excluded from LBCL CAR-T surface candidates; BCL6/IRF4 are intracellular
        cd24_row = summary[summary["gene_symbol"] == "CD24"].iloc[0]
        self.assertFalse(cd24_row["is_cart_surface_target"])
        bcl6_row = summary[summary["gene_symbol"] == "BCL6"].iloc[0]
        self.assertFalse(bcl6_row["is_cart_surface_target"])

        # Donor-level GCB vs ABC BH-FDR table generated
        diff = res["differential_df"]
        self.assertFalse(diff.empty)
        self.assertIn("fdr_bh", diff.columns)
        bcl6_diff = diff[diff["gene_symbol"] == "BCL6"].iloc[0]
        self.assertGreater(bcl6_diff["diff_mean"], 5.0)

    def test_mcl_separates_intracellular_markers_and_computes_bh_fdr(self):
        # Simulate bulk cohort (e.g., GSE32018) comparing malignant MCL vs normal B-cell controls
        genes = ["CD19", "ROR1", "CD79B", "CCND1", "SOX11", "CD5"]
        samples = ["MCL1", "MCL2", "MCL3", "CTRL1", "CTRL2", "CTRL3"]
        expr = pd.DataFrame(
            [
                [8.0, 9.0, 7.5, 11.0, 8.5, 7.0],
                [8.4, 8.7, 7.8, 10.6, 8.2, 6.8],
                [8.2, 9.2, 7.6, 11.2, 8.9, 7.2],
                [7.8, 0.4, 7.0, 1.2, 0.2, 0.3],
                [7.9, 0.6, 7.1, 1.0, 0.3, 0.4],
                [8.1, 0.5, 6.9, 1.1, 0.2, 0.2],
            ],
            index=samples,
            columns=genes,
        )
        meta = pd.DataFrame(
            {
                "donor_id": samples,
                "subtype": ["classical_nodal"] * 3 + ["normal_control"] * 3,
                "treatment_status": ["pre_treatment"] * 6,
                "condition": ["malignant"] * 3 + ["normal_b_cell"] * 3,
            },
            index=samples,
        )

        res = analyze_mcl(
            expression_df=expr,
            metadata_df=meta,
            dataset_accession="GSE32018",
            platform_type="bulk",
            genes=genes,
            require_manifest=True,
        )
        summary = res["summary_df"]
        for non_target in ("CCND1", "SOX11", "CD5"):
            rows = summary[summary["gene_symbol"] == non_target]
            self.assertTrue((~rows["is_cart_surface_target"]).all())
            self.assertTrue((rows["target_tier"] == "intracellular_or_diagnostic").all())

        for surf_target in ("CD19", "ROR1", "CD79B"):
            rows = summary[summary["gene_symbol"] == surf_target]
            self.assertTrue(rows["is_cart_surface_target"].all())

        diff = res["differential_df"]
        self.assertEqual(len(diff), len(genes))
        ror1_diff = diff[diff["gene_symbol"] == "ROR1"].iloc[0]
        ccnd1_diff = diff[diff["gene_symbol"] == "CCND1"].iloc[0]
        self.assertLess(ror1_diff["fdr_bh"], 0.01)
        self.assertLess(ccnd1_diff["fdr_bh"], 0.01)

    def test_rr_ball_stratifies_treatment_and_tracks_lineage_plasticity(self):
        # Measure CD19, CD22, CD24, PAX5, EBF1, CD34, DNTT; omit MME to verify missing vs zero (MS4A1=0)
        genes = ["CD19", "MS4A1", "CD22", "CD24", "PAX5", "EBF1", "CD34", "DNTT"]
        requested_genes = genes + ["MME"]
        cell_ids = ["p1_dx", "p2_dx", "p3_dx", "p1_rel", "p2_rel", "p3_rel"]
        expr = pd.DataFrame(
            [
                [9.0, 0.0, 7.0, 8.0, 8.5, 8.0, 5.0, 7.0],
                [9.2, 0.0, 7.2, 8.2, 8.7, 8.1, 5.2, 7.2],
                [8.8, 0.0, 6.8, 7.8, 8.3, 7.9, 4.8, 6.8],
                [1.0, 0.0, 6.5, 7.5, 2.0, 2.5, 8.5, 3.0],
                [1.2, 0.0, 6.7, 7.7, 2.2, 2.3, 8.7, 3.2],
                [0.8, 0.0, 6.3, 7.3, 1.8, 2.7, 8.3, 2.8],
            ],
            index=cell_ids,
            columns=genes,
        )
        meta = pd.DataFrame(
            {
                "donor_id": ["ALL1", "ALL2", "ALL3", "ALL1", "ALL2", "ALL3"],
                "treatment_status": ["diagnosis", "diagnosis", "diagnosis", "relapse", "relapse", "relapse"],
            },
            index=cell_ids,
        )

        res = analyze_rr_ball(
            expression_df=expr,
            metadata_df=meta,
            dataset_accession="GSE130116",
            genes=requested_genes,
            require_manifest=True,
        )
        summary = res["summary_df"]
        self.assertEqual(set(summary["treatment_status"].unique()), {"pre_treatment", "relapse"})

        # MS4A1 is measured at true zero; MME is not_measured (NaN)
        ms4a1_pre = summary[(summary["gene_symbol"] == "MS4A1") & (summary["treatment_status"] == "pre_treatment")].iloc[0]
        self.assertEqual(ms4a1_pre["gene_presence_status"], "measured")
        self.assertEqual(ms4a1_pre["rna_mean_expression"], 0.0)

        mme_pre = summary[(summary["gene_symbol"] == "MME") & (summary["treatment_status"] == "pre_treatment")].iloc[0]
        self.assertEqual(mme_pre["gene_presence_status"], "not_measured")
        self.assertTrue(pd.isna(mme_pre["rna_mean_expression"]))

        # CD24 allowed for R/R B-ALL with explicit safety flag preserved
        cd24_row = summary[summary["gene_symbol"] == "CD24"].iloc[0]
        self.assertTrue(cd24_row["is_cart_surface_target"])
        self.assertIn("granulocyte", cd24_row["safety_flag"])

        # Coordinated CD19 + PAX5 + EBF1 downregulation captured in plasticity summary
        plast = res["lineage_plasticity_df"]
        self.assertFalse(plast.empty)
        self.assertTrue(plast["coordinated_cd19_pax5_ebf1_downregulation"].all())

    def test_donor_aware_aggregation_and_no_cross_cohort_pooling(self):
        # Donor A: 80 cells at 10.0; Donor B: 10 cells at 0.0 -> donor mean must be 5.0 (not 8.89)
        n_a, n_b = 80, 10
        cids = [f"a_{i}" for i in range(n_a)] + [f"b_{i}" for i in range(n_b)]
        expr = pd.DataFrame({"CD19": [10.0] * n_a + [0.0] * n_b}, index=cids)
        meta = pd.DataFrame(
            {
                "donor_id": ["DonorA"] * n_a + ["DonorB"] * n_b,
                "subtype": ["GCB"] * (n_a + n_b),
                "treatment_status": ["pre_treatment"] * (n_a + n_b),
            },
            index=cids,
        )
        res = analyze_lbcl(expression_df=expr, metadata_df=meta, genes=["CD19"])
        row = res["summary_df"].iloc[0]
        self.assertEqual(row["donor_count"], 2)
        self.assertEqual(row["cell_count"], 90)
        self.assertAlmostEqual(row["rna_mean_expression"], 5.0, places=6)

        # Mixing multiple cohorts/platforms in one call must fail fast
        mixed_meta = meta.copy()
        mixed_meta["cohort_id"] = ["Cohort1"] * n_a + ["Cohort2"] * n_b
        with self.assertRaises(ValueError) as ctx:
            analyze_lbcl(expression_df=expr, metadata_df=mixed_meta, genes=["CD19"])
        self.assertIn("Refusing to pool", str(ctx.exception))

    def test_end_to_end_tables_provenance_and_figure_in_tempdir(self):
        genes = ["CD19", "MS4A1", "CD22", "ROR1", "CD79B", "CD24", "CCND1", "BCL6", "PAX5"]

        lbcl_adata = ad.AnnData(
            X=np.array(
                [
                    [8.0, 7.0, 6.0, 2.0, 7.5, 4.0, 1.0, 8.5, 7.5],
                    [6.0, 5.5, 5.0, 1.5, 8.0, 4.0, 1.2, 1.5, 7.0],
                ],
                dtype=float,
            ),
            obs=pd.DataFrame(
                {
                    "donor_id": ["L1", "L2"],
                    "subtype": ["GCB", "ABC"],
                    "treatment_status": ["pre_treatment", "pre_treatment"],
                },
                index=pd.Index(["lc1", "lc2"], dtype=str),
            ),
            var=pd.DataFrame(index=pd.Index(genes, dtype=str)),
        )
        mcl_res = analyze_mcl(
            expression_df=pd.DataFrame(
                [[8.2, 7.2, 6.2, 9.0, 7.8, 3.0, 10.5, 1.0, 7.5]],
                index=["m1"],
                columns=genes,
            ),
            metadata_df=pd.DataFrame(
                {"donor_id": ["M1"], "condition": ["malignant"], "subtype": ["classical_nodal"]},
                index=["m1"],
            ),
            dataset_accession="GSE32018",
            platform_type="bulk",
            genes=genes,
            require_manifest=True,
        )
        lbcl_res = analyze_lbcl(
            adata=lbcl_adata,
            dataset_accession="GSE182434",
            genes=genes,
            require_manifest=True,
        )
        ball_res = analyze_rr_ball(
            expression_df=pd.DataFrame(
                [
                    [9.0, 0.2, 7.5, 3.5, 6.5, 8.0, 0.5, 1.0, 8.0],
                    [1.5, 0.1, 6.8, 3.0, 6.0, 7.5, 0.4, 1.2, 2.0],
                ],
                index=["b1", "b2"],
                columns=genes,
            ),
            metadata_df=pd.DataFrame(
                {"donor_id": ["B1", "B2"], "treatment_status": ["pre_treatment", "relapse"]},
                index=["b1", "b2"],
            ),
            dataset_accession="GSE130116",
            genes=genes,
            require_manifest=True,
        )

        combined = combine_cohort_summaries([lbcl_res, mcl_res, ball_res])
        self.assertEqual(combined["datasets"], ["GSE182434", "GSE32018", "GSE130116"])

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            tables_dir = tmp_path / "tables"
            fig_path = tmp_path / "figures" / "05_disease_target_profiles.png"

            saved = save_disease_analysis_outputs(
                [lbcl_res, mcl_res, ball_res],
                output_tables_dir=tables_dir,
                generate_figure=True,
                figure_path=fig_path,
            )

            self.assertTrue(saved["summary_path"].exists())
            self.assertTrue(saved["donor_metrics_path"].exists())
            self.assertTrue(saved["provenance_path"].exists())
            self.assertTrue(fig_path.exists())
            self.assertEqual(fig_path.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

            prov = json.loads(saved["provenance_path"].read_text(encoding="utf-8"))
            self.assertIn(EVIDENCE_GAP_DISCLAIMER, prov["evidence_gap_disclaimers"])
            self.assertFalse(prov["parameters"]["cross_cohort_pooling"])
            self.assertEqual(prov["datasets"], ["GSE182434", "GSE32018", "GSE130116"])


if __name__ == "__main__":
    unittest.main()
