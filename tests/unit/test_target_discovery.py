"""Deterministic offline unit tests for Phase 4 (src/target_discovery.py and Figure 6)."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.disease_analysis import analyze_lbcl, analyze_mcl, analyze_rr_ball  # noqa: E402
from src.provenance import EVIDENCE_GAP_DISCLAIMER  # noqa: E402
from src.target_discovery import (  # noqa: E402
    EVIDENCE_DIMENSION_KEYS,
    FORBIDDEN_COMPOSITE_KEYS,
    MISSING_PROTEIN_EVIDENCE,
    evaluate_all_diseases,
    evaluate_disease_targets,
    evaluate_single_target,
    export_target_evidence_matrix,
)
from src.visualize import plot_target_evidence_matrix  # noqa: E402


class TestTargetDiscoveryFramework(unittest.TestCase):
    """Offline tests for 10-dimension non-composite CAR-T surface target evaluation."""

    def test_all_10_dimensions_present_and_no_composite_score(self):
        res = evaluate_all_diseases()
        self.assertEqual(res["diseases"], ["LBCL", "MCL", "R/R B-ALL"])
        # 10 targets in LBCL + 10 in MCL + 11 in R/R B-ALL = 31 records
        self.assertEqual(len(res["records"]), 31)

        matrix_df = res["matrix_df"]
        self.assertEqual(len(matrix_df), 31)

        for dim_key in EVIDENCE_DIMENSION_KEYS:
            self.assertIn(dim_key, matrix_df.columns)
            for rec in res["records"]:
                self.assertIn(dim_key, rec)
                self.assertFalse(rec["rna_proves_surface_density"])
                self.assertFalse(rec["clinical_recommendation"])

        # Assert zero composite/total/weighted score columns or keys anywhere
        self.assertEqual(FORBIDDEN_COMPOSITE_KEYS.intersection(set(matrix_df.columns)), set())
        for rec in res["records"]:
            self.assertEqual(FORBIDDEN_COMPOSITE_KEYS.intersection(set(rec.keys())), set())

        # Plotting must reject any DataFrame containing a composite score column
        bad_df = matrix_df.copy()
        bad_df["composite_score"] = 1.0
        with tempfile.TemporaryDirectory() as tmpdir:
            with self.assertRaises(ValueError):
                plot_target_evidence_matrix(bad_df, output_path=Path(tmpdir) / "bad.png")

    def test_rejects_intracellular_and_diagnostic_markers(self):
        for non_target in ("CCND1", "SOX11", "PAX5", "CD5", "BCL6", "UNKNOWN_SYMBOL"):
            with self.subTest(symbol=non_target):
                with self.assertRaises(ValueError):
                    evaluate_single_target(non_target, "MCL")

    def test_cd24_evaluated_for_rr_ball_and_excluded_for_lbcl_mcl(self):
        cd24_ball = evaluate_single_target("CD24", "R/R B-ALL")
        self.assertEqual(cd24_ball["disease"], "R/R B-ALL")
        self.assertIn("granulocyte", cd24_ball["dim10_safety_limitations"]["safety_flag"])

        for bad_disease in ("LBCL", "MCL"):
            with self.subTest(disease=bad_disease):
                with self.assertRaises(ValueError):
                    evaluate_single_target("CD24", bad_disease)

        lbcl_eval = evaluate_disease_targets("LBCL")
        self.assertNotIn("CD24", set(lbcl_eval["matrix_df"]["target_symbol"]))
        self.assertEqual([x["gene_symbol"] for x in lbcl_eval["excluded_targets"]], ["CD24"])

        mcl_eval = evaluate_disease_targets("MCL")
        self.assertNotIn("CD24", set(mcl_eval["matrix_df"]["target_symbol"]))
        self.assertEqual([x["gene_symbol"] for x in mcl_eval["excluded_targets"]], ["CD24"])

    def test_missing_protein_evidence_never_inferred_from_high_rna(self):
        # Supply very high RNA expression for CD19 & CD22 without any protein evidence
        expr = pd.DataFrame({"CD19": [14.0, 15.0], "CD22": [13.5, 14.5]}, index=["c1", "c2"])
        meta = pd.DataFrame(
            {"donor_id": ["D1", "D2"], "subtype": ["GCB", "GCB"], "treatment_status": ["pre_treatment", "pre_treatment"]},
            index=["c1", "c2"],
        )
        lbcl = analyze_lbcl(expression_df=expr, metadata_df=meta, genes=["CD19", "CD22"])

        cd19_no_prot = evaluate_single_target(
            "CD19",
            "LBCL",
            disease_summary_df=lbcl["summary_df"],
            disease_donor_metrics_df=lbcl["donor_metrics_df"],
        )
        self.assertGreater(cd19_no_prot["dim01_disease_rna_expression"]["mean_expression"], 10.0)
        self.assertEqual(
            cd19_no_prot["dim05_protein_level_evidence"]["status"],
            MISSING_PROTEIN_EVIDENCE,
        )
        self.assertEqual(
            cd19_no_prot["dim05_protein_level_evidence"]["summary"],
            MISSING_PROTEIN_EVIDENCE,
        )
        self.assertFalse(cd19_no_prot["dim05_protein_level_evidence"]["imputed_from_rna"])

        # Explicit protein evidence provided only for CD19 -> CD22 remains missing_protein_evidence
        prot_dict = {"CD19": {"source": "HPA_IHC", "staining": "high"}}
        cd19_with_prot = evaluate_single_target(
            "CD19",
            "LBCL",
            disease_summary_df=lbcl["summary_df"],
            disease_donor_metrics_df=lbcl["donor_metrics_df"],
            protein_evidence=prot_dict,
        )
        cd22_without_prot = evaluate_single_target(
            "CD22",
            "LBCL",
            disease_summary_df=lbcl["summary_df"],
            disease_donor_metrics_df=lbcl["donor_metrics_df"],
            protein_evidence=prot_dict,
        )
        self.assertEqual(cd19_with_prot["dim05_protein_level_evidence"]["status"], "available")
        self.assertEqual(cd22_without_prot["dim05_protein_level_evidence"]["status"], MISSING_PROTEIN_EVIDENCE)

    def test_integrates_phase2_atlas_and_phase3_disease_metrics(self):
        # Synthetic LBCL data across GCB and ABC subtypes
        expr = pd.DataFrame(
            {
                "CD19": [8.0, 10.0, 4.0, 6.0],
                "CD79B": [5.0, 5.5, 9.0, 9.5],
            },
            index=["c1", "c2", "c3", "c4"],
        )
        meta = pd.DataFrame(
            {
                "donor_id": ["P1", "P2", "P3", "P4"],
                "subtype": ["GCB", "GCB", "ABC", "ABC"],
                "treatment_status": ["pre_treatment"] * 4,
            },
            index=["c1", "c2", "c3", "c4"],
        )
        lbcl = analyze_lbcl(expression_df=expr, metadata_df=meta, genes=["CD19", "CD79B"])

        atlas_summary = pd.DataFrame(
            [
                {
                    "stage": "Pro-B",
                    "sampling_status": "sampled",
                    "gene_symbol": "CD79B",
                    "gene_presence_status": "measured",
                    "rna_mean_expression": 2.0,
                    "surface_protein_source": "unavailable_in_dataset",
                    "surface_protein_abundance": "unavailable_in_dataset",
                },
                {
                    "stage": "Mature Naive B",
                    "sampling_status": "sampled",
                    "gene_symbol": "CD79B",
                    "gene_presence_status": "measured",
                    "rna_mean_expression": 7.5,
                    "surface_protein_source": "unavailable_in_dataset",
                    "surface_protein_abundance": "unavailable_in_dataset",
                },
                {
                    "stage": "Germinal Center B",
                    "sampling_status": "not_sampled_in_dataset",
                    "gene_symbol": "CD79B",
                    "gene_presence_status": "not_evaluated_unsampled_stage",
                    "rna_mean_expression": float("nan"),
                    "surface_protein_source": "unavailable_in_dataset",
                    "surface_protein_abundance": "unavailable_in_dataset",
                },
            ]
        )

        rec = evaluate_single_target(
            "CD79B",
            "LBCL",
            disease_summary_df=lbcl["summary_df"],
            disease_donor_metrics_df=lbcl["donor_metrics_df"],
            disease_differential_df=lbcl["differential_df"],
            atlas_summary_df=atlas_summary,
        )
        self.assertEqual(rec["dim01_disease_rna_expression"]["donor_count"], 4)
        self.assertAlmostEqual(rec["dim01_disease_rna_expression"]["mean_expression"], 7.25)
        self.assertEqual(rec["dim02_normal_bcell_development"]["peak_sampled_stage"], "Mature Naive B")
        self.assertEqual(rec["dim02_normal_bcell_development"]["unsampled_stages"], ["Germinal Center B"])
        self.assertEqual(rec["dim04_tumor_heterogeneity"]["n_donors"], 4)
        self.assertGreater(rec["dim04_tumor_heterogeneity"]["inter_donor_cv"], 0.0)
        self.assertAlmostEqual(rec["dim04_tumor_heterogeneity"]["intra_subtype_mean_range"], 4.0)

    def test_end_to_end_csv_json_provenance_and_figure_in_tempdir(self):
        lbcl = analyze_lbcl(
            expression_df=pd.DataFrame({"CD19": [8.0, 7.0], "CD79B": [6.0, 8.5]}, index=["l1", "l2"]),
            metadata_df=pd.DataFrame({"donor_id": ["L1", "L2"], "subtype": ["GCB", "ABC"]}, index=["l1", "l2"]),
            genes=["CD19", "CD79B"],
        )
        mcl = analyze_mcl(
            expression_df=pd.DataFrame({"CD19": [8.5, 8.0], "ROR1": [9.0, 8.5]}, index=["m1", "m2"]),
            metadata_df=pd.DataFrame({"donor_id": ["M1", "M2"], "condition": ["malignant", "malignant"]}, index=["m1", "m2"]),
            genes=["CD19", "ROR1"],
        )
        ball = analyze_rr_ball(
            expression_df=pd.DataFrame({"CD19": [9.0, 2.0], "CD24": [8.0, 7.5]}, index=["b1", "b2"]),
            metadata_df=pd.DataFrame({"donor_id": ["B1", "B2"], "treatment_status": ["pre_treatment", "relapse"]}, index=["b1", "b2"]),
            genes=["CD19", "CD24"],
        )

        combined_summary = pd.concat([lbcl["summary_df"], mcl["summary_df"], ball["summary_df"]], ignore_index=True)
        combined_donor = pd.concat([lbcl["donor_metrics_df"], mcl["donor_metrics_df"], ball["donor_metrics_df"]], ignore_index=True)

        eval_res = evaluate_all_diseases(
            disease_summary_df=combined_summary,
            disease_donor_metrics_df=combined_donor,
            protein_evidence={"CD19": {"source": "UniProt_Topology"}},
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            tables_dir = tmp_path / "tables"
            fig_path = tmp_path / "figures" / "06_target_discovery_matrix.png"

            exported = export_target_evidence_matrix(
                eval_res,
                output_tables_dir=tables_dir,
                dataset_accessions=["GSE182434", "GSE32018", "GSE130116"],
                generate_figure=True,
                figure_path=fig_path,
            )

            self.assertTrue(exported["csv_path"].exists())
            self.assertTrue(exported["json_path"].exists())
            self.assertTrue(exported["provenance_path"].exists())
            self.assertTrue(fig_path.exists())
            self.assertEqual(fig_path.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

            csv_loaded = pd.read_csv(exported["csv_path"])
            self.assertEqual(len(csv_loaded), 31)
            self.assertEqual(FORBIDDEN_COMPOSITE_KEYS.intersection(set(csv_loaded.columns)), set())

            json_loaded = json.loads(exported["json_path"].read_text(encoding="utf-8"))
            self.assertTrue(json_loaded["composite_scoring_disabled"])
            self.assertFalse(json_loaded["rna_proves_surface_density"])
            self.assertFalse(json_loaded["clinical_recommendation"])
            self.assertIn(EVIDENCE_GAP_DISCLAIMER, json_loaded["disclaimers"])

            prov_loaded = json.loads(exported["provenance_path"].read_text(encoding="utf-8"))
            self.assertIn(EVIDENCE_GAP_DISCLAIMER, prov_loaded["evidence_gap_disclaimers"])
            self.assertTrue(prov_loaded["parameters"]["composite_scoring_disabled"])


if __name__ == "__main__":
    unittest.main()
