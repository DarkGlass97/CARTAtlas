"""Deterministic offline unit tests for Phase 7 (src/safety_immunology.py and Figure 9)."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.provenance import EVIDENCE_GAP_DISCLAIMER  # noqa: E402
from src.safety_immunology import (  # noqa: E402
    ALLOWED_ENGINEERING_EVIDENCE_TIERS,
    MISSING_PROTEIN_EVIDENCE,
    SAFETY_CAVEAT_FLAGS,
    TISSUE_NOT_SAMPLED,
    analyze_tme_context,
    build_cart_engineering_context,
    profile_normal_tissue_safety,
    save_safety_immunology_outputs,
    validate_engineering_evidence_tier,
)


class TestSafetyAndTMEContext(unittest.TestCase):
    """Offline tests for normal-tissue safety profiling, TME scoring, and CAR-T engineering context."""

    def test_rejects_intracellular_markers_and_enforces_cd24_restriction(self):
        for bad_marker in ("CCND1", "SOX11", "PAX5", "CD5", "UNKNOWN"):
            with self.subTest(marker=bad_marker):
                with self.assertRaises(ValueError):
                    profile_normal_tissue_safety(targets=[bad_marker])

        for restricted_dis in ("LBCL", "MCL"):
            with self.assertRaises(ValueError):
                profile_normal_tissue_safety(targets=["CD24"], disease=restricted_dis)

        ball_cd24 = profile_normal_tissue_safety(targets=["CD24"], disease="R/R B-ALL")
        self.assertTrue((ball_cd24["safety_df"]["non_bcell_liability_flag"]).all())
        self.assertIn("granulocytes", ball_cd24["safety_df"]["non_bcell_off_tumor_liability"].iloc[0])

    def test_reports_missing_protein_and_unsampled_tissues_with_caveats(self):
        # Provide GTEx RNA (including 0.0 TPM in lung) for 2 tissues only, and HPA protein for 1 tissue only
        gtex_df = pd.DataFrame(
            [
                {"gene_symbol": "CD19", "tissue": "lung", "tpm": 0.0},
                {"gene_symbol": "CD19", "tissue": "spleen", "tpm": 45.0},
                {"gene_symbol": "CD24", "tissue": "lung", "tpm": 12.5},
            ]
        )
        hpa_df = pd.DataFrame(
            [
                {
                    "gene_symbol": "CD19",
                    "tissue": "spleen",
                    "protein_level": "High",
                    "reliability_score": "Enhanced",
                }
            ]
        )

        res = profile_normal_tissue_safety(
            targets=["CD19", "CD24"],
            disease="R/R B-ALL",
            gtex_df=gtex_df,
            hpa_df=hpa_df,
            tissues=["lung", "spleen", "heart_left_ventricle"],
        )
        sdf = res["safety_df"]

        # Unsampled tissue -> tissue_not_sampled with NaN TPM (never 0.0)
        cd19_heart = sdf[(sdf["target_symbol"] == "CD19") & (sdf["tissue"] == "heart_left_ventricle")].iloc[0]
        self.assertEqual(cd19_heart["gtex_rna_status"], TISSUE_NOT_SAMPLED)
        self.assertTrue(pd.isna(cd19_heart["gtex_rna_tpm"]))
        self.assertEqual(cd19_heart["hpa_protein_status"], MISSING_PROTEIN_EVIDENCE)

        # CD19 in lung has 0.0 RNA TPM, but HPA protein is NOT inferred absent -> missing_protein_evidence
        cd19_lung = sdf[(sdf["target_symbol"] == "CD19") & (sdf["tissue"] == "lung")].iloc[0]
        self.assertEqual(cd19_lung["gtex_rna_status"], "measured")
        self.assertEqual(cd19_lung["gtex_rna_tpm"], 0.0)
        self.assertEqual(cd19_lung["hpa_protein_status"], MISSING_PROTEIN_EVIDENCE)
        self.assertEqual(cd19_lung["hpa_protein_level"], MISSING_PROTEIN_EVIDENCE)

        # CD19 in spleen has HPA protein data
        cd19_spleen = sdf[(sdf["target_symbol"] == "CD19") & (sdf["tissue"] == "spleen")].iloc[0]
        self.assertEqual(cd19_spleen["hpa_protein_status"], "measured")
        self.assertEqual(cd19_spleen["hpa_protein_level"], "High")

        # Epistemic safety flags always enforced
        self.assertFalse(sdf["rna_absence_proves_protein_absence"].any())
        self.assertFalse(sdf["clinical_safety_guaranteed"].any())
        for flag in SAFETY_CAVEAT_FLAGS:
            self.assertIn(flag, sdf["caveat_flags"].iloc[0])

    def test_donor_aware_tme_scoring_and_gse184031_tme_only_mode(self):
        # Create unequal cell counts across Donor 1 (10 cells) and Donor 2 (2 cells)
        tme_genes = ["CD3D", "CD8A", "GZMB", "PDCD1", "LAG3", "TOX", "TCF7", "CCR7", "FOXP3", "TGFB1"]
        cids = [f"d1_{i}" for i in range(10)] + [f"d2_{i}" for i in range(2)]
        rows = [[6.0] * len(tme_genes)] * 10 + [[2.0] * len(tme_genes)] * 2
        expr = pd.DataFrame(rows, index=cids, columns=tme_genes)
        meta = pd.DataFrame(
            {
                "donor_id": ["D1"] * 10 + ["D2"] * 2,
                "subtype": ["classical_nodal"] * 12,
                "treatment_status": ["pre_treatment"] * 12,
            },
            index=cids,
        )

        # GSE184031 blocked when tme_only_mode=False
        with self.assertRaises(ValueError) as ctx:
            analyze_tme_context(
                "MCL",
                expression_df=expr,
                metadata_df=meta,
                dataset_accession="GSE184031",
                tme_only_mode=False,
                require_manifest=True,
            )
        self.assertIn("GSE184031", str(ctx.exception))

        # GSE184031 permitted when tme_only_mode=True
        res = analyze_tme_context(
            "MCL",
            expression_df=expr,
            metadata_df=meta,
            dataset_accession="GSE184031",
            tme_only_mode=True,
            require_manifest=True,
        )
        self.assertEqual(res["analytical_role"], "microenvironment_only")
        tme_sum = res["tme_summary_df"]
        self.assertEqual(len(tme_sum), 4)
        self.assertTrue(tme_sum["tme_only_mode"].all())
        self.assertFalse(tme_sum["malignant_bcell_quantification_permitted"].any())

        # Equal donor weight: mean(6.0, 2.0) = 4.0 (cell-pooled would be ~5.33)
        act_row = tme_sum[tme_sum["signature_name"] == "t_cell_activation_cytotoxicity"].iloc[0]
        self.assertEqual(act_row["donor_count"], 2)
        self.assertEqual(act_row["cell_count"], 12)
        self.assertAlmostEqual(act_row["signature_mean"], 4.0, places=6)
        self.assertEqual(act_row["evidence_tier"], "computational_observation")

    def test_strict_separation_of_engineering_evidence_tiers(self):
        eng_df = build_cart_engineering_context()
        self.assertEqual(
            set(eng_df["evidence_tier"].unique()),
            set(ALLOWED_ENGINEERING_EVIDENCE_TIERS),
        )
        self.assertFalse(eng_df["patient_specific_recommendation"].any())
        self.assertFalse(eng_df["simulates_clinical_efficacy"].any())

        for valid_tier in ALLOWED_ENGINEERING_EVIDENCE_TIERS:
            self.assertEqual(validate_engineering_evidence_tier(valid_tier), valid_tier)
        with self.assertRaises(ValueError):
            validate_engineering_evidence_tier("proven_clinical_superiority")

    def test_end_to_end_csv_provenance_and_two_panel_figure_in_tempdir(self):
        gtex_df = pd.DataFrame(
            [
                {"gene_symbol": "CD19", "tissue": "spleen", "tpm": 40.0},
                {"gene_symbol": "CD19", "tissue": "lung", "tpm": 0.5},
                {"gene_symbol": "ROR1", "tissue": "pancreas", "tpm": 3.2},
                {"gene_symbol": "CD24", "tissue": "granulocytes_neutrophils", "tpm": 85.0},
            ]
        )
        hpa_df = pd.DataFrame(
            [
                {"gene_symbol": "CD19", "tissue": "spleen", "protein_level": "High", "reliability_score": "Enhanced"},
                {"gene_symbol": "CD24", "tissue": "granulocytes_neutrophils", "protein_level": "High", "reliability_score": "Supported"},
            ]
        )
        safety_res = profile_normal_tissue_safety(
            targets=["CD19", "MS4A1", "CD22", "ROR1", "CD24"],
            disease="R/R B-ALL",
            gtex_df=gtex_df,
            hpa_df=hpa_df,
            tissues=["spleen", "lung", "pancreas", "granulocytes_neutrophils", "brain_cortex"],
        )

        tme_genes = ["CD3D", "CD8A", "GZMB", "PDCD1", "LAG3", "TCF7", "CCR7", "FOXP3", "TGFB1"]
        tme_expr = pd.DataFrame(
            [
                [5.0, 4.5, 4.0, 6.0, 5.5, 2.0, 2.2, 3.5, 4.0],
                [5.5, 4.8, 4.2, 5.8, 5.2, 2.4, 2.5, 3.2, 3.8],
            ],
            index=["t1", "t2"],
            columns=tme_genes,
        )
        tme_meta = pd.DataFrame(
            {
                "donor_id": ["M1", "M2"],
                "subtype": ["classical_nodal", "classical_nodal"],
                "treatment_status": ["pre_treatment", "pre_treatment"],
            },
            index=["t1", "t2"],
        )
        tme_res = analyze_tme_context(
            "MCL",
            expression_df=tme_expr,
            metadata_df=tme_meta,
            dataset_accession="GSE184031",
            tme_only_mode=True,
            require_manifest=True,
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            tables_dir = tmp_path / "tables"
            fig_path = tmp_path / "figures" / "09_safety_and_tme_context.png"

            saved = save_safety_immunology_outputs(
                safety_result=safety_res,
                tme_result=tme_res,
                output_tables_dir=tables_dir,
                generate_figure=True,
                figure_path=fig_path,
            )

            self.assertTrue(saved["safety_path"].exists())
            self.assertTrue(saved["tme_path"].exists())
            self.assertTrue(saved["provenance_path"].exists())
            self.assertTrue(fig_path.exists())
            self.assertEqual(fig_path.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

            tme_loaded = pd.read_csv(saved["tme_path"])
            self.assertEqual(
                set(tme_loaded["record_type"].unique()),
                {"tme_signature_summary", "cart_engineering_strategy"},
            )

            prov = json.loads(saved["provenance_path"].read_text(encoding="utf-8"))
            self.assertIn(EVIDENCE_GAP_DISCLAIMER, prov["evidence_gap_disclaimers"])
            for flag in SAFETY_CAVEAT_FLAGS:
                self.assertIn(flag, prov["evidence_gap_disclaimers"])


if __name__ == "__main__":
    unittest.main()
