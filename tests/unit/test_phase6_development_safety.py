"""Unit tests enforcing Phase 6 B-cell development and normal-tissue safety invariants."""

from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd
import yaml

matplotlib.use("Agg")

from src.development_atlas import (
    CANONICAL_BCELL_STAGES,
    UNAVAILABLE_SURFACE_PROTEIN,
    evaluate_gse132509_pediatric_reference,
    profile_bcell_development,
)
from src.safety_immunology import (
    MISSING_PROTEIN_EVIDENCE,
    load_hpa_protein_table,
    profile_normal_tissue_safety,
)
from src.visualize import plot_bcell_development_atlas, plot_safety_and_tme_context


class Phase6DevelopmentSafetyTests(unittest.TestCase):
    """Test strict Phase 6 scope, stratification, donor guards, protein separation, and HPA v26."""

    def _make_dev_adata(
        self,
        *,
        stages: list[str],
        donors: list[str],
        tissues: list[str],
        datasets: list[str],
        ages: list[str],
        with_adt: bool = False,
    ) -> tuple[ad.AnnData, pd.DataFrame | None]:
        n_obs = len(stages)
        X = np.zeros((n_obs, 3), dtype=float)
        X[:, 0] = 2.0  # CD19 detected
        X[:, 1] = np.where(np.arange(n_obs) % 2 == 0, 3.0, 0.0)  # MS4A1 partial
        X[:, 2] = 1.5  # CD22 detected
        obs = pd.DataFrame(
            {
                "bcell_stage": stages,
                "donor_id": donors,
                "tissue_origin": tissues,
                "source_dataset": datasets,
                "age_group": ages,
            },
            index=[f"cell_{i}" for i in range(n_obs)],
        )
        var = pd.DataFrame(index=["CD19", "MS4A1", "CD22"])
        adata = ad.AnnData(X=X, obs=obs, var=var)

        adt_df = None
        if with_adt:
            adt_df = pd.DataFrame(
                {
                    "CD19": np.linspace(1.0, 4.0, n_obs),
                    "MS4A1": np.linspace(0.5, 2.5, n_obs),
                    "CD22": np.linspace(1.2, 3.2, n_obs),
                },
                index=obs.index,
            )
        return adata, adt_df

    def test_missing_stages_preserved_and_non_pooling_of_fetal_bm_and_tonsil(self) -> None:
        adata, _ = self._make_dev_adata(
            stages=[
                "Pro-B",
                "Pro-B",
                "Mature Naive B",
                "Mature Naive B",
                "Germinal Center B",
                "Germinal Center B",
            ],
            donors=["D_BM_1", "D_BM_2", "D_TON_1", "D_TON_2", "D_TON_1", "D_TON_2"],
            tissues=["bone marrow", "bone marrow", "tonsil", "tonsil", "tonsil", "tonsil"],
            datasets=[
                "Jardine_2021",
                "Jardine_2021",
                "King_2021",
                "King_2021",
                "King_2021",
                "King_2021",
            ],
            ages=[
                "fifth LMP month stage",
                "fifth LMP month stage",
                "6-year-old stage",
                "6-year-old stage",
                "6-year-old stage",
                "6-year-old stage",
            ],
        )

        res = profile_bcell_development(adata=adata)
        rna_df = res["rna_summary_df"]

        # Two separate sampled cohorts (fetal BM vs pediatric tonsil), never pooled into one trajectory
        sampled_cohorts = (
            rna_df[rna_df["sampling_status"] == "sampled"][["source_dataset", "tissue_origin", "age_group"]]
            .drop_duplicates()
        )
        self.assertEqual(len(sampled_cohorts), 2)
        # 2 cohorts x 12 canonical stages x 3 approved targets = 72 rows
        self.assertEqual(len(rna_df), 2 * len(CANONICAL_BCELL_STAGES) * 3)

        # Unsampled stages remain explicitly marked as not_sampled_in_dataset with donor_count=0
        unsampled_bm = rna_df[
            (rna_df["source_dataset"] == "Jardine_2021")
            & (rna_df["stage"] == "Germinal Center B")
        ]
        self.assertEqual(len(unsampled_bm), 3)
        self.assertTrue((unsampled_bm["sampling_status"] == "not_sampled_in_dataset").all())
        self.assertTrue((unsampled_bm["donor_count"] == 0).all())

        unsampled_tonsil = rna_df[
            (rna_df["source_dataset"] == "King_2021") & (rna_df["stage"] == "Pro-B")
        ]
        self.assertEqual(len(unsampled_tonsil), 3)
        self.assertTrue((unsampled_tonsil["sampling_status"] == "not_sampled_in_dataset").all())
        self.assertTrue((unsampled_tonsil["donor_count"] == 0).all())

    def test_missing_donors_fail_fast_and_single_pooled_donor_guard(self) -> None:
        # Missing donor column must raise ValueError
        adata_no_donor, _ = self._make_dev_adata(
            stages=["Pro-B", "Mature Naive B"],
            donors=["D1", "D2"],
            tissues=["bone marrow", "bone marrow"],
            datasets=["Jardine_2021", "Jardine_2021"],
            ages=["fetal", "fetal"],
        )
        adata_no_donor.obs = adata_no_donor.obs.drop(columns=["donor_id"])
        with self.assertRaises(ValueError):
            profile_bcell_development(adata=adata_no_donor)

        # Single donor or "pooled" donor must NOT be marked as population-level estimate
        adata_pooled, _ = self._make_dev_adata(
            stages=["Pro-B", "Pro-B", "Mature Naive B", "Mature Naive B"],
            donors=["pooled", "pooled", "SINGLE_DONOR", "SINGLE_DONOR"],
            tissues=["bone marrow", "bone marrow", "tonsil", "tonsil"],
            datasets=["Jardine_2021", "Jardine_2021", "GSE182434_Normal", "GSE182434_Normal"],
            ages=["fifth LMP month stage", "fifth LMP month stage", "adult", "adult"],
        )
        res = profile_bcell_development(adata=adata_pooled)
        rna_df = res["rna_summary_df"]
        sampled = rna_df[rna_df["sampling_status"] == "sampled"]
        self.assertFalse(sampled.empty)
        self.assertTrue((sampled["single_donor_warning"] == True).all())  # noqa: E712
        self.assertTrue((sampled["population_level_estimate_permitted"] == False).all())  # noqa: E712
        self.assertTrue(
            (sampled["statistical_estimate_scope"] == "single_donor_or_pooled_descriptive_only").all()
        )

    def test_surface_protein_never_inferred_from_literature_and_adt_kept_separate(self) -> None:
        adata, adt_df = self._make_dev_adata(
            stages=["Pro-B", "Pro-B", "Mature Naive B", "Mature Naive B"],
            donors=["D1", "D2", "D1", "D2"],
            tissues=["bone marrow", "bone marrow", "bone marrow", "bone marrow"],
            datasets=["TestADT", "TestADT", "TestADT", "TestADT"],
            ages=["adult", "adult", "adult", "adult"],
            with_adt=True,
        )

        # Case 1: Only literature annotations passed, NO measured ADT -> must stay unavailable_in_dataset
        lit_annotations = {
            ("Pro-B", "CD19"): "Canonical lineage marker (lit)",
            ("Mature Naive B", "CD19"): "Canonical lineage marker (lit)",
        }
        res_no_adt = profile_bcell_development(
            adata=adata,
            surface_protein_df=None,
            surface_protein_annotations=lit_annotations,
        )
        prot_no_adt = res_no_adt["protein_summary_df"]
        sampled_no_adt = prot_no_adt[prot_no_adt["sampling_status"] == "sampled"]
        self.assertTrue((sampled_no_adt["measured_protein_available"] == False).all())  # noqa: E712
        self.assertTrue((sampled_no_adt["surface_protein_source"] == UNAVAILABLE_SURFACE_PROTEIN).all())
        self.assertTrue((sampled_no_adt["surface_protein_abundance"] == UNAVAILABLE_SURFACE_PROTEIN).all())

        # Case 2: Actual CITE-seq ADT passed -> protein_summary_df populated strictly separately
        res_with_adt = profile_bcell_development(
            adata=adata,
            surface_protein_df=adt_df,
            surface_protein_annotations=lit_annotations,
        )
        rna_df = res_with_adt["rna_summary_df"]
        prot_df = res_with_adt["protein_summary_df"]
        sampled_prot = prot_df[prot_df["sampling_status"] == "sampled"]
        self.assertTrue((sampled_prot["measured_protein_available"] == True).all())  # noqa: E712
        self.assertTrue((sampled_prot["surface_protein_source"] == "cite_seq_adt").all())
        self.assertTrue(pd.to_numeric(sampled_prot["surface_protein_abundance"], errors="coerce").notna().all())
        self.assertNotIn("surface_protein_abundance", rna_df.columns)

    def test_normal_tissue_safety_missing_protein_cell_types_and_hpa_release(self) -> None:
        gtex_df = pd.DataFrame(
            [
                {"tissue": "brain_cortex", "gene_symbol": "CD19", "tpm": 0.1, "rna_source_database": "GTEx_v10"},
                {"tissue": "brain_cortex", "gene_symbol": "MS4A1", "tpm": 0.05, "rna_source_database": "GTEx_v10"},
                {"tissue": "brain_cortex", "gene_symbol": "CD22", "tpm": 0.2, "rna_source_database": "GTEx_v10"},
                {"tissue": "spleen", "gene_symbol": "CD19", "tpm": 45.0, "rna_source_database": "GTEx_v10"},
                {"tissue": "spleen", "gene_symbol": "MS4A1", "tpm": 120.0, "rna_source_database": "GTEx_v10"},
                {"tissue": "spleen", "gene_symbol": "CD22", "tpm": 80.0, "rna_source_database": "GTEx_v10"},
            ]
        )
        hpa_df = load_hpa_protein_table(
            pd.DataFrame(
                [
                    {
                        "tissue": "cerebral_cortex",
                        "cell_type": "Endothelial cells",
                        "gene_symbol": "CD19",
                        "protein_level": "not detected",
                        "reliability": "enhanced",
                        "source_release": "HPA_v26",
                    },
                    {
                        "tissue": "spleen",
                        "cell_type": "Cells in white pulp",
                        "gene_symbol": "MS4A1",
                        "protein_level": "high",
                        "reliability": "enhanced",
                        "source_release": "HPA_v26",
                    },
                    # Intentionally omit CD22/MS4A1 in brain_cortex and CD19/CD22 in spleen
                ]
            )
        )

        # Retired alternative targets must be rejected
        with self.assertRaises(ValueError):
            profile_normal_tissue_safety(targets=["CD19", "CD79B"], gtex_df=gtex_df, hpa_df=hpa_df)

        res = profile_normal_tissue_safety(
            targets=["CD19", "MS4A1", "CD22"],
            gtex_df=gtex_df,
            hpa_df=hpa_df,
            tissues=["brain_cortex", "spleen"],
        )
        rna_df = res["rna_safety_df"]
        prot_df = res["protein_safety_df"]
        combined_df = res["safety_df"]

        self.assertEqual(len(rna_df), 6)
        self.assertTrue((rna_df["rna_source_database"] == "GTEx_v10").all())
        self.assertEqual(len(prot_df), 6)
        self.assertTrue((prot_df["hpa_source_release"] == "HPA_v26").all())

        # Alias mapping cerebral_cortex -> brain_cortex preserved CD19 cell type
        cd19_brain = prot_df[(prot_df["tissue"] == "brain_cortex") & (prot_df["target_symbol"] == "CD19")]
        self.assertEqual(cd19_brain.iloc[0]["cell_type"], "Endothelial cells")
        self.assertEqual(cd19_brain.iloc[0]["missing_data_status"], "measured")

        # Missing protein rows must never imply safety
        missing_rows = combined_df[combined_df["missing_data_status"] == MISSING_PROTEIN_EVIDENCE]
        self.assertFalse(missing_rows.empty)
        self.assertTrue((missing_rows["safety_inferred_from_missing_protein"] == False).all())  # noqa: E712

    def test_gse132509_evaluation_keeps_healthy_and_leukemia_separate(self) -> None:
        eval_df = evaluate_gse132509_pediatric_reference()
        self.assertEqual(len(eval_df), 2)
        groups = set(eval_df["cohort_fraction"])
        self.assertEqual(groups, {"healthy_pediatric_PBMMC_controls", "pediatric_ALL_diagnosis_samples"})
        leukemia_row = eval_df[eval_df["cohort_fraction"] == "pediatric_ALL_diagnosis_samples"].iloc[0]
        healthy_row = eval_df[eval_df["cohort_fraction"] == "healthy_pediatric_PBMMC_controls"].iloc[0]
        self.assertFalse(bool(leukemia_row["eligible_for_active_trajectory"]))
        self.assertEqual(bool(healthy_row["eligible_for_active_trajectory"]), str(healthy_row["inclusion_status"]) == "included")
        self.assertTrue((eval_df["paired_relapse_validation_cohort"] == False).all())  # noqa: E712

    def test_separated_rna_and_protein_figures_render(self) -> None:
        dev_summary_df = pd.DataFrame(
            [
                {
                    "source_dataset": "Jardine_2021",
                    "tissue_origin": "bone marrow",
                    "anatomical_compartment": "bone_marrow",
                    "age_group": "fifth LMP month stage",
                    "stage": "Pro-B",
                    "stage_order": 0,
                    "sampling_status": "sampled",
                    "gene_symbol": "CD19",
                    "target_tier": "primary",
                    "donor_count": 1,
                    "single_donor_warning": True,
                    "population_level_estimate_permitted": False,
                    "rna_mean_expression": 1.8,
                    "rna_pct_expressing": 65.0,
                    "measured_protein_available": False,
                    "surface_protein_source": UNAVAILABLE_SURFACE_PROTEIN,
                    "surface_protein_abundance": UNAVAILABLE_SURFACE_PROTEIN,
                },
                {
                    "source_dataset": "King_2021",
                    "tissue_origin": "tonsil",
                    "anatomical_compartment": "secondary_lymphoid",
                    "age_group": "6-year-old stage",
                    "stage": "Mature Naive B",
                    "stage_order": 6,
                    "sampling_status": "sampled",
                    "gene_symbol": "MS4A1",
                    "target_tier": "primary",
                    "donor_count": 3,
                    "single_donor_warning": False,
                    "population_level_estimate_permitted": True,
                    "rna_mean_expression": 2.4,
                    "rna_pct_expressing": 85.0,
                    "measured_protein_available": False,
                    "surface_protein_source": UNAVAILABLE_SURFACE_PROTEIN,
                    "surface_protein_abundance": UNAVAILABLE_SURFACE_PROTEIN,
                },
            ]
        )
        safety_df = pd.DataFrame(
            [
                {
                    "target_symbol": "CD19",
                    "tissue": "spleen",
                    "gtex_rna_status": "measured",
                    "gtex_rna_tpm": 40.0,
                    "hpa_protein_status": "measured",
                    "hpa_protein_level": "medium",
                    "hpa_source_release": "HPA_v26",
                    "non_bcell_liability_flag": False,
                    "missing_data_status": "measured",
                },
                {
                    "target_symbol": "CD22",
                    "tissue": "brain_cortex",
                    "gtex_rna_status": "measured",
                    "gtex_rna_tpm": 0.2,
                    "hpa_protein_status": MISSING_PROTEIN_EVIDENCE,
                    "hpa_protein_level": MISSING_PROTEIN_EVIDENCE,
                    "hpa_source_release": "HPA_v26",
                    "non_bcell_liability_flag": False,
                    "missing_data_status": MISSING_PROTEIN_EVIDENCE,
                },
            ]
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            fig1 = plot_bcell_development_atlas(
                dev_summary_df,
                output_path=Path(tmpdir) / "dev.png",
            )
            fig2 = plot_safety_and_tme_context(
                safety_df,
                output_path=Path(tmpdir) / "safety.png",
            )
            self.assertTrue(fig1.exists())
            self.assertTrue(fig2.exists())


if __name__ == "__main__":
    unittest.main()
