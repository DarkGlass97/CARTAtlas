"""Deterministic offline unit tests for Stage 5B measurement-aware figure preparation and plotting."""

from __future__ import annotations

import inspect
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.visualize import (  # noqa: E402
    plot_bcell_development_atlas,
    plot_safety_and_tme_context,
    prepare_measured_bcell_development_panels,
    prepare_measured_safety_panels,
)


def _sample_dev_df() -> pd.DataFrame:
    rows = [
        # Jardine: measured RNA + measured ADT
        {
            "source_dataset": "Jardine_2021_Fetal_BM",
            "tissue_origin": "bone_marrow",
            "anatomical_compartment": "bone_marrow",
            "age_group": "fifth LMP month stage",
            "sorting_fraction": "not_applicable",
            "stage": "Pro-B",
            "stage_order": 2,
            "sampling_status": "sampled",
            "gene_symbol": "CD19",
            "target_tier": "primary_reference",
            "donor_count": 1,
            "single_donor_warning": True,
            "rna_mean_expression": 1.4,
            "rna_pct_expressing": 45.0,
            "surface_protein_source": "cite_seq_adt",
            "surface_protein_abundance": 5.4,
        },
        # King: measured RNA ONLY, no ADT
        {
            "source_dataset": "King_2021_Tonsil",
            "tissue_origin": "tonsil",
            "anatomical_compartment": "secondary_lymphoid",
            "age_group": "6-year-old stage",
            "sorting_fraction": "Total",
            "stage": "Mature Naive B",
            "stage_order": 7,
            "sampling_status": "sampled",
            "gene_symbol": "CD19",
            "target_tier": "primary_reference",
            "donor_count": 3,
            "single_donor_warning": False,
            "rna_mean_expression": 2.1,
            "rna_pct_expressing": 75.0,
            "surface_protein_source": "unavailable_in_dataset",
            "surface_protein_abundance": "unavailable_in_dataset",
        },
        # Unsampled canonical stage: must be excluded from both panels
        {
            "source_dataset": "Jardine_2021_Fetal_BM",
            "tissue_origin": "not_sampled_in_dataset",
            "anatomical_compartment": "bone_marrow",
            "age_group": "fifth LMP month stage",
            "sorting_fraction": "not_applicable",
            "stage": "Pre-BI",
            "stage_order": 3,
            "sampling_status": "not_sampled_in_dataset",
            "gene_symbol": "CD19",
            "target_tier": "primary_reference",
            "donor_count": 0,
            "single_donor_warning": False,
            "rna_mean_expression": np.nan,
            "rna_pct_expressing": np.nan,
            "surface_protein_source": "unavailable_in_dataset",
            "surface_protein_abundance": "unavailable_in_dataset",
        },
    ]
    return pd.DataFrame(rows)


def _sample_safety_df() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "target_symbol": "CD19",
                "tissue": "spleen",
                "gtex_rna_status": "measured",
                "gtex_rna_tpm": 182.87,
                "hpa_protein_status": "measured",
                "hpa_protein_level": "high",
                "hpa_source_release": "HPA_v26",
                "hpa_reliability": "enhanced",
                "non_bcell_liability_flag": False,
            },
            {
                "target_symbol": "CD19",
                "tissue": "whole_blood",
                "gtex_rna_status": "measured",
                "gtex_rna_tpm": 8.70,
                "hpa_protein_status": "missing_protein_evidence",
                "hpa_protein_level": "missing_protein_evidence",
                "hpa_source_release": "HPA_v26",
                "hpa_reliability": "missing_protein_evidence",
                "non_bcell_liability_flag": False,
            },
            {
                "target_symbol": "CD19",
                "tissue": "lymph_node",
                "gtex_rna_status": "tissue_not_sampled",
                "gtex_rna_tpm": np.nan,
                "hpa_protein_status": "measured",
                "hpa_protein_level": "high",
                "hpa_source_release": "HPA_v26",
                "hpa_reliability": "enhanced",
                "non_bcell_liability_flag": False,
            },
        ]
    )


class TestStage5BMeasurementAwareFigures(unittest.TestCase):
    """Verify no unmeasured data, N/S, Miss, or zero-imputed placeholders enter final figures."""

    def test_development_atlas_excludes_unsampled_and_non_adt_cohorts(self) -> None:
        df = _sample_dev_df()
        rna_df, adt_df, _ = prepare_measured_bcell_development_panels(df)

        self.assertEqual(len(rna_df), 2)
        self.assertNotIn("Pre-BI", set(rna_df["stage"]))
        self.assertEqual(set(rna_df["source_dataset"]), {"Jardine_2021_Fetal_BM", "King_2021_Tonsil"})

        self.assertEqual(len(adt_df), 1)
        self.assertEqual(set(adt_df["source_dataset"]), {"Jardine_2021_Fetal_BM"})
        self.assertNotIn("King_2021_Tonsil", set(adt_df["source_dataset"]))

        src = inspect.getsource(plot_bcell_development_atlas)
        self.assertNotIn("Not\\nmeas.", src)
        self.assertNotIn('"N/S"', src)

    def test_development_atlas_omits_adt_panel_when_rna_only(self) -> None:
        df = _sample_dev_df()
        rna_only_df = df[df["source_dataset"] == "King_2021_Tonsil"].copy()
        with tempfile.TemporaryDirectory() as tmpdir:
            out_png = plot_bcell_development_atlas(rna_only_df, output_path=Path(tmpdir) / "rna_only.png")
            self.assertTrue(out_png.exists())

    def test_safety_panels_exclude_unsampled_gtex_and_missing_hpa_protein(self) -> None:
        df = _sample_safety_df()
        rna_meas, prot_meas = prepare_measured_safety_panels(df)

        self.assertEqual(sorted(rna_meas["tissue"].unique()), ["spleen", "whole_blood"])
        self.assertNotIn("lymph_node", set(rna_meas["tissue"]))

        self.assertEqual(sorted(prot_meas["tissue"].unique()), ["lymph_node", "spleen"])
        self.assertNotIn("whole_blood", set(prot_meas["tissue"]))

        src = inspect.getsource(plot_safety_and_tme_context)
        self.assertNotIn('"N/S"', src)
        self.assertNotIn('"Miss"', src)

        with tempfile.TemporaryDirectory() as tmpdir:
            # Render combined (both active panels) and RNA-only fallback
            both_png = plot_safety_and_tme_context(df, output_path=Path(tmpdir) / "both.png")
            self.assertTrue(both_png.exists())

            gtex_only = df[df["tissue"] == "whole_blood"].copy()
            gtex_only_png = plot_safety_and_tme_context(gtex_only, output_path=Path(tmpdir) / "gtex_only.png")
            self.assertTrue(gtex_only_png.exists())

    def test_real_stage5b_source_tables_yield_exact_measured_panel_counts(self) -> None:
        t_dir = PROJECT_ROOT / "results" / "tables"
        dev_rna_path = t_dir / "phase6_bcell_development_rna_summary.csv"
        dev_prot_path = t_dir / "phase6_bcell_development_protein_summary.csv"
        safety_path = t_dir / "phase6_safety_normal_tissue_profile.csv"
        if not (dev_rna_path.exists() and dev_prot_path.exists() and safety_path.exists()):
            self.skipTest("Repo Phase 6 tables absent.")

        dev_df = pd.read_csv(dev_rna_path)
        prot_df = pd.read_csv(dev_prot_path)
        merge_cols = [
            "source_dataset",
            "tissue_origin",
            "anatomical_compartment",
            "age_group",
            "sorting_fraction",
            "stage",
            "sampling_status",
            "gene_symbol",
        ]
        merged = dev_df.merge(
            prot_df[merge_cols + ["surface_protein_abundance", "surface_protein_source"]],
            on=merge_cols,
            how="left",
        )
        rna_panel, adt_panel, _ = prepare_measured_bcell_development_panels(merged)
        rna_strata = rna_panel[
            ["source_dataset", "tissue_origin", "age_group", "sorting_fraction", "stage"]
        ].drop_duplicates()
        adt_strata = adt_panel[
            ["source_dataset", "tissue_origin", "age_group", "sorting_fraction", "stage"]
        ].drop_duplicates()
        self.assertEqual(len(rna_strata), 44)
        self.assertEqual(len(adt_strata), 3)
        self.assertEqual(set(adt_strata["source_dataset"]), {"Jardine_2021_Fetal_BM"})

        safety_df = pd.read_csv(safety_path)
        s_rna, s_prot = prepare_measured_safety_panels(safety_df)
        self.assertEqual(s_rna["tissue"].nunique(), 9)
        self.assertEqual(s_prot["tissue"].nunique(), 49)


if __name__ == "__main__":
    unittest.main()
