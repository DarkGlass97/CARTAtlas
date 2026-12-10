"""Deterministic offline tests covering Stage 4 audit remediations and secondary-target gating."""

from __future__ import annotations

import inspect
from pathlib import Path
import sys
import tempfile
import unittest

import anndata as ad
import matplotlib
import numpy as np
import pandas as pd
import scipy.sparse as sp

matplotlib.use("Agg")

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import src.coexpression as coexp_mod  # noqa: E402
import src.development_atlas as dev_mod  # noqa: E402
import src.generate_report as rep_mod  # noqa: E402
import src.statistics as stat_mod  # noqa: E402
import src.visualize as viz_mod  # noqa: E402
from src.coexpression import analyze_sequencing_depth_sensitivity  # noqa: E402
from src.development_atlas import (  # noqa: E402
    _build_king_stage_stratified_paired_table,
    _summarize_rna_donor_and_dataset,
)
from src.stage4_complementary_analysis import load_eligible_secondary_pairs  # noqa: E402
from src.visualize import plot_bcell_development_atlas, plot_phase8_disease_profiles  # noqa: E402


class TestStage4Remediation(unittest.TestCase):
    """Verify audit fixes CRIT-01..03, HIGH-01..05, F-02, F-04, and Stage 3 eligibility gating."""

    def test_crit01_phases4_and_5_wire_reconstructed_h5ads_and_validate_contract(self) -> None:
        src_p4 = inspect.getsource(stat_mod.generate_phase4_validated_outputs)
        self.assertIn("gse32018_mcl_bulk_reconstructed.h5ad", src_p4)
        self.assertIn("gse130116_rr_ball_bcells_reconstructed.h5ad", src_p4)
        self.assertIn("gse182434_lbcl_malignant_bcells_reconstructed.h5ad", src_p4)
        self.assertIn("validate_data_contract", src_p4)

        src_p5 = inspect.getsource(coexp_mod.generate_phase5_validated_outputs)
        self.assertIn("gse182434_lbcl_malignant_bcells_reconstructed.h5ad", src_p5)
        self.assertIn("gse130116_rr_ball_bcells_reconstructed.h5ad", src_p5)
        self.assertIn("validate_data_contract", src_p5)
        self.assertIn('raw_counts_layer="raw_counts"', src_p5)

    def test_crit02_phase6_uses_reconstructed_references_and_jardine_adt(self) -> None:
        src_p6 = inspect.getsource(dev_mod.generate_phase6_bcell_development_outputs)
        self.assertIn("jardine2021_fetal_bm_blineage_reconstructed.h5ad", src_p6)
        self.assertIn("king2021_tonsil_bcells_reconstructed.h5ad", src_p6)
        self.assertIn("gse182434_lbcl_reconstructed.h5ad", src_p6)
        self.assertIn("extract_jardine_target_adt", src_p6)
        self.assertNotIn("gse182434_normal_bcell_atlas.h5ad", src_p6)

    def test_high01_smyth_method_label_never_claims_r_limma_equivalence(self) -> None:
        expr_df = pd.DataFrame(
            {
                "CD19": [4.0, 4.2, 4.1, 5.5, 5.6, 5.4],
                "MS4A1": [6.0, 6.1, 6.2, 5.8, 5.7, 5.9],
                "CD22": [3.0, 3.1, 2.9, 2.6, 2.5, 2.7],
                "G4": [1.0, 1.2, 1.1, 1.3, 1.2, 1.1],
                "G5": [2.0, 2.1, 2.2, 2.0, 2.3, 2.1],
            },
            index=[f"S{i}" for i in range(6)],
        )
        meta_df = pd.DataFrame(
            {"condition": ["MCL", "MCL", "MCL", "Ctrl", "Ctrl", "Ctrl"]},
            index=expr_df.index,
        )
        mcl_ad = ad.AnnData(
            X=expr_df.to_numpy(dtype=np.float32),
            obs=meta_df,
            var=pd.DataFrame(index=expr_df.columns),
        )
        mcl_ad.uns["data_contract"] = {
            "assay_type": "bulk_microarray",
            "value_scale": "log2_ratio_normalized",
            "normalization_method": "lowess",
            "log_transform": "log2",
            "genome_build": "GRCh38",
            "gene_identifier_type": "HGNC_gene_symbol",
            "raw_counts_available": False,
            "raw_counts_layer": None,
            "source_accession": "GSE32018",
            "processing_version": "3.0.0",
        }
        res = stat_mod.run_mcl_microarray_ebayes(mcl_ad, group_col="condition", group_a="MCL", group_b="Ctrl")
        self.assertEqual(
            set(res["statistical_method"]),
            {"python_smyth2004_ebayes_unbenchmarked_against_r_limma"},
        )

    def test_high02_depth_sensitivity_omits_pooled_cell_pvalues(self) -> None:
        obs = pd.DataFrame(
            {
                "donor_id": ["D1"] * 4 + ["D2"] * 4,
                "subtype": ["ABC"] * 8,
                "treatment_status": ["untreated"] * 8,
                "sorting_fraction": ["unsorted"] * 8,
                "total_counts": [500, 1000, 2000, 4000, 600, 1200, 2400, 4800],
            },
            index=[f"c{i}" for i in range(8)],
        )
        raw = sp.csr_matrix(
            np.array(
                [
                    [0, 0, 1],
                    [0, 1, 1],
                    [1, 1, 2],
                    [2, 2, 3],
                    [0, 0, 1],
                    [1, 0, 1],
                    [1, 1, 2],
                    [3, 2, 4],
                ],
                dtype=np.int32,
            )
        )
        adata = ad.AnnData(
            X=sp.csr_matrix(np.log1p(raw.toarray())),
            obs=obs,
            var=pd.DataFrame(index=["CD19", "MS4A1", "CD22"]),
        )
        adata.layers["raw_counts"] = raw
        adata.uns["data_contract"] = {
            "assay_type": "scrna_seq",
            "value_scale": "log1p_normalized",
            "normalization_method": "cp10k_log1p",
            "log_transform": "log1p",
            "genome_build": "GRCh38",
            "gene_identifier_type": "HGNC_gene_symbol",
            "raw_counts_available": True,
            "raw_counts_layer": "raw_counts",
            "source_accession": "GSE182434",
            "processing_version": "3.0.0",
        }
        res = analyze_sequencing_depth_sensitivity(
            "LBCL",
            adata=adata,
            dataset_accession="GSE182434",
            detection_basis="raw_counts",
            raw_counts_layer="raw_counts",
            thresholds=(0.0,),
            require_manifest=False,
        )
        self.assertTrue(res["depth_detection_spearman_p"].isna().all())
        self.assertTrue((res["p_value_status"] == "omitted_cell_level_pseudoreplication_avoided").all())
        self.assertTrue((res["biological_unit_of_observation"] == "donor").all())

    def test_crit03_and_high03_report_source_uses_dynamic_mcl_and_raw_counts_filter(self) -> None:
        src_rep = inspect.getsource(rep_mod.generate_three_target_scientific_report)
        self.assertIn('loaded["rna_det"]["detection_basis"] == "raw_counts"', src_rep)
        self.assertNotIn("0 CITE-seq ADT protein channels present", src_rep)
        self.assertIn("mcl_ton_cd19", src_rep)
        self.assertIn("ball_cd19", src_rep)

    def test_high04_and_high05_figure_contracts_and_stage_ordering(self) -> None:
        src_viz = inspect.getsource(viz_mod.generate_phase8_figures)
        self.assertNotIn("Phase 8:", src_viz)
        self.assertNotIn(".pdf", src_viz)

        # HIGH-04: fail fast if expected testing_family names are missing
        lbcl_df = pd.DataFrame(
            [
                {"disease": "LBCL", "sorting_fraction": "CD19+CD20+", "detection_basis": "raw_counts", "detection_threshold": 0.0, "subtype": subt, "gene_symbol": g, "donor_level_detection_fraction_mean": 0.8}
                for subt in ("ABC", "GCB")
                for g in ("CD19", "MS4A1", "CD22")
            ]
        )
        bad_mcl = pd.DataFrame(
            [{"testing_family": "wrong_name", "gene_symbol": g, "log2_fold_change": 0.1, "ci_95_lower": 0.0, "ci_95_upper": 0.2} for g in ("CD19", "MS4A1", "CD22")]
        )
        ball_df = pd.DataFrame(
            [{"gene_symbol": g, "log2_fold_change": -0.2, "ci_95_lower": -0.5, "ci_95_upper": 0.1, "fdr_bh": 0.4} for g in ("CD19", "MS4A1", "CD22")]
        )
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                plot_phase8_disease_profiles(
                    lbcl_det_df=lbcl_df,
                    mcl_ebayes_df=bad_mcl,
                    ball_deseq2_df=ball_df,
                    output_path=Path(tmp) / "fig5.png",
                )

            # GOOD MCL contrast names succeed and export cleanly
            good_mcl = pd.DataFrame(
                [
                    {"testing_family": fam, "gene_symbol": g, "log2_fold_change": 0.1, "ci_95_lower": -0.1, "ci_95_upper": 0.3}
                    for fam in ("mcl_vs_all_normal_controls", "mcl_vs_normal_lymph_node", "mcl_vs_reactive_tonsil")
                    for g in ("CD19", "MS4A1", "CD22")
                ]
            )
            out5 = plot_phase8_disease_profiles(
                lbcl_det_df=lbcl_df,
                mcl_ebayes_df=good_mcl,
                ball_deseq2_df=ball_df,
                output_path=Path(tmp) / "fig5_ok.png",
            )
            self.assertTrue(out5.exists())

        # HIGH-05: stage_order precedes source_dataset in Fig 4 sort
        src_p4_plot = inspect.getsource(plot_bcell_development_atlas)
        self.assertIn('["stage_order", "comp_rank", "source_dataset"', src_p4_plot)

    def test_f02_and_f04_stage_stratified_king_and_single_donor_nan_iqr(self) -> None:
        meta = pd.DataFrame(
            {
                "dataset_id": ["TestDS", "TestDS"],
                "tissue_origin": ["bone_marrow", "bone_marrow"],
                "age_group": ["fetal", "fetal"],
                "sorting_fraction": ["Total", "Total"],
                "source_sorting_label": ["all", "all"],
                "original_stage": ["pro B", "pro B"],
                "canonical_stage": ["Pro-B", "Pro-B"],
                "stage_order": [2, 2],
                "mapping_status": ["canonical_mapped", "canonical_mapped"],
                "mapping_confidence": ["high", "high"],
                "donor_id": ["pooled", "pooled"],
                "is_pooled_donor": [True, True],
            },
            index=["c1", "c2"],
        )
        raw_df = pd.DataFrame({"CD19": [1.0, 0.0], "MS4A1": [0.0, 0.0], "CD22": [2.0, 1.0]}, index=meta.index)
        norm_df = np.log1p(raw_df)
        _, sum_df = _summarize_rna_donor_and_dataset(meta, raw_df, norm_df, adt_available=True)
        self.assertTrue(sum_df["donor_iqr_detection_fraction"].isna().all())

        k_donor = pd.DataFrame(
            [
                {"donor_id": "BCP3", "sorting_fraction": "Total", "original_stage": "MBC", "canonical_stage": "Memory B", "stage_order": 9, "gene_symbol": "CD19", "total_cells": 100, "detected_cells": 80},
                {"donor_id": "BCP3", "sorting_fraction": "MBC_enriched", "original_stage": "MBC", "canonical_stage": "Memory B", "stage_order": 9, "gene_symbol": "CD19", "total_cells": 50, "detected_cells": 45},
                {"donor_id": "BCP3", "sorting_fraction": "Total", "original_stage": "Naive", "canonical_stage": "Mature Naive B", "stage_order": 1, "gene_symbol": "CD19", "total_cells": 100, "detected_cells": 70},
            ]
        )
        st_df = _build_king_stage_stratified_paired_table(k_donor, ["BCP3"], ["BCP2"])
        self.assertEqual(len(st_df), 1)
        self.assertEqual(st_df.iloc[0]["original_stage"], "MBC")

    def test_stage3_secondary_eligibility_gate_excludes_ineligible_ball_and_mcl_pairs(self) -> None:
        _, elig_map = load_eligible_secondary_pairs()
        self.assertEqual(set(elig_map["LBCL"]), {"TNFRSF13C", "CD79B", "ROR1", "CD37"})
        self.assertEqual(set(elig_map["MCL"]), {"TNFRSF13C", "CD79B", "ROR1"})
        self.assertNotIn("CD37", elig_map["MCL"])
        self.assertEqual(elig_map["R/R B-ALL"], ["TNFRSF13C"])
        for excluded in ("CD79B", "ROR1", "CD37"):
            self.assertNotIn(excluded, elig_map["R/R B-ALL"])


if __name__ == "__main__":
    unittest.main()
