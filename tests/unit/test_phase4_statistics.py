"""Phase 4 unit tests validating statistical engine fixes and reproducibility."""

from __future__ import annotations

import math
import unittest

import anndata as ad
import numpy as np
import pandas as pd

from src.disease_analysis import analyze_lbcl, compute_group_differential_stats
from src.statistics import (
    VALID_STATISTICS_COLUMNS,
    aggregate_pseudobulk_raw_counts,
    apply_family_bh_fdr,
    compute_scale_aware_contrast,
    identify_matched_patients,
    run_exploratory_paired_log_expression,
    run_mcl_control_sensitivity_suite,
    run_mcl_microarray_ebayes,
    run_paired_pseudobulk_deseq2,
    run_unpaired_two_group_contrast,
)


class TestPhase4StatisticsEngine(unittest.TestCase):
    def test_negative_log2_ratio_contrast_not_clipped_and_smyth_ebayes_runs(self) -> None:
        # Construct 60-gene synthetic Agilent log2-ratio microarray dataset with negative values
        rng = np.random.default_rng(42)
        n_genes = 60
        genes = ["CD19", "MS4A1", "CD22"] + [f"BG{i}" for i in range(n_genes - 3)]
        n_mcl, n_ln, n_ton = 6, 4, 4
        n_obs = n_mcl + n_ln + n_ton

        X = rng.normal(loc=0.5, scale=0.4, size=(n_obs, n_genes))
        # CD19 negative in MCL (-2.5) and negative in both normal controls (LN -0.8, Tonsil -0.2) -> pooled normal ~ -0.5, contrast ~ -2.0
        X[:n_mcl, 0] = rng.normal(-2.5, 0.25, size=n_mcl)
        X[n_mcl : n_mcl + n_ln, 0] = rng.normal(-0.8, 0.25, size=n_ln)
        X[n_mcl + n_ln :, 0] = rng.normal(-0.2, 0.25, size=n_ton)
        # MS4A1 upregulated in MCL (+3.0 vs LN -1.0)
        X[:n_mcl, 1] = rng.normal(3.0, 0.3, size=n_mcl)
        X[n_mcl : n_mcl + n_ln, 1] = rng.normal(-1.0, 0.3, size=n_ln)
        X[n_mcl + n_ln :, 1] = rng.normal(2.8, 0.3, size=n_ton)

        obs = pd.DataFrame(
            {
                "donor_id": [f"D{i}" for i in range(n_obs)],
                "condition": (["malignant"] * n_mcl) + (["normal_b_cell"] * (n_ln + n_ton)),
                "subtype": (["MCL"] * n_mcl)
                + (["normal_lymph_node"] * n_ln)
                + (["reactive_tonsil"] * n_ton),
                "tissue_origin": (["lymph_node"] * (n_mcl + n_ln)) + (["tonsil"] * n_ton),
            },
            index=[f"S{i}" for i in range(n_obs)],
        )
        adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
        adata.uns["value_scale"] = "log2_ratio_normalized"

        contrast, scale_label, lfc = compute_scale_aware_contrast(-2.5, -0.5, "log2_ratio_normalized")
        self.assertAlmostEqual(contrast, -2.0, places=6)
        self.assertAlmostEqual(lfc, -2.0, places=6)
        self.assertEqual(scale_label, "log2_ratio_difference")

        eb_df = run_mcl_microarray_ebayes(adata)
        self.assertEqual(set(eb_df["gene_symbol"]), {"CD19", "MS4A1", "CD22"})
        cd19_row = eb_df.set_index("gene_symbol").loc["CD19"]
        self.assertLess(cd19_row["group_a_mean"], 0.0)
        self.assertLess(cd19_row["group_b_mean"], 0.0)
        self.assertLess(cd19_row["group_contrast"], -1.5)
        self.assertEqual(cd19_row["statistical_method"], "python_smyth2004_ebayes_unbenchmarked_against_r_limma")
        self.assertEqual(cd19_row["estimation_status"], "estimated")
        self.assertTrue(np.isfinite(cd19_row["df_prior"]) and cd19_row["df_prior"] > 0)

        sens_df = run_mcl_control_sensitivity_suite(adata)
        self.assertEqual(
            set(sens_df["testing_family"]),
            {
                "mcl_vs_all_normal_controls",
                "mcl_vs_normal_lymph_node",
                "mcl_vs_reactive_tonsil",
                "normal_lymph_node_vs_reactive_tonsil",
            },
        )
        # Normal LN vs reactive tonsil should detect control heterogeneity on MS4A1
        ln_vs_ton = sens_df[sens_df["testing_family"] == "normal_lymph_node_vs_reactive_tonsil"]
        self.assertEqual(len(ln_vs_ton), 3)
        ms4a1_ctrl = ln_vs_ton.set_index("gene_symbol").loc["MS4A1"]
        self.assertLess(ms4a1_ctrl["group_contrast"], -2.5)

    def test_constant_group_returns_undefined_zero_variance_instead_of_zero_pvalue(self) -> None:
        donor_df = pd.DataFrame(
            {
                "donor_id": ["P1", "P2", "P3", "P4", "P5", "P6"] * 3,
                "treatment_status": (["pre_treatment"] * 3 + ["relapse"] * 3) * 3,
                "gene_symbol": (["CD19"] * 6) + (["MS4A1"] * 6) + (["CD22"] * 6),
                "target_tier": ["approved_cart_target"] * 18,
                "is_cart_surface_target": [True] * 18,
                "gene_presence_status": ["measured"] * 18,
                # Constant groups with different means -> formerly triggered bogus p_value=0.0
                "rna_mean_expression": (
                    [2.0, 2.0, 2.0, 0.5, 0.5, 0.5]
                    + [1.5, 1.5, 1.5, 1.5, 1.5, 1.5]
                    + [1.0, 1.4, 1.2, 2.5, 2.8, 2.6]
                ),
            }
        )
        out_df = compute_group_differential_stats(
            donor_df,
            group_col="treatment_status",
            group_a="relapse",
            group_b="pre_treatment",
            disease="R/R B-ALL",
            disease_category="pediatric_leukemia",
            dataset_accession="GSE130116",
            platform_type="scrna_seq",
            value_scale="log1p_cpm_normalized",
        ).set_index("gene_symbol")

        self.assertEqual(out_df.loc["CD19", "estimation_status"], "undefined_zero_variance")
        self.assertTrue(math.isnan(float(out_df.loc["CD19", "p_value"])))
        self.assertTrue(math.isnan(float(out_df.loc["CD19", "fdr_bh"])))
        self.assertEqual(out_df.loc["MS4A1", "estimation_status"], "undefined_zero_variance")
        self.assertTrue(math.isnan(float(out_df.loc["MS4A1", "p_value"])))
        # Varying gene still gets estimated and finite BH-FDR across valid tests
        self.assertEqual(out_df.loc["CD22", "estimation_status"], "estimated")
        self.assertTrue(np.isfinite(float(out_df.loc["CD22", "p_value"])))
        self.assertTrue(np.isfinite(float(out_df.loc["CD22", "fdr_bh"])))

    def test_matched_patients_prevent_silent_unpaired_welch_and_run_pydeseq2_pseudobulk(self) -> None:
        rng = np.random.default_rng(123)
        patients = ["P1", "P2", "P3", "P4", "P5"]
        cells_per_stratum = 12
        n_genes = 40
        genes = ["CD19", "MS4A1", "CD22"] + [f"G{i}" for i in range(n_genes - 3)]

        rows_obs = []
        counts_blocks = []
        for i, pid in enumerate(patients):
            patient_offset = 1.0 + 0.4 * i
            for tp in ("diagnosis", "relapse"):
                cd19_rate = (25.0 if tp == "diagnosis" else 5.0) * patient_offset
                ms4a1_rate = 15.0 * patient_offset
                cd22_rate = (12.0 if tp == "diagnosis" else 18.0) * patient_offset

                block = rng.poisson(lam=10.0 * patient_offset, size=(cells_per_stratum, n_genes))
                block[:, 0] = rng.poisson(lam=cd19_rate, size=cells_per_stratum)
                block[:, 1] = rng.poisson(lam=ms4a1_rate, size=cells_per_stratum)
                block[:, 2] = rng.poisson(lam=cd22_rate, size=cells_per_stratum)
                counts_blocks.append(block)
                for c in range(cells_per_stratum):
                    rows_obs.append(
                        {
                            "donor_id": pid,
                            "treatment_status": tp,
                            "cell_type": "leukemic_b_blast" if c < 8 else "mature_b",
                            "sorting_fraction": "1:5_CD19+_to_CD19-CD45+",
                        }
                    )

        # Add 2 unpaired healthy controls that must NOT enter diagnosis vs relapse pairs
        for hpid in ("HEALTHY1", "HEALTHY2"):
            block = rng.poisson(lam=12.0, size=(cells_per_stratum, n_genes))
            counts_blocks.append(block)
            for _ in range(cells_per_stratum):
                rows_obs.append(
                    {
                        "donor_id": hpid,
                        "treatment_status": "healthy_control",
                        "cell_type": "normal_b",
                        "sorting_fraction": "healthy_control",
                    }
                )

        counts_mat = np.vstack(counts_blocks)
        obs_df = pd.DataFrame(rows_obs, index=[f"C{k}" for k in range(counts_mat.shape[0])])
        adata = ad.AnnData(
            X=np.log1p(counts_mat.astype(float)),
            obs=obs_df,
            var=pd.DataFrame(index=genes),
        )
        adata.layers["counts"] = counts_mat
        adata.uns["value_scale"] = "log1p_cpm_normalized"

        matched = identify_matched_patients(adata.obs)
        self.assertEqual(matched, patients)

        gran_counts, gran_meta = aggregate_pseudobulk_raw_counts(adata)
        # 5 patients * 2 timepoints * 2 cell populations = 20 strata
        self.assertEqual(gran_meta.shape[0], 20)
        self.assertTrue(
            {"patient_id", "timepoint", "cell_population", "sorting_fraction", "n_cells", "library_size"}.issubset(
                gran_meta.columns
            )
        )
        self.assertGreater(int(gran_counts.to_numpy().sum()), 0)

        pb_stats, _, _ = run_paired_pseudobulk_deseq2(adata)
        self.assertEqual(set(pb_stats["gene_symbol"]), {"CD19", "MS4A1", "CD22"})
        for col in VALID_STATISTICS_COLUMNS:
            self.assertIn(col, pb_stats.columns)
        cd19 = pb_stats.set_index("gene_symbol").loc["CD19"]
        self.assertEqual(cd19["paired_sample_size"], 5)
        self.assertEqual(cd19["statistical_method"], "pydeseq2_paired_pseudobulk_wald")
        self.assertLess(cd19["log2_fold_change"], -1.5)
        self.assertLess(cd19["p_value"], 0.05)

        # Donor-level processed log-expression must automatically route to exploratory paired test
        donor_log = pd.DataFrame(
            [
                {
                    "donor_id": pid,
                    "treatment_status": tp,
                    "gene_symbol": g,
                    "rna_mean_expression": float(np.mean(counts_mat[obs_df["donor_id"].eq(pid) & obs_df["treatment_status"].eq(tp), gi] * 0.1 + 1.0)),
                }
                for pid in patients
                for tp in ("diagnosis", "relapse")
                for gi, g in enumerate(["CD19", "MS4A1", "CD22"])
            ]
        )
        auto_paired = run_unpaired_two_group_contrast(
            donor_log,
            group_col="treatment_status",
            group_a="relapse",
            group_b="diagnosis",
            value_scale="log1p_cpm_normalized",
            disease="R/R B-ALL",
            disease_category="pediatric_leukemia",
            dataset_accession="GSE130116",
            platform_type="scRNA-seq",
            test_method="welch_t",
        )
        self.assertTrue((auto_paired["statistical_method"] == "exploratory_paired_t_log_expr").all())
        self.assertTrue((auto_paired["paired_sample_size"] == 5).all())

    def test_lbcl_withholds_underpowered_inferential_comparison_and_enforces_family_fdr(self) -> None:
        obs = pd.DataFrame(
            {
                "donor_id": ["D1", "D1", "D2", "D2", "D3", "D3", "D4", "D4"],
                "subtype": ["GCB", "GCB", "ABC", "ABC", "ABC", "ABC", "ABC", "ABC"],
                "treatment_status": ["pre_treatment"] * 8,
            },
            index=[f"C{i}" for i in range(8)],
        )
        expr = pd.DataFrame(
            {
                "CD19": [2.0, 2.2, 1.8, 1.9, 2.1, 2.0, 1.7, 1.8],
                "MS4A1": [3.0, 3.1, 2.8, 2.9, 3.0, 3.2, 2.7, 2.6],
                "CD22": [1.5, 1.6, 1.4, 1.5, 1.3, 1.4, 1.5, 1.6],
            },
            index=obs.index,
        )
        res = analyze_lbcl(
            expression_df=expr,
            metadata_df=obs,
            dataset_accession="GSE182434",
            platform_type="scrna_seq",
            min_donors_per_group=3,
        )
        self.assertEqual(res["inferential_status"], "descriptive_only_insufficient_sample_size")
        self.assertTrue(res["differential_df"].empty)
        self.assertEqual(res["lbcl_descriptive_summary"]["subtype_donor_counts"], {"ABC": 3, "GCB": 1})

        # Family-scoped BH-FDR must reject >3 genes in one testing family
        oversized = pd.DataFrame(
            {
                "testing_family": ["bad_family"] * 4,
                "gene_symbol": ["CD19", "MS4A1", "CD22", "CD19"],
                "p_value": [0.01, 0.02, 0.03, 0.04],
            }
        )
        with self.assertRaises(ValueError):
            apply_family_bh_fdr(oversized)


if __name__ == "__main__":
    unittest.main()
