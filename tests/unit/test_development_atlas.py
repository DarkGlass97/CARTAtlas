"""Deterministic offline unit tests for Phase 2 (src/development_atlas.py and Figure 4)."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.development_atlas import (  # noqa: E402
    NOT_SAMPLED_STATUS,
    UNAVAILABLE_SURFACE_PROTEIN,
    profile_bcell_development,
    run_bcell_development_atlas,
)
from src.panels import CANONICAL_BCELL_STAGES  # noqa: E402
from src.provenance import EVIDENCE_GAP_DISCLAIMER  # noqa: E402


class TestBCellDevelopmentAtlas(unittest.TestCase):
    """Offline tests for 12-stage validation, donor weighting, tissue stratification, and outputs."""

    def test_all_12_stages_validation_and_unknown_stage_rejection(self):
        genes = ["CD19", "MS4A1", "CD22", "PAX5", "PRDM1"]
        obs_rows = []
        expr_rows = []
        for idx, stage in enumerate(CANONICAL_BCELL_STAGES):
            tissue = "bone_marrow" if idx < 5 else "tonsil"
            for d_idx in range(2):
                obs_rows.append(
                    {
                        "bcell_stage": stage,
                        "donor_id": f"D{d_idx + 1}",
                        "tissue_origin": tissue,
                    }
                )
                expr_rows.append([float(idx + 1), float(d_idx + 1), 2.0, 1.5, 0.5])

        obs_df = pd.DataFrame(
            obs_rows,
            index=pd.Index([f"cell_{i}" for i in range(len(obs_rows))], dtype=str),
        )
        sparse_x = sparse.csr_matrix(np.array(expr_rows, dtype=float))
        adata = ad.AnnData(
            X=sparse_x,
            obs=obs_df,
            var=pd.DataFrame(index=pd.Index(genes, dtype=str)),
        )

        res = profile_bcell_development(adata=adata, genes=genes)
        self.assertEqual(res["sampled_stages"], list(CANONICAL_BCELL_STAGES))
        self.assertEqual(res["unsampled_stages"], [])
        self.assertEqual(res["excluded_cells"]["excluded_cell_count"], 0)
        self.assertEqual(len(res["atlas_topo_order"]), 12)

        # Unrecognized stage raises by default
        bad_obs = obs_df.copy()
        bad_obs.iloc[0, bad_obs.columns.get_loc("bcell_stage")] = "Invented_B_Stage"
        bad_adata = ad.AnnData(
            X=sparse_x,
            obs=bad_obs,
            var=pd.DataFrame(index=pd.Index(genes, dtype=str)),
        )
        with self.assertRaises(ValueError) as ctx:
            profile_bcell_development(adata=bad_adata, genes=genes)
        self.assertIn("Invented_B_Stage", str(ctx.exception))

        # Missing stage (None/NaN) also raises by default
        nan_obs = obs_df.copy()
        nan_obs.iloc[1, nan_obs.columns.get_loc("bcell_stage")] = None
        nan_adata = ad.AnnData(
            X=sparse_x,
            obs=nan_obs,
            var=pd.DataFrame(index=pd.Index(genes, dtype=str)),
        )
        with self.assertRaises(ValueError):
            profile_bcell_development(adata=nan_adata, genes=genes)

        # Exclude policy filters and logs invalid stage cells cleanly
        excl_res = profile_bcell_development(
            adata=bad_adata,
            genes=genes,
            unknown_stage_policy="exclude",
        )
        self.assertEqual(excl_res["excluded_cells"]["excluded_cell_count"], 1)
        self.assertEqual(
            excl_res["excluded_cells"]["excluded_stage_counts"],
            {"Invented_B_Stage": 1},
        )

    def test_unsampled_stages_and_missing_genes_not_zero(self):
        # Bone-marrow-only dataset covering 3 early stages; ROR1 missing from matrix, CD24 measured at 0.0
        genes = ["CD19", "CD24"]
        expr_df = pd.DataFrame(
            [
                [3.0, 0.0],
                [4.0, 0.0],
                [5.0, 0.0],
            ],
            index=["c1", "c2", "c3"],
            columns=genes,
        )
        meta_df = pd.DataFrame(
            [
                {"bcell_stage": "Pro-B", "donor_id": "BM1", "tissue_origin": "bone_marrow"},
                {"bcell_stage": "Pre-BI", "donor_id": "BM1", "tissue_origin": "bone_marrow"},
                {"bcell_stage": "Immature B", "donor_id": "BM1", "tissue_origin": "bone_marrow"},
            ],
            index=["c1", "c2", "c3"],
        )

        res = profile_bcell_development(
            expression_df=expr_df,
            metadata_df=meta_df,
            genes=["CD19", "CD24", "ROR1"],
        )
        self.assertIn("Germinal Center B", res["unsampled_stages"])
        self.assertEqual(len(res["unsampled_stages"]), 9)

        summary = res["summary_df"]
        gc_rows = summary[summary["stage"] == "Germinal Center B"]
        self.assertEqual(len(gc_rows), 3)
        self.assertTrue((gc_rows["sampling_status"] == NOT_SAMPLED_STATUS).all())
        self.assertTrue((gc_rows["tissue_origin"] == NOT_SAMPLED_STATUS).all())
        self.assertTrue((gc_rows["donor_count"] == 0).all())
        self.assertTrue((gc_rows["cell_count"] == 0).all())
        self.assertTrue(gc_rows["rna_mean_expression"].isna().all())

        # Compare measured zero (CD24) vs missing gene (ROR1) in sampled Pro-B
        prob_cd24 = summary[(summary["stage"] == "Pro-B") & (summary["gene_symbol"] == "CD24")].iloc[0]
        self.assertEqual(prob_cd24["gene_presence_status"], "measured")
        self.assertEqual(prob_cd24["rna_mean_expression"], 0.0)
        self.assertEqual(prob_cd24["rna_pct_expressing"], 0.0)

        prob_ror1 = summary[(summary["stage"] == "Pro-B") & (summary["gene_symbol"] == "ROR1")].iloc[0]
        self.assertEqual(prob_ror1["gene_presence_status"], "missing_in_dataset")
        self.assertTrue(pd.isna(prob_ror1["rna_mean_expression"]))
        self.assertTrue(pd.isna(prob_ror1["rna_pct_expressing"]))

    def test_donor_aware_aggregation_weights_donors_equally(self):
        # Donor A: 100 cells with CD19=10.0; Donor B: 10 cells with CD19=0.0
        n_a, n_b = 100, 10
        cell_ids = [f"a_{i}" for i in range(n_a)] + [f"b_{i}" for i in range(n_b)]
        expr_df = pd.DataFrame(
            {"CD19": [10.0] * n_a + [0.0] * n_b},
            index=cell_ids,
        )
        meta_df = pd.DataFrame(
            {
                "bcell_stage": ["Pro-B"] * (n_a + n_b),
                "donor_id": ["DonorA"] * n_a + ["DonorB"] * n_b,
                "tissue_origin": ["bone_marrow"] * (n_a + n_b),
            },
            index=cell_ids,
        )

        res = profile_bcell_development(
            expression_df=expr_df,
            metadata_df=meta_df,
            genes=["CD19"],
        )
        row = res["summary_df"][res["summary_df"]["stage"] == "Pro-B"].iloc[0]
        self.assertEqual(row["donor_count"], 2)
        self.assertEqual(row["cell_count"], 110)
        # Equal donor weight: (10.0 + 0.0) / 2 = 5.0 (cell-pooled would be ~9.09)
        self.assertAlmostEqual(row["rna_mean_expression"], 5.0, places=6)
        self.assertAlmostEqual(row["rna_median_expression"], 5.0, places=6)
        self.assertAlmostEqual(row["rna_pct_expressing"], 50.0, places=6)

    def test_tissue_origin_stratification(self):
        cell_ids = ["bm_1", "bm_2", "ton_1", "ton_2"]
        expr_df = pd.DataFrame({"CD19": [2.0, 2.0, 8.0, 8.0]}, index=cell_ids)
        meta_df = pd.DataFrame(
            {
                "bcell_stage": ["Mature Naive B"] * 4,
                "donor_id": ["D1", "D1", "D2", "D2"],
                "tissue_origin": ["bone_marrow", "bone_marrow", "tonsil", "tonsil"],
            },
            index=cell_ids,
        )

        res = profile_bcell_development(
            expression_df=expr_df,
            metadata_df=meta_df,
            genes=["CD19"],
        )
        naive_rows = res["summary_df"][res["summary_df"]["stage"] == "Mature Naive B"]
        self.assertEqual(len(naive_rows), 2)

        bm_row = naive_rows[naive_rows["tissue_origin"] == "bone_marrow"].iloc[0]
        ton_row = naive_rows[naive_rows["tissue_origin"] == "tonsil"].iloc[0]
        self.assertEqual(bm_row["anatomical_compartment"], "bone_marrow")
        self.assertEqual(ton_row["anatomical_compartment"], "secondary_lymphoid")
        self.assertAlmostEqual(bm_row["rna_mean_expression"], 2.0)
        self.assertAlmostEqual(ton_row["rna_mean_expression"], 8.0)

    def test_rna_vs_surface_protein_strict_separation(self):
        cell_ids = ["c1", "c2"]
        expr_df = pd.DataFrame({"CD19": [5.0, 7.0], "CD22": [3.0, 5.0]}, index=cell_ids)
        meta_df = pd.DataFrame(
            {
                "bcell_stage": ["Immature B", "Immature B"],
                "donor_id": ["D1", "D1"],
                "tissue_origin": ["bone_marrow", "bone_marrow"],
            },
            index=cell_ids,
        )

        # Without surface protein measurements -> explicitly unavailable_in_dataset
        res_rna_only = profile_bcell_development(
            expression_df=expr_df,
            metadata_df=meta_df,
            genes=["CD19", "CD22"],
        )
        imm_only = res_rna_only["summary_df"][res_rna_only["summary_df"]["stage"] == "Immature B"]
        self.assertTrue((imm_only["surface_protein_abundance"] == UNAVAILABLE_SURFACE_PROTEIN).all())
        self.assertTrue((imm_only["surface_protein_source"] == UNAVAILABLE_SURFACE_PROTEIN).all())

        # With CITE-seq ADT for CD19 only -> CD19 gets ADT value, CD22 remains unavailable
        adt_df = pd.DataFrame({"CD19": [12.0, 16.0]}, index=cell_ids)
        res_with_adt = profile_bcell_development(
            expression_df=expr_df,
            metadata_df=meta_df,
            genes=["CD19", "CD22"],
            surface_protein_df=adt_df,
        )
        imm_adt = res_with_adt["summary_df"][res_with_adt["summary_df"]["stage"] == "Immature B"]
        cd19_row = imm_adt[imm_adt["gene_symbol"] == "CD19"].iloc[0]
        cd22_row = imm_adt[imm_adt["gene_symbol"] == "CD22"].iloc[0]
        self.assertEqual(cd19_row["surface_protein_source"], "cite_seq_adt")
        self.assertAlmostEqual(float(cd19_row["surface_protein_abundance"]), 14.0)
        self.assertEqual(cd22_row["surface_protein_source"], UNAVAILABLE_SURFACE_PROTEIN)
        self.assertEqual(cd22_row["surface_protein_abundance"], UNAVAILABLE_SURFACE_PROTEIN)

    def test_end_to_end_h5ad_csv_provenance_and_figure_in_tempdir(self):
        genes = ["CD19", "MS4A1", "CD22", "CD79B", "ROR1", "PAX5", "BCL6", "SDC1"]
        obs_rows = []
        expr_rows = []
        stage_subset = ["Pro-B", "Pre-BI", "Immature B", "Mature Naive B", "Germinal Center B", "Plasma Cell"]
        for s_idx, stage in enumerate(stage_subset):
            tissue = "bone_marrow" if stage in {"Pro-B", "Pre-BI", "Immature B", "Plasma Cell"} else "tonsil"
            for d_idx in range(2):
                obs_rows.append(
                    {
                        "bcell_stage": stage,
                        "donor_id": f"Donor_{d_idx + 1}",
                        "tissue_origin": tissue,
                    }
                )
                expr_rows.append([float((s_idx + 1) * (d_idx + 1) + g_idx % 3) for g_idx in range(len(genes))])

        obs_df = pd.DataFrame(
            obs_rows,
            index=pd.Index([f"cell_{i}" for i in range(len(obs_rows))], dtype=str),
        )
        adata = ad.AnnData(
            X=np.array(expr_rows, dtype=float),
            obs=obs_df,
            var=pd.DataFrame(index=pd.Index(genes, dtype=str)),
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            h5ad_file = tmp_path / "synthetic_bcell.h5ad"
            adata.write_h5ad(h5ad_file)

            tables_dir = tmp_path / "tables"
            fig_path = tmp_path / "figures" / "04_bcell_development_atlas.png"

            out = run_bcell_development_atlas(
                h5ad_path=h5ad_file,
                genes=genes,
                output_tables_dir=tables_dir,
                dataset_accessions=["SYNTHETIC_ATLAS_TEST"],
                generate_figure=True,
                figure_path=fig_path,
            )

            self.assertTrue(out["summary_path"].exists())
            self.assertTrue(out["donor_metrics_path"].exists())
            self.assertTrue(out["provenance_path"].exists())
            self.assertTrue(fig_path.exists())
            self.assertGreater(fig_path.stat().st_size, 1000)
            self.assertEqual(fig_path.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

            summary_loaded = pd.read_csv(out["summary_path"])
            donor_loaded = pd.read_csv(out["donor_metrics_path"])
            self.assertFalse(summary_loaded.empty)
            self.assertFalse(donor_loaded.empty)

            prov_loaded = json.loads(out["provenance_path"].read_text(encoding="utf-8"))
            self.assertIn(EVIDENCE_GAP_DISCLAIMER, prov_loaded["evidence_gap_disclaimers"])
            self.assertEqual(prov_loaded["datasets"], ["SYNTHETIC_ATLAS_TEST"])
            self.assertEqual(len(prov_loaded["extra_metadata"]["unsampled_stages"]), 6)


if __name__ == "__main__":
    unittest.main()
