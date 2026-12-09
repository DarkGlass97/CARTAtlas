"""Deterministic offline unit tests for Phase 9C-2 Normal B-Cell Developmental Atlas integration."""

from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml

from src.development_atlas import (
    ADT_NOT_MEASURED_STATUS,
    APPROVED_ADT_TARGETS,
    JARDINE_STAGE_CROSSWALK,
    KING_STAGE_CROSSWALK,
    integrate_normal_bcell_atlas,
    load_normal_bcell_atlas_manifest,
    load_reconstructed_reference_anndata,
    profile_bcell_development,
)
from src.panels import APPROVED_TARGET_GENES


def _make_synthetic_jardine(path: Path) -> None:
    stages = [
        "pre pro B progenitor",
        "pro B progenitor",
        "pre B progenitor",
        "immature B cell",
        "naive B cell",
    ]
    n_obs = len(stages)
    var_names = ["ENSG00000177455", "ENSG00000156738", "ENSG00000012124", "ENSG_OTHER_1"]
    feature_names = ["CD19", "MS4A1", "CD22", "ACTB"]
    raw_counts = sp.csr_matrix(
        np.array(
            [
                [2, 0, 1, 5],
                [3, 0, 2, 4],
                [4, 1, 2, 6],
                [5, 3, 4, 5],
                [6, 5, 5, 7],
            ],
            dtype=np.int32,
        )
    )
    # Deliberately set X[0, 1] > 0 while raw_counts[0, 1] == 0 to prove detection uses raw_counts
    norm_x = sp.csr_matrix(
        np.array(
            [
                [1.1, 0.25, 0.7, 1.8],
                [1.4, 0.0, 1.1, 1.6],
                [1.6, 0.7, 1.1, 1.9],
                [1.8, 1.4, 1.6, 1.8],
                [1.9, 1.8, 1.8, 2.1],
            ],
            dtype=np.float32,
        )
    )
    obs = pd.DataFrame(
        {
            "cell.labels": stages,
            "donor_id": ["pooled"] * n_obs,
            "tissue_origin": ["bone_marrow"] * n_obs,
            "age_group": ["fifth LMP month stage"] * n_obs,
        },
        index=[f"j_cell_{i}" for i in range(n_obs)],
    )
    var = pd.DataFrame({"feature_name": feature_names}, index=var_names)
    adata = ad.AnnData(X=norm_x, obs=obs, var=var)
    adata.layers["raw_counts"] = raw_counts
    adata.obsm["adt_raw_counts"] = np.array(
        [
            [10, 1, 5],
            [15, 2, 8],
            [20, 4, 10],
            [25, 12, 14],
            [30, 20, 18],
        ],
        dtype=np.int32,
    )
    adata.obsm["adt"] = np.array(
        [
            [1.0, 0.1, 0.5],
            [1.5, 0.2, 0.8],
            [2.0, 0.4, 1.0],
            [2.5, 1.2, 1.4],
            [3.0, 2.0, 1.8],
        ],
        dtype=np.float32,
    )
    adata.uns["adt_contract"] = {
        "retained_target_channels": ["CD19", "CD20", "CD22"],
        "row_alignment": "obs_names_1to1",
    }
    adata.uns["data_contract"] = {
        "assay_type": "scrna_seq",
        "value_scale": "log1p_normalized",
        "normalization_method": "cellxgene_author_normalized",
        "log_transform": "log1p",
        "genome_build": "GRCh38",
        "gene_identifier_type": "Ensembl_gene_id",
        "raw_counts_available": True,
        "raw_counts_layer": "raw_counts",
        "source_accession": "JARDINE_2021_FETAL_BM_ATLAS",
        "processing_version": "3.0.0",
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(path)


def _make_synthetic_king(path: Path) -> None:
    king_stages = list(KING_STAGE_CROSSWALK.keys())
    rows = []
    # BCP3 has all 12 stages in Total + 2 stages in MBC_enriched
    for idx, st in enumerate(king_stages):
        rows.append(("BCP3", "Total", "*_Total", st, "6-year-old stage", f"k_bcp3_tot_{idx}"))
    for idx, st in enumerate(["MBC", "MBC FCRL4+"]):
        rows.append(("BCP3", "MBC_enriched", "*_MBC", st, "6-year-old stage", f"k_bcp3_mbc_{idx}"))
    # BCP2 has Total only (no MBC_enriched)
    rows.append(("BCP2", "Total", "*_Total", "Naive", "3-year-old stage", "k_bcp2_tot_0"))
    rows.append(("BCP2", "Total", "*_Total", "preGC", "3-year-old stage", "k_bcp2_tot_1"))

    n_obs = len(rows)
    var_names = ["ENSG00000177455", "ENSG00000156738", "ENSG00000012124", "ENSG_OTHER_2"]
    feature_names = ["CD19", "MS4A1", "CD22", "GAPDH"]
    rng = np.random.default_rng(42)
    raw_arr = rng.integers(0, 5, size=(n_obs, 4), dtype=np.int32)
    raw_arr[:, 0] = 2  # CD19 always detected
    norm_arr = np.log1p(raw_arr).astype(np.float32)

    obs = pd.DataFrame(
        {
            "donor_id": [r[0] for r in rows],
            "sorting_fraction": [r[1] for r in rows],
            "source_sorting_label": [r[2] for r in rows],
            "author_cell_type": [r[3] for r in rows],
            "age_group": [r[4] for r in rows],
            "tissue_origin": ["tonsil"] * n_obs,
        },
        index=[r[5] for r in rows],
    )
    var = pd.DataFrame({"feature_name": feature_names}, index=var_names)
    adata = ad.AnnData(X=sp.csr_matrix(norm_arr), obs=obs, var=var)
    adata.layers["raw_counts"] = sp.csr_matrix(raw_arr)
    adata.uns["data_contract"] = {
        "assay_type": "scrna_seq",
        "value_scale": "log1p_normalized",
        "normalization_method": "cellxgene_author_normalized",
        "log_transform": "log1p",
        "genome_build": "GRCh38",
        "gene_identifier_type": "Ensembl_gene_id",
        "raw_counts_available": True,
        "raw_counts_layer": "raw_counts",
        "source_accession": "KING_2021_TONSIL_ATLAS",
        "processing_version": "3.0.0",
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(path)


def _write_synthetic_manifest(root: Path) -> Path:
    manifest = {
        "schema_version": "1.0",
        "atlas_name": "Test Normal B-Cell Atlas",
        "biological_scope": {
            "approved_target_genes": ["CD19", "MS4A1", "CD22"],
            "approved_adt_targets": ["CD19", "CD20", "CD22"],
            "concatenate_matrices": False,
            "batch_correction": False,
        },
        "datasets": {
            "Jardine_2021_Fetal_BM": {
                "dataset_id": "Jardine_2021_Fetal_BM",
                "reconstructed_h5ad_path": "data/processed/jardine2021_fetal_bm_blineage_reconstructed.h5ad",
                "tissue_origin": "bone_marrow",
                "tissue_origin_field": "tissue_origin",
                "age_source_context": "fifth LMP month stage",
                "age_group_field": "age_group",
                "donor_id_field": "donor_id",
                "original_stage_field": "cell.labels",
                "harmonized_stage_field": "bcell_stage",
                "sorting_fraction_field": None,
                "source_sorting_label_field": None,
                "rna_count_layer": "raw_counts",
                "rna_normalized_field": "X",
                "rna_normalized_scale": "log1p_normalized",
                "adt_available": True,
                "adt_raw_obsm_key": "adt_raw_counts",
                "adt_normalized_obsm_key": "adt",
                "active_adt_target_features": ["CD19", "CD20", "CD22"],
            },
            "King_2021_Tonsil": {
                "dataset_id": "King_2021_Tonsil",
                "reconstructed_h5ad_path": "data/processed/king2021_tonsil_bcells_reconstructed.h5ad",
                "tissue_origin": "tonsil",
                "tissue_origin_field": "tissue_origin",
                "age_source_context": "pediatric_3_to_9_years",
                "age_group_field": "age_group",
                "donor_id_field": "donor_id",
                "original_stage_field": "author_cell_type",
                "harmonized_stage_field": "bcell_stage",
                "sorting_fraction_field": "sorting_fraction",
                "source_sorting_label_field": "source_sorting_label",
                "rna_count_layer": "raw_counts",
                "rna_normalized_field": "X",
                "rna_normalized_scale": "log1p_normalized",
                "adt_available": False,
                "adt_raw_obsm_key": None,
                "adt_normalized_obsm_key": None,
                "active_adt_target_features": [],
            },
        },
    }
    mpath = root / "config" / "normal_bcell_atlas_manifest.yaml"
    mpath.parent.mkdir(parents=True, exist_ok=True)
    mpath.write_text(yaml.safe_dump(manifest, sort_keys=False), encoding="utf-8")
    return mpath


class TestPhase9CNormalBCellAtlasIntegration(unittest.TestCase):
    def test_real_manifest_enforces_scope_and_no_concatenation(self) -> None:
        manifest = load_normal_bcell_atlas_manifest()
        scope = manifest["biological_scope"]
        self.assertEqual(scope["approved_target_genes"], list(APPROVED_TARGET_GENES))
        self.assertEqual(scope["approved_adt_targets"], list(APPROVED_ADT_TARGETS))
        self.assertIs(scope["concatenate_matrices"], False)
        self.assertIs(scope["batch_correction"], False)

    def test_missing_reconstructed_h5ad_fails_fast_without_raw_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Create a raw file to prove there is no fallback to raw
            raw_path = root / "data" / "raw" / "bcell_reference" / "jardine2021_fetal_bm_citeseq.h5ad"
            _make_synthetic_jardine(raw_path)
            missing_recon = root / "data" / "processed" / "jardine2021_fetal_bm_blineage_reconstructed.h5ad"
            with self.assertRaises(FileNotFoundError):
                load_reconstructed_reference_anndata(missing_recon, dataset_id="Jardine_2021_Fetal_BM")

    def test_full_synthetic_integration_crosswalk_sorting_adt_and_determinism(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            j_path = root / "data" / "processed" / "jardine2021_fetal_bm_blineage_reconstructed.h5ad"
            k_path = root / "data" / "processed" / "king2021_tonsil_bcells_reconstructed.h5ad"
            _make_synthetic_jardine(j_path)
            _make_synthetic_king(k_path)
            mpath = _write_synthetic_manifest(root)
            out1 = root / "out1"
            out2 = root / "out2"

            res1 = integrate_normal_bcell_atlas(
                manifest_path=mpath, output_dir=out1, project_root=root
            )
            res2 = integrate_normal_bcell_atlas(
                manifest_path=mpath, output_dir=out2, project_root=root
            )

            # Complete observation retention
            self.assertEqual(res1["jardine_n_obs"], 5)
            self.assertEqual(res1["king_n_obs"], 16)
            comp_df = res1["composition_df"]
            self.assertEqual(int(comp_df.loc[comp_df["dataset_id"] == "Jardine_2021_Fetal_BM", "n_cells"].sum()), 5)
            self.assertEqual(int(comp_df.loc[comp_df["dataset_id"] == "King_2021_Tonsil", "n_cells"].sum()), 16)

            # Jardine early stages and King preGC / prePB retained
            j_stages = set(comp_df.loc[comp_df["dataset_id"] == "Jardine_2021_Fetal_BM", "original_stage"])
            self.assertEqual(j_stages, set(JARDINE_STAGE_CROSSWALK.keys()))
            k_stages = set(comp_df.loc[comp_df["dataset_id"] == "King_2021_Tonsil", "original_stage"])
            self.assertEqual(k_stages, set(KING_STAGE_CROSSWALK.keys()))
            self.assertIn("preGC", k_stages)
            self.assertIn("prePB", k_stages)

            # Sorting fractions kept separate & BCP2 excluded from paired comparison
            sort_df = res1["king_sorting_fraction_df"]
            self.assertEqual(set(sort_df["sorting_fraction"]), {"Total", "MBC_enriched"})
            paired_df = res1["king_paired_fraction_df"]
            self.assertEqual(set(paired_df["donor_id"]), {"BCP3"})
            self.assertNotIn("BCP2", set(paired_df["donor_id"]))
            self.assertTrue((paired_df["excluded_unpaired_donors"] == "BCP2").all())

            # RNA detection uses raw_counts (MS4A1 in pre pro B progenitor has raw=0, X=0.25 -> detected_cells=0)
            j_donor = res1["donor_rna_summary_df"]
            ms4a1_prepro = j_donor[
                (j_donor["dataset_id"] == "Jardine_2021_Fetal_BM")
                & (j_donor["original_stage"] == "pre pro B progenitor")
                & (j_donor["gene_symbol"] == "MS4A1")
            ].iloc[0]
            self.assertEqual(int(ms4a1_prepro["detected_cells"]), 0)
            self.assertAlmostEqual(float(ms4a1_prepro["mean_raw_counts"]), 0.0)
            self.assertAlmostEqual(float(ms4a1_prepro["mean_log1p_normalized"]), 0.25, places=5)

            # Strict 3-target scope (RNA & ADT)
            self.assertEqual(set(res1["target_rna_summary_df"]["gene_symbol"]), set(APPROVED_TARGET_GENES))
            self.assertEqual(set(res1["jardine_adt_summary_df"]["adt_channel"]), set(APPROVED_ADT_TARGETS))

            # King ADT explicitly not_measured_in_dataset (no zero imputation)
            mod_df = res1["modality_metadata_df"]
            king_mod = mod_df[mod_df["dataset_id"] == "King_2021_Tonsil"].iloc[0]
            self.assertFalse(bool(king_mod["adt_available"]))
            self.assertEqual(king_mod["adt_modality_status"], ADT_NOT_MEASURED_STATUS)
            self.assertFalse(bool(king_mod["concatenated_with_other_datasets"]))

            # Determinism across repeated runs
            for key, p1 in res1["output_paths"].items():
                p2 = res2["output_paths"][key]
                self.assertEqual(p1.read_text(encoding="utf-8"), p2.read_text(encoding="utf-8"))

    def test_profile_bcell_development_preserves_sorting_fraction_when_present(self) -> None:
        expr = pd.DataFrame(
            {"CD19": [1.0, 2.0], "MS4A1": [1.0, 2.0], "CD22": [1.0, 2.0]},
            index=["c1", "c2"],
        )
        meta = pd.DataFrame(
            {
                "bcell_stage": ["Memory B", "Memory B"],
                "donor_id": ["BCP3", "BCP3"],
                "tissue_origin": ["tonsil", "tonsil"],
                "sorting_fraction": ["Total", "MBC_enriched"],
            },
            index=["c1", "c2"],
        )
        res = profile_bcell_development(expression_df=expr, metadata_df=meta, source_dataset="King_2021_Tonsil")
        self.assertEqual(set(res["donor_metrics_df"]["sorting_fraction"]), {"Total", "MBC_enriched"})
