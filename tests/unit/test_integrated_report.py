"""Deterministic offline unit tests for Phase 8 integrated scientific reporting."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.antigen_escape import (  # noqa: E402
    analyze_treatment_escape_shifts,
    compare_transcript_variants,
    save_antigen_escape_outputs,
)
from src.coexpression import analyze_target_coexpression, save_coexpression_outputs  # noqa: E402
from src.development_atlas import run_bcell_development_atlas  # noqa: E402
from src.disease_analysis import (  # noqa: E402
    analyze_lbcl,
    analyze_mcl,
    analyze_rr_ball,
    save_disease_analysis_outputs,
)
from src.generate_report import (  # noqa: E402
    ARTIFACT_NOT_YET_GENERATED,
    CLINICAL_NON_DECISION_DISCLAIMER,
    build_report_content,
    generate_integrated_research_report,
    validate_report_inputs,
)
from src.provenance import EVIDENCE_GAP_DISCLAIMER  # noqa: E402
from src.safety_immunology import (  # noqa: E402
    analyze_tme_context,
    profile_normal_tissue_safety,
    save_safety_immunology_outputs,
)
from src.target_discovery import evaluate_all_diseases, export_target_evidence_matrix  # noqa: E402


class TestIntegratedScientificReporting(unittest.TestCase):
    """Offline tests for legacy QC report compatibility and 8-section integrated reporting."""

    def test_backward_compatible_sequence_qc_report_generation(self):
        df_meta = pd.DataFrame(
            [
                {
                    "target_antigen": "CD19",
                    "gene_symbol": "CD19",
                    "ncbi_gene_id": 930,
                    "accession_version": "NM_001770.6",
                    "sequence_type": "mRNA",
                    "transcript_status": "MANE Select",
                    "protein_accession_version": "NP_001761.3",
                    "protein_comparison_status": "EXACT_MATCH",
                    "total_refseq_nm_records": 3,
                    "download_date": "2026-12-08",
                },
                {
                    "target_antigen": "CD20",
                    "gene_symbol": "MS4A1",
                    "ncbi_gene_id": 931,
                    "accession_version": "NM_152866.3",
                    "sequence_type": "mRNA",
                    "transcript_status": "MANE Select",
                    "protein_accession_version": "NP_690605.1",
                    "protein_comparison_status": "EXACT_MATCH",
                    "total_refseq_nm_records": 3,
                    "download_date": "2026-12-08",
                },
                {
                    "target_antigen": "CD22",
                    "gene_symbol": "CD22",
                    "ncbi_gene_id": 933,
                    "accession_version": "NM_001771.4",
                    "sequence_type": "mRNA",
                    "transcript_status": "MANE Select",
                    "protein_accession_version": "NP_001762.2",
                    "protein_comparison_status": "EXACT_MATCH",
                    "total_refseq_nm_records": 5,
                    "download_date": "2026-12-08",
                },
            ]
        )

        metric_rows = []
        for target, gene, gid, acc, prot, seq_type, length, gc, u5, u3 in [
            ("CD19", "CD19", 930, "NM_001770.6", "NP_001761.3", "mRNA", 1918, 59.54, 30, 217),
            ("CD20", "MS4A1", 931, "NM_152866.3", "NP_690605.1", "mRNA", 3556, 37.80, 378, 2284),
            ("CD22", "CD22", 933, "NM_001771.4", "NP_001762.2", "mRNA", 3274, 55.13, 66, 664),
            ("CD19", "CD19", 930, "NM_001770.6_CDS", "NP_001761.3", "CDS", 1671, 60.98, None, None),
            ("CD20", "MS4A1", 931, "NM_152866.3_CDS", "NP_690605.1", "CDS", 894, 42.06, None, None),
            ("CD22", "CD22", 933, "NM_001771.4_CDS", "NP_001762.2", "CDS", 2544, 54.52, None, None),
        ]:
            metric_rows.append(
                {
                    "target_antigen": target,
                    "gene_symbol": gene,
                    "ncbi_gene_id": gid,
                    "accession_version": acc,
                    "sequence_type": seq_type,
                    "transcript_status": "MANE Select",
                    "protein_accession_version": prot,
                    "protein_comparison_status": "EXACT_MATCH",
                    "total_refseq_nm_records": 3,
                    "download_date": "2026-12-08",
                    "sequence_length_bp": length,
                    "A_count": 100,
                    "T_count": 100,
                    "G_count": 100,
                    "C_count": 100,
                    "N_count": 0,
                    "other_ambiguous_count": 0,
                    "GC_percentage": gc,
                    "AT_percentage": round(100.0 - gc, 2),
                    "N_percentage": 0.0,
                    "iupac_ambiguous_percentage": 0.0,
                    "total_ambiguous_percentage": 0.0,
                    "valid_nucleotide_percentage": 100.0,
                    "cds_starts_with_atg": True if seq_type == "CDS" else None,
                    "cds_multiple_of_3": True if seq_type == "CDS" else None,
                    "cds_has_terminal_stop": True if seq_type == "CDS" else None,
                    "cds_has_internal_stop": False if seq_type == "CDS" else None,
                    "cds_valid_orf": True if seq_type == "CDS" else None,
                    "translated_protein_length_aa": (length // 3 - 1) if seq_type == "CDS" else None,
                    "utr5_length_bp": u5,
                    "utr3_length_bp": u3,
                    "utr_status": "EXACT_ANNOTATED" if seq_type == "mRNA" else "NOT_APPLICABLE",
                }
            )
        df_metrics = pd.DataFrame(metric_rows)
        df_summary = pd.DataFrame(
            [
                {"sequence_type": "mRNA", "total_sequences": 3, "mean_length_bp": 2916.0},
                {"sequence_type": "CDS", "total_sequences": 3, "mean_length_bp": 1703.0},
            ]
        )

        validate_report_inputs(df_meta, df_metrics, df_summary)
        content = build_report_content(df_meta, df_metrics, df_summary)
        self.assertIn("# CARTAtlas — Gene and Transcript Sequence Quality Control Report", content)
        self.assertIn("01_sequence_length_comparison.png", content)
        self.assertIn("NP_001761.3", content)

    def test_strict_mode_fails_fast_and_non_strict_marks_missing_artifacts(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            empty_tables = tmp_path / "tables"
            empty_tables.mkdir(parents=True, exist_ok=True)
            empty_figures = tmp_path / "figures"
            empty_figures.mkdir(parents=True, exist_ok=True)
            out_md = tmp_path / "reports" / "partial_report.md"

            with self.assertRaises(FileNotFoundError):
                generate_integrated_research_report(
                    output_path=out_md,
                    tables_dir=empty_tables,
                    figures_dir=empty_figures,
                    strict=True,
                )

            res = generate_integrated_research_report(
                output_path=out_md,
                tables_dir=empty_tables,
                figures_dir=empty_figures,
                strict=False,
            )
            self.assertTrue(out_md.exists())
            text = res["report_content"]
            for idx in range(1, 9):
                self.assertIn(f"## {idx}.", text)
            self.assertIn(ARTIFACT_NOT_YET_GENERATED, text)
            self.assertIn(EVIDENCE_GAP_DISCLAIMER, text)
            self.assertIn(CLINICAL_NON_DECISION_DISCLAIMER, text)
            self.assertEqual(len(res["missing_artifacts"]), 7)

    def test_end_to_end_integrated_report_from_synthetic_phase1_to_7_outputs(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            tables_dir = tmp_path / "tables"
            figures_dir = tmp_path / "figures"
            report_path = tmp_path / "reports" / "genoqc_cart_research_report.md"

            # Phase 2 synthetic atlas (strict 3-target scope)
            atlas_expr = pd.DataFrame(
                {
                    "CD19": [8.0, 9.0, 1.0],
                    "MS4A1": [0.2, 8.5, 0.1],
                    "CD22": [6.0, 8.0, 0.5],
                },
                index=["a1", "a2", "a3"],
            )
            atlas_meta = pd.DataFrame(
                {
                    "bcell_stage": ["Pro-B", "Mature Naive B", "Plasma Cell"],
                    "donor_id": ["D1", "D1", "D2"],
                    "tissue_origin": ["bone_marrow", "tonsil", "bone_marrow"],
                },
                index=["a1", "a2", "a3"],
            )
            atlas_res = run_bcell_development_atlas(
                expression_df=atlas_expr,
                metadata_df=atlas_meta,
                genes=["CD19", "MS4A1", "CD22"],
                output_tables_dir=tables_dir,
                dataset_accessions=["SYNTHETIC_ATLAS"],
                generate_figure=True,
                figure_path=figures_dir / "04_bcell_development_atlas.png",
            )

            # Phase 3 synthetic disease analyses (strict 3-target scope)
            lbcl = analyze_lbcl(
                expression_df=pd.DataFrame(
                    {"CD19": [8.0, 6.0], "MS4A1": [5.0, 9.0], "CD22": [7.5, 5.5]},
                    index=["l1", "l2"],
                ),
                metadata_df=pd.DataFrame(
                    {"donor_id": ["L1", "L2"], "subtype": ["GCB", "ABC"], "treatment_status": ["pre_treatment", "pre_treatment"]},
                    index=["l1", "l2"],
                ),
                dataset_accession="GSE182434",
                genes=["CD19", "MS4A1", "CD22"],
                require_manifest=True,
            )
            mcl = analyze_mcl(
                expression_df=pd.DataFrame(
                    {"CD19": [8.2, 8.4], "MS4A1": [9.0, 8.8], "CD22": [7.0, 7.2]},
                    index=["m1", "m2"],
                ),
                metadata_df=pd.DataFrame(
                    {"donor_id": ["M1", "M2"], "condition": ["malignant", "malignant"], "subtype": ["classical_nodal", "classical_nodal"]},
                    index=["m1", "m2"],
                ),
                dataset_accession="GSE32018",
                platform_type="bulk",
                genes=["CD19", "MS4A1", "CD22"],
                require_manifest=True,
            )
            ball = analyze_rr_ball(
                expression_df=pd.DataFrame(
                    {"CD19": [9.0, 1.5], "MS4A1": [0.5, 0.4], "CD22": [7.5, 7.0]},
                    index=["b1", "b2"],
                ),
                metadata_df=pd.DataFrame(
                    {"donor_id": ["B1", "B2"], "treatment_status": ["pre_treatment", "relapse"]},
                    index=["b1", "b2"],
                ),
                dataset_accession="GSE130116",
                genes=["CD19", "MS4A1", "CD22"],
                require_manifest=True,
            )
            dis_saved = save_disease_analysis_outputs(
                [lbcl, mcl, ball],
                output_tables_dir=tables_dir,
                generate_figure=True,
                figure_path=figures_dir / "05_disease_target_profiles.png",
            )

            # Phase 5 co-expression
            coexp_res = analyze_target_coexpression(
                "LBCL",
                combinations=[("CD19", "MS4A1")],
                expression_df=pd.DataFrame({"CD19": [4.0, 4.0, 0.0], "MS4A1": [4.0, 0.0, 4.0]}, index=["c1", "c2", "c3"]),
                metadata_df=pd.DataFrame({"donor_id": ["D1", "D1", "D2"], "subtype": ["ABC", "ABC", "GCB"]}, index=["c1", "c2", "c3"]),
                dataset_accession="GSE182434",
                require_manifest=True,
            )
            save_coexpression_outputs(
                coexp_res,
                output_tables_dir=tables_dir,
                generate_figure=True,
                figure_path=figures_dir / "07_target_coexpression_combinations.png",
            )

            # Phase 6 antigen escape
            canon_rec = SeqRecord(Seq("ATGGCCGCCTTTGGCGGCAAGAACCTGCTGGACTAA"), id="NM_001770.6_CDS")
            var_exp = {
                "record": SeqRecord(Seq("ATGGCCGCCTTTGGCGGCAACTAA"), id="XM_011534212.2"),
                "has_experimental_escape_evidence": True,
                "experimental_citation": "Sotillo et al., Cancer Discov 2015",
            }
            var_ptc = SeqRecord(Seq("ATGGCCGCCTAAGGCGGCAAGAACCTGCTGGACTAA"), id="ENST00000538922.5")
            qc_df = compare_transcript_variants(canon_rec, [var_exp, var_ptc], target_symbol="CD19")
            shifts_res = analyze_treatment_escape_shifts(
                "R/R B-ALL",
                expression_df=pd.DataFrame(
                    {
                        "CD19": [8.0, 8.2, 1.0, 1.2],
                        "MS4A1": [0.5, 0.6, 0.4, 0.5],
                        "CD22": [7.0, 7.1, 7.2, 7.0],
                    },
                    index=["s1", "s2", "s3", "s4"],
                ),
                metadata_df=pd.DataFrame(
                    {"donor_id": ["D1", "D2", "D1", "D2"], "treatment_status": ["pre_treatment", "pre_treatment", "relapse", "relapse"]},
                    index=["s1", "s2", "s3", "s4"],
                ),
                dataset_accession="GSE130116",
                require_manifest=True,
            )
            save_antigen_escape_outputs(
                transcript_qc_df=qc_df,
                treatment_shifts_result=shifts_res,
                output_tables_dir=tables_dir,
                generate_figure=True,
                figure_path=figures_dir / "08_antigen_escape_analysis.png",
            )

            # Phase 7 safety & TME
            safety_res = profile_normal_tissue_safety(
                targets=["CD19", "MS4A1", "CD22"],
                disease="R/R B-ALL",
                gtex_df=pd.DataFrame([{"gene_symbol": "CD19", "tissue": "spleen", "tpm": 40.0}]),
                hpa_df=pd.DataFrame([{"gene_symbol": "CD19", "tissue": "spleen", "protein_level": "High"}]),
                tissues=["spleen", "lung"],
            )
            tme_res = analyze_tme_context(
                "MCL",
                expression_df=pd.DataFrame(
                    {"CD3D": [5.0, 5.2], "PDCD1": [4.0, 4.2], "TCF7": [2.0, 2.1], "FOXP3": [3.0, 3.2]},
                    index=["t1", "t2"],
                ),
                metadata_df=pd.DataFrame({"donor_id": ["M1", "M2"], "subtype": ["classical_nodal", "classical_nodal"]}, index=["t1", "t2"]),
                dataset_accession="GSE184031",
                tme_only_mode=True,
                require_manifest=True,
            )
            save_safety_immunology_outputs(
                safety_result=safety_res,
                tme_result=tme_res,
                output_tables_dir=tables_dir,
                generate_figure=True,
                figure_path=figures_dir / "09_safety_and_tme_context.png",
            )

            # Phase 8 integrated report (strict=True)
            rep = generate_integrated_research_report(
                output_path=report_path,
                tables_dir=tables_dir,
                figures_dir=figures_dir,
                strict=True,
            )

            self.assertTrue(report_path.exists())
            self.assertTrue(rep["provenance_path"].exists())
            self.assertEqual(rep["missing_artifacts"], [])

            text = report_path.read_text(encoding="utf-8")
            self.assertNotIn(ARTIFACT_NOT_YET_GENERATED, text)
            for idx in range(1, 9):
                self.assertIn(f"## {idx}.", text)
            for tag in (
                "experimentally_demonstrated_escape",
                "predicted_structural_or_orf_impact",
                "computational_observation",
                "preclinical_evidence",
                "clinical_evidence",
                "mechanistic_hypothesis",
                "GSE184031",
                EVIDENCE_GAP_DISCLAIMER,
                CLINICAL_NON_DECISION_DISCLAIMER,
            ):
                self.assertIn(tag, text)

            prov_loaded = json.loads(rep["provenance_path"].read_text(encoding="utf-8"))
            self.assertIn(EVIDENCE_GAP_DISCLAIMER, prov_loaded["evidence_gap_disclaimers"])
            self.assertIn(CLINICAL_NON_DECISION_DISCLAIMER, prov_loaded["evidence_gap_disclaimers"])

    def test_legacy_eleven_target_outputs_excluded_from_revised_report(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            tables_dir = tmp_path / "tables"
            tables_dir.mkdir(parents=True, exist_ok=True)
            figures_dir = tmp_path / "figures"
            figures_dir.mkdir(parents=True, exist_ok=True)
            out_md = tmp_path / "reports" / "revised_report.md"

            # Write legacy 11-target outputs that must be preserved on disk but excluded from the new report
            pd.DataFrame(
                [
                    {
                        "disease": "LBCL",
                        "disease_category": "B-cell lymphoma",
                        "dataset_accession": "GSE182434",
                        "platform_type": "scrna_seq",
                        "stratum_label": "ABC",
                        "gene_symbol": "CD79B",
                        "is_cart_surface_target": True,
                        "donor_count": 3,
                        "rna_mean_expression": 2.24,
                        "rna_pct_expressing": 94.9,
                    }
                ]
            ).to_csv(tables_dir / "disease_expression_summary.csv", index=False)
            pd.DataFrame(
                [{"disease": "LBCL", "target_symbol": "CD79B", "dim01_mean_expression": 2.24}]
            ).to_csv(tables_dir / "target_discovery_evidence_matrix.csv", index=False)
            pd.DataFrame(
                [{"sequence_type": "mRNA", "total_sequences": 11}]
            ).to_csv(tables_dir / "genoqc_all_surface_summary_statistics.csv", index=False)

            # Strict mode refuses to generate a report from legacy 11-target tables
            with self.assertRaises(FileNotFoundError):
                generate_integrated_research_report(
                    output_path=out_md,
                    tables_dir=tables_dir,
                    figures_dir=figures_dir,
                    strict=True,
                )

            # Non-strict mode isolates legacy files and excludes their rows from the report
            res = generate_integrated_research_report(
                output_path=out_md,
                tables_dir=tables_dir,
                figures_dir=figures_dir,
                strict=False,
            )
            self.assertIn("disease_expression_summary.csv", res["legacy_excluded_artifacts"])
            self.assertIn("target_discovery_evidence_matrix.csv", res["legacy_excluded_artifacts"])
            self.assertIn("genoqc_all_surface_summary_statistics.csv", res["legacy_excluded_artifacts"])
            self.assertEqual(res["validated_tables"], [])

            text = res["report_content"]
            self.assertIn(ARTIFACT_NOT_YET_GENERATED, text)
            self.assertNotIn("2.24", text)
            self.assertNotIn("CD79B", text)
            # Legacy files remain preserved on disk (never silently deleted)
            self.assertTrue((tables_dir / "disease_expression_summary.csv").exists())
            self.assertTrue((tables_dir / "target_discovery_evidence_matrix.csv").exists())


if __name__ == "__main__":
    unittest.main()
