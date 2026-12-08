"""Deterministic offline unit tests for Phase 6 (src/antigen_escape.py and Figure 8)."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.antigen_escape import (  # noqa: E402
    ANTIGEN_ESCAPE_CAVEATS,
    analyze_fasta_transcript_variants,
    analyze_treatment_escape_shifts,
    classify_isoform_evidence,
    compare_transcript_variants,
    save_antigen_escape_outputs,
    validate_isoform_identifiers,
)
from src.genoqc import analyze_single_sequence  # noqa: E402
from src.provenance import EVIDENCE_GAP_DISCLAIMER  # noqa: E402


class TestAntigenEscapeAndTranscriptIntegrity(unittest.TestCase):
    """Offline tests for isoform ORF QC, evidentiary tags, relapse shifts, and Figure 8."""

    def test_reuses_genoqc_metrics_and_detects_ptc_frameshift_and_truncation(self):
        # Canonical 12-codon (36 bp, 11 aa) synthetic CD19 CDS
        canon_seq = "ATGGCCGCCTTTGGCGGCAAGAACCTGCTGGACTAA"
        canon_rec = SeqRecord(Seq(canon_seq), id="NM_001770.6_CDS")
        genoqc_canon = analyze_single_sequence(canon_rec, sequence_type="CDS")

        # Variant 1: Experimentally cited exon-2 skipping truncation (24 bp, 7 aa, valid ORF)
        v_exp_rec = SeqRecord(Seq("ATGGCCGCCTTTGGCGGCAACTAA"), id="XM_011534212.2")
        # Variant 2: Internal premature stop codon PTC at codon 4 (TAA)
        v_ptc_rec = SeqRecord(Seq("ATGGCCGCCTAAGGCGGCAAGAACCTGCTGGACTAA"), id="ENST00000538922.5")
        # Variant 3: 1-bp deletion frameshift (35 bp -> not multiple of 3)
        v_fs_rec = SeqRecord(Seq("ATGGCCGCCTTTGGCGCAAGAACCTGCTGGACTAA"), id="NM_001770.7")
        # Variant 4: Synonymous intact alternative transcript (36 bp, 11 aa, valid ORF)
        v_unver_rec = SeqRecord(Seq("ATGGCTGCTTTTGGCGGCAAGAACCTGCTGGACTAA"), id="NM_001385732.1")

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            canon_fa = tmp_path / "cd19_canon.fasta"
            var_fa = tmp_path / "cd19_variants.fasta"
            SeqIO.write([canon_rec], canon_fa, "fasta")
            SeqIO.write([v_exp_rec, v_ptc_rec, v_fs_rec, v_unver_rec], var_fa, "fasta")

            qc_df = analyze_fasta_transcript_variants(
                canon_fa,
                var_fa,
                target_symbol="CD19",
                canonical_protein_id="NP_001761.3",
                disease="R/R B-ALL",
                variant_annotations={
                    "XM_011534212.2": {
                        "exon_event": "exon2_skipping",
                        "extracellular_domain_disrupted": True,
                        "has_experimental_escape_evidence": True,
                        "experimental_citation": "Sotillo et al., Cancer Discov 2015",
                    },
                    "ENST00000538922.5": {"exon_event": "intron_retention_ptc"},
                    "NM_001770.7": {"exon_event": "frameshift_1bp_del"},
                    "NM_001385732.1": {"exon_event": "5utr_or_synonymous_isoform"},
                },
            )

        self.assertEqual(len(qc_df), 5)
        canon_row = qc_df[qc_df["is_canonical_reference"]].iloc[0]
        self.assertEqual(canon_row["sequence_length_bp"], genoqc_canon["sequence_length_bp"])
        self.assertEqual(canon_row["GC_percentage"], genoqc_canon["GC_percentage"])
        self.assertEqual(canon_row["evidence_classification"], "canonical_reference")

        exp_row = qc_df[qc_df["transcript_id"] == "XM_011534212.2"].iloc[0]
        self.assertEqual(exp_row["evidence_classification"], "experimentally_demonstrated_escape")
        self.assertEqual(exp_row["delta_aa"], -4)
        self.assertFalse(exp_row["protein_validation_required"])

        ptc_row = qc_df[qc_df["transcript_id"] == "ENST00000538922.5"].iloc[0]
        self.assertEqual(ptc_row["evidence_classification"], "predicted_structural_or_orf_impact")
        self.assertTrue(ptc_row["premature_stop_codon_detected"])
        self.assertTrue(ptc_row["cds_has_internal_stop"])
        self.assertEqual(ptc_row["first_stop_aa_position"], 4)
        self.assertTrue(ptc_row["protein_validation_required"])

        fs_row = qc_df[qc_df["transcript_id"] == "NM_001770.7"].iloc[0]
        self.assertEqual(fs_row["evidence_classification"], "predicted_structural_or_orf_impact")
        self.assertTrue(fs_row["frameshift_detected"])
        self.assertFalse(fs_row["cds_multiple_of_3"])

        unver_row = qc_df[qc_df["transcript_id"] == "NM_001385732.1"].iloc[0]
        self.assertEqual(unver_row["evidence_classification"], "transcript_isoform_observed_unverified")
        self.assertTrue(unver_row["cds_valid_orf"])
        self.assertEqual(unver_row["delta_aa"], 0)
        self.assertTrue(unver_row["protein_validation_required"])

        # Also verify MS4A1 & CD22 work seamlessly
        ms4a1_canon = SeqRecord(Seq(canon_seq), id="NM_152866.3_CDS")
        cd22_canon = SeqRecord(Seq(canon_seq), id="NM_001771.4_CDS")
        self.assertEqual(
            len(compare_transcript_variants(ms4a1_canon, [v_unver_rec], target_symbol="MS4A1")),
            2,
        )
        self.assertEqual(
            len(compare_transcript_variants(cd22_canon, [v_ptc_rec], target_symbol="CD22")),
            2,
        )

    def test_rejects_invalid_identifiers_non_human_and_uncited_escape_claims(self):
        for bad_tx in ("INVALID_TX", "NM_001770", ""):
            with self.subTest(tx=bad_tx):
                with self.assertRaises(ValueError):
                    validate_isoform_identifiers(bad_tx, target_symbol="CD19")

        # Intracellular marker rejected
        with self.assertRaises(ValueError):
            validate_isoform_identifiers("NM_016734.3", target_symbol="PAX5")

        # Non-human organism / tax_id rejected
        canon_rec = SeqRecord(Seq("ATGGCCTAA"), id="NM_001770.6_CDS")
        with self.assertRaises(ValueError):
            compare_transcript_variants(
                canon_rec,
                [],
                target_symbol="CD19",
                organism="Mus musculus",
                tax_id=10090,
            )

        # Cannot label experimentally_demonstrated_escape without experimental_citation
        with self.assertRaises(ValueError):
            classify_isoform_evidence(
                starts_with_atg=True,
                frameshift_detected=False,
                premature_stop_detected=False,
                has_terminal_stop=True,
                delta_aa=-50,
                has_experimental_escape_evidence=True,
                experimental_citation="",
            )

    def test_detects_coordinated_cd19_pax5_ebf1_downregulation_at_relapse(self):
        # Unequal cells per donor in pre_treatment vs relapse; coordinated CD19 + PAX5 + EBF1 + TCF3 loss
        genes = ["CD19", "MS4A1", "CD22", "CD72", "CD24", "PAX5", "EBF1", "TCF3", "IKZF1"]
        rows = []
        cids = []
        donors = []
        treats = []

        # Pre-treatment: P1 (10 cells), P2 (2 cells)
        for d_id, n_cells in (("P1", 10), ("P2", 2)):
            for i in range(n_cells):
                cids.append(f"{d_id}_pre_{i}")
                donors.append(d_id)
                treats.append("diagnosis")
                rows.append([8.0, 0.2, 7.0, 6.5, 7.5, 8.5, 8.0, 7.5, 7.0])

        # Relapse: P1 (2 cells), P2 (10 cells) -> CD19, PAX5, EBF1, TCF3 drop sharply; CD22 & CD72 preserved
        for d_id, n_cells in (("P1", 2), ("P2", 10)):
            for i in range(n_cells):
                cids.append(f"{d_id}_rel_{i}")
                donors.append(d_id)
                treats.append("relapse")
                rows.append([1.0, 0.1, 7.2, 6.8, 7.2, 1.5, 1.8, 2.0, 6.8])

        expr_df = pd.DataFrame(rows, index=cids, columns=genes)
        meta_df = pd.DataFrame({"donor_id": donors, "treatment_status": treats}, index=cids)

        res = analyze_treatment_escape_shifts(
            "R/R B-ALL",
            expression_df=expr_df,
            metadata_df=meta_df,
            dataset_accession="GSE130116",
            require_manifest=True,
        )
        plast = res["lineage_plasticity_summary"]
        self.assertEqual(plast["lineage_plasticity_flag"], "suspected_lineage_plasticity_signature")
        self.assertTrue(plast["orthogonal_confirmation_required"])
        self.assertIn("CD19", plast["downregulated_primary_targets"])
        self.assertEqual(set(plast["downregulated_identity_regulators"]), {"PAX5", "EBF1", "TCF3"})

        shifts = res["shifts_df"]
        cd19_row = shifts[shifts["gene_symbol"] == "CD19"].iloc[0]
        cd22_row = shifts[shifts["gene_symbol"] == "CD22"].iloc[0]
        self.assertAlmostEqual(cd19_row["delta_mean"], -7.0)
        self.assertEqual(cd19_row["shift_direction"], "downregulated_at_relapse")
        self.assertEqual(cd22_row["shift_direction"], "stable_or_minimal_change")

        # Negative control: CD19 drops alone without PAX5/EBF1/TCF3/IKZF1 downregulation
        isolated_expr = expr_df.copy()
        for idx, cid in enumerate(cids):
            if "rel" in cid:
                isolated_expr.loc[cid, ["PAX5", "EBF1", "TCF3"]] = [8.5, 8.0, 7.5]
        neg_res = analyze_treatment_escape_shifts(
            "R/R B-ALL",
            expression_df=isolated_expr,
            metadata_df=meta_df,
            dataset_accession="GSE130116",
        )
        self.assertEqual(
            neg_res["lineage_plasticity_summary"]["lineage_plasticity_flag"],
            "not_detected",
        )

    def test_end_to_end_csv_provenance_and_two_panel_figure_in_tempdir(self):
        canon_rec = SeqRecord(Seq("ATGGCCGCCTTTGGCGGCAAGAACCTGCTGGACTAA"), id="NM_001770.6_CDS")
        v_ptc = SeqRecord(Seq("ATGGCCGCCTAAGGCGGCAAGAACCTGCTGGACTAA"), id="ENST00000538922.5")
        v_exp = {
            "record": SeqRecord(Seq("ATGGCCGCCTTTGGCGGCAACTAA"), id="XM_011534212.2"),
            "has_experimental_escape_evidence": True,
            "experimental_citation": "Sotillo et al., Cancer Discov 2015",
        }
        qc_df = compare_transcript_variants(canon_rec, [v_exp, v_ptc], target_symbol="CD19")

        genes = ["CD19", "MS4A1", "CD22", "CD72", "PAX5", "EBF1"]
        expr = pd.DataFrame(
            [
                [8.0, 0.5, 7.0, 6.5, 8.5, 8.0],
                [8.2, 0.4, 7.2, 6.7, 8.7, 8.1],
                [1.2, 0.3, 6.9, 6.8, 2.0, 2.1],
                [1.4, 0.2, 7.1, 6.6, 2.2, 2.3],
            ],
            index=["c1", "c2", "c3", "c4"],
            columns=genes,
        )
        meta = pd.DataFrame(
            {
                "donor_id": ["D1", "D2", "D1", "D2"],
                "treatment_status": ["pre_treatment", "pre_treatment", "relapse", "relapse"],
            },
            index=["c1", "c2", "c3", "c4"],
        )
        shifts_res = analyze_treatment_escape_shifts(
            "R/R B-ALL",
            expression_df=expr,
            metadata_df=meta,
            dataset_accession="GSE130116",
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            tables_dir = tmp_path / "tables"
            fig_path = tmp_path / "figures" / "08_antigen_escape_analysis.png"

            saved = save_antigen_escape_outputs(
                transcript_qc_df=qc_df,
                treatment_shifts_result=shifts_res,
                output_tables_dir=tables_dir,
                generate_figure=True,
                figure_path=fig_path,
            )

            self.assertTrue(saved["transcript_qc_path"].exists())
            self.assertTrue(saved["treatment_shifts_path"].exists())
            self.assertTrue(saved["provenance_path"].exists())
            self.assertTrue(fig_path.exists())
            self.assertEqual(fig_path.read_bytes()[:8], b"\x89PNG\r\n\x1a\n")

            prov = json.loads(saved["provenance_path"].read_text(encoding="utf-8"))
            self.assertIn(EVIDENCE_GAP_DISCLAIMER, prov["evidence_gap_disclaimers"])
            for caveat in ANTIGEN_ESCAPE_CAVEATS:
                self.assertIn(caveat, prov["evidence_gap_disclaimers"])


if __name__ == "__main__":
    unittest.main()
