"""Deterministic offline unit tests for Phase 7 target transcript integrity and variant evidence."""

from __future__ import annotations

import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.antigen_escape import (  # noqa: E402
    ALPHAGENOME_ATLAS_RELEASE,
    ALPHAGENOME_MODEL_VERSION,
    AVI_PREDICTION_TYPE,
    EVIDENCE_CATEGORIES,
    PINNED_ALPHAGENOME_SDK_VERSION,
    audit_alphamissense_totals,
    classify_isoform_evidence,
    compare_transcript_variants,
    run_canonical_three_target_transcript_qc,
    summarize_variant_impact_from_records,
    validate_canonical_mane_transcript_integrity,
    validate_variant_records_table,
    validate_verifiable_citation,
)
from src.data_acquisition.variant_fetcher import fetch_alphagenome_avi_three_targets  # noqa: E402


class TestPhase7TranscriptAndVariantEvidence(unittest.TestCase):
    """Enforce strict Phase 7 invariants across transcripts, AlphaMissense, AlphaGenome, and citations."""

    def test_canonical_mane_select_transcript_integrity_and_boundary_validation(self) -> None:
        df = run_canonical_three_target_transcript_qc()
        self.assertEqual(list(df["target_symbol"]), ["CD19", "MS4A1", "CD22"])
        self.assertTrue((df["transcript_status"] == "MANE Select").all())
        self.assertTrue((df["cds_boundaries_verified_in_mrna"] == True).all())  # noqa: E712
        self.assertTrue((df["cds_starts_with_atg"] == True).all())  # noqa: E712
        self.assertTrue((df["cds_multiple_of_3"] == True).all())  # noqa: E712
        self.assertTrue((df["cds_has_terminal_stop"] == True).all())  # noqa: E712
        self.assertTrue((df["cds_has_internal_stop"] == False).all())  # noqa: E712
        self.assertTrue((df["cds_valid_orf"] == True).all())  # noqa: E712
        self.assertTrue((df["translated_protein_starts_with_M"] == True).all())  # noqa: E712
        self.assertTrue((df["tumor_specific_variation_inferred"] == False).all())  # noqa: E712
        self.assertTrue((df["evidence_category"] == "canonical_reference").all())

        # Negative guards: boundary mismatch, internal stop, frameshift, retired target
        good_cds = SeqRecord(Seq("ATGGCCTAA"), id="NM_001770.6_CDS")
        bad_mrna = SeqRecord(Seq("AAAAATTTT"), id="NM_001770.6")
        with self.assertRaises(ValueError):
            validate_canonical_mane_transcript_integrity(
                "CD19",
                bad_mrna,
                good_cds,
                protein_accession="NP_001761.3",
            )

        internal_stop_cds = SeqRecord(Seq("ATGTAATCCTAA"), id="NM_001770.6_CDS")
        internal_stop_mrna = SeqRecord(Seq("GGGATGTAATCCTAAAAA"), id="NM_001770.6")
        with self.assertRaises(ValueError):
            validate_canonical_mane_transcript_integrity(
                "CD19",
                internal_stop_mrna,
                internal_stop_cds,
                protein_accession="NP_001761.3",
            )

        with self.assertRaises(ValueError):
            validate_canonical_mane_transcript_integrity(
                "ROR1",
                SeqRecord(Seq("GGGATGGCCTAA"), id="NM_005012.4"),
                SeqRecord(Seq("ATGGCCTAA"), id="NM_005012.4_CDS"),
                protein_accession="NP_005003.2",
            )

    def test_alphamissense_82593_audit_and_strict_three_target_32300(self) -> None:
        am_records_path = Path("data/raw/reference/phase7_alphamissense_three_targets_variants.csv.gz")
        am_records = pd.read_csv(am_records_path) if am_records_path.exists() else None
        audit_df = audit_alphamissense_totals(three_target_variants_df=am_records)

        legacy_row = audit_df[audit_df["target_symbol"] == "LEGACY_11_TARGET_TOTAL"].iloc[0]
        active_row = audit_df[audit_df["target_symbol"] == "ACTIVE_3_TARGET_TOTAL"].iloc[0]
        self.assertEqual(int(legacy_row["table_total_scored_variants"]), 82593)
        self.assertIn("+5000", str(legacy_row["audit_note"]))
        self.assertEqual(int(active_row["table_total_scored_variants"]), 32300)
        self.assertTrue(bool(legacy_row["matches_19x_rule"]))
        self.assertTrue(bool(active_row["matches_19x_rule"]))

    def test_individual_variant_record_schema_provenance_and_origin_distinction(self) -> None:
        sample_records = pd.DataFrame(
            [
                {
                    "target_symbol": "CD19",
                    "reference_genome": "GRCh38",
                    "genomic_coordinate": "chr16:28932088",
                    "reference_allele": "G",
                    "alternate_allele": "T",
                    "transcript_id": "NM_001770.6",
                    "protein_id": "NP_001761.3",
                    "prediction_model": "AlphaGenome_AVI",
                    "model_or_package_version": f"{ALPHAGENOME_MODEL_VERSION} | SDK {PINNED_ALPHAGENOME_SDK_VERSION}",
                    "alphagenome_model_version": ALPHAGENOME_MODEL_VERSION,
                    "alphagenome_atlas_release": ALPHAGENOME_ATLAS_RELEASE,
                    "avi_prediction_type": AVI_PREDICTION_TYPE,
                    "alphagenome_sdk_version": PINNED_ALPHAGENOME_SDK_VERSION,
                    "score": 42.54,
                    "source": "https://deepmind.google.com/science/alphagenome/atlas?q=chr16:28932088:G>T&m=variant",
                    "scoring_timestamp": "2026-12-08T19:39:07+00:00",
                    "variant_origin_class": "theoretically_enumerated_genomic_snv",
                    "evidence_category": "predicted_structural_or_regulatory_impact",
                },
                {
                    "target_symbol": "MS4A1",
                    "reference_genome": "GRCh38",
                    "genomic_coordinate": "not_applicable_protein_level_aa_substitution",
                    "reference_allele": "not_applicable_protein_level_aa_substitution",
                    "alternate_allele": "not_applicable_protein_level_aa_substitution",
                    "transcript_id": "NM_152866.3",
                    "protein_id": "NP_690605.1",
                    "prediction_model": "AlphaMissense",
                    "model_or_package_version": "AlphaMissense_v1_AFDB_v4",
                    "score": 0.9833,
                    "source": "https://alphafold.ebi.ac.uk/files/AF-P11836-F1-aa-substitutions.csv",
                    "scoring_timestamp": "2026-12-08T19:39:05+00:00",
                    "variant_origin_class": "theoretically_enumerated_aa_substitution",
                    "evidence_category": "predicted_structural_or_regulatory_impact",
                },
            ]
        )

        validated = validate_variant_records_table(sample_records)
        self.assertTrue(validated["is_theoretically_enumerated"].all())
        self.assertFalse(validated["is_observed_human_or_tumor_variant"].any())

        # Must fail when requiring observed human/tumor variants on theoretical saturation records
        with self.assertRaises(ValueError):
            validate_variant_records_table(sample_records, require_observed=True)

        # Must reject retired alternative target
        bad_target = sample_records.copy()
        bad_target.loc[0, "target_symbol"] = "CD38"
        with self.assertRaises(ValueError):
            validate_variant_records_table(bad_target)

        # Must reject missing provenance field (e.g. scoring_timestamp)
        bad_prov = sample_records.drop(columns=["scoring_timestamp"])
        with self.assertRaises(ValueError):
            validate_variant_records_table(bad_prov)

        # Must reject aggregate-only summary disguised as per-variant table
        agg_df = pd.DataFrame([{"target_symbol": "CD19", "total_scored_variants": 10564}])
        with self.assertRaises(ValueError):
            validate_variant_records_table(agg_df)

        # Summarize directly from individual records
        summary_df = summarize_variant_impact_from_records(
            alphamissense_records_df=validated[validated["prediction_model"] == "AlphaMissense"],
            alphagenome_records_df=validated[validated["prediction_model"] == "AlphaGenome_AVI"],
            api_key_configured=True,
        )
        self.assertEqual(set(summary_df["target_symbol"]), {"CD19", "MS4A1"})
        self.assertTrue((summary_df["evidence_category"] == "predicted_structural_or_regulatory_impact").all())
        self.assertFalse(summary_df["is_observed_human_or_tumor_variant"].any())
        self.assertEqual(summary_df.loc[summary_df["target_symbol"] == "CD19", "alphagenome_sdk_version"].iloc[0], "2.1.0")

    def test_alphagenome_version_fields_and_no_fabrication_without_api_key(self) -> None:
        with patch.dict(os.environ, {}, clear=True):
            with patch("src.data_acquisition.variant_fetcher._resolve_api_key", return_value=None):
                res = fetch_alphagenome_avi_three_targets()
                self.assertEqual(res["status"], "unavailable_pending_api_key")
                self.assertIsNone(res["input_variants_path"])
                self.assertIsNone(res["scored_variants_path"])

        self.assertNotEqual(ALPHAGENOME_MODEL_VERSION, ALPHAGENOME_ATLAS_RELEASE)
        self.assertNotEqual(ALPHAGENOME_MODEL_VERSION, PINNED_ALPHAGENOME_SDK_VERSION)
        self.assertNotEqual(AVI_PREDICTION_TYPE, ALPHAGENOME_ATLAS_RELEASE)

    def test_three_evidence_categories_and_verifiable_citation_enforcement(self) -> None:
        self.assertEqual(
            EVIDENCE_CATEGORIES,
            (
                "observed_transcript_variation",
                "predicted_structural_or_regulatory_impact",
                "experimentally_demonstrated_antigen_escape",
            ),
        )

        for bad_cite in ("", "TBD", "unverified", "none", "placeholder", "No year here"):
            with self.subTest(cite=bad_cite):
                with self.assertRaises(ValueError):
                    validate_verifiable_citation(bad_cite)

        self.assertEqual(
            validate_verifiable_citation("DOI: 10.1158/2159-8290.CD-15-1020"),
            "DOI: 10.1158/2159-8290.CD-15-1020",
        )
        ev_cls, _ = classify_isoform_evidence(
            starts_with_atg=True,
            frameshift_detected=False,
            premature_stop_detected=False,
            has_terminal_stop=True,
            delta_aa=-50,
            has_experimental_escape_evidence=True,
            experimental_citation="PMID: 26566879",
        )
        self.assertEqual(ev_cls, "experimentally_demonstrated_escape")

        canon_rec = SeqRecord(Seq("ATGGCCGCCTTTGGCGGCAAGAACCTGCTGGACTAA"), id="NM_001770.6_CDS")
        obs_rec = SeqRecord(Seq("ATGGCTGCTTTTGGCGGCAAGAACCTGCTGGACTAA"), id="NM_001385732.1")
        pred_rec = SeqRecord(Seq("ATGGCCGCCTAAGGCGGCAAGAACCTGCTGGACTAA"), id="ENST00000538922.5")
        exp_rec = {
            "record": SeqRecord(Seq("ATGGCCGCCTTTGGCGGCAACTAA"), id="XM_011534212.2"),
            "has_experimental_escape_evidence": True,
            "experimental_citation": "Sotillo et al., Cancer Discov 2015 (PMID: 26566879)",
        }
        df = compare_transcript_variants(
            canon_rec,
            [obs_rec, pred_rec, exp_rec],
            target_symbol="CD19",
            canonical_protein_id="NP_001761.3",
        )
        cats = dict(zip(df["transcript_id"], df["evidence_category"]))
        self.assertEqual(cats["NM_001770.6_CDS"], "canonical_reference")
        self.assertEqual(cats["NM_001385732.1"], "observed_transcript_variation")
        self.assertEqual(cats["ENST00000538922.5"], "predicted_structural_or_regulatory_impact")
        self.assertEqual(cats["XM_011534212.2"], "experimentally_demonstrated_antigen_escape")


if __name__ == "__main__":
    unittest.main()
