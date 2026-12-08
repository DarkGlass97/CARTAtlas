"""Deterministic offline unit tests for baseline RefSeq acquisition, sequence QC, and legacy report validation."""

import sys
import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch
import pandas as pd
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation, BeforePosition
from Bio.SeqRecord import SeqRecord

# Add project root directory to Python module search path
PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from src.genoqc import analyze_single_sequence, calculate_n50_l50, validate_pipeline_dataset
from src.fetch_ncbi_data import (
    select_and_validate_transcript,
    validate_cds_and_protein,
    extract_utr_lengths,
)
from src.generate_report import validate_report_inputs


def _make_mock_genbank_record(
    acc: str = "NM_001770.6",
    gene_symbol: str = "CD19",
    gene_id: int = 930,
    organism: str = "Homo sapiens",
    tax_id: int = 9606,
    keywords: list[str] | None = None,
    comment: str = "",
    utr5: str = "AAACCC",
    cds_seq: str = "ATGGCCTAA",
    utr3: str = "GGGTTT",
    protein_id: str = "NP_001761.3",
    protein_translation: str | None = None,
    strand: int = 1,
) -> SeqRecord:
    """Create a synthetic GenBank-like SeqRecord for deterministic unit testing."""
    full_seq = Seq(utr5 + cds_seq + utr3)
    rec = SeqRecord(full_seq, id=acc, name=gene_symbol)
    rec.annotations["organism"] = organism
    rec.annotations["keywords"] = keywords if keywords is not None else ["RefSeq", "MANE Select"]
    rec.annotations["comment"] = comment

    if protein_translation is None:
        translated = str(Seq(cds_seq).translate(table=1, to_stop=False))
        protein_translation = translated[:-1] if translated.endswith("*") else translated

    cds_start = len(utr5)
    cds_end = cds_start + len(cds_seq)

    source_feat = SeqFeature(
        FeatureLocation(0, len(full_seq), strand=1),
        type="source",
        qualifiers={"db_xref": [f"taxon:{tax_id}"]},
    )
    gene_feat = SeqFeature(
        FeatureLocation(0, len(full_seq), strand=1),
        type="gene",
        qualifiers={"gene": [gene_symbol], "db_xref": [f"GeneID:{gene_id}"]},
    )
    cds_feat = SeqFeature(
        FeatureLocation(cds_start, cds_end, strand=strand),
        type="CDS",
        qualifiers={
            "gene": [gene_symbol],
            "db_xref": [f"GeneID:{gene_id}"],
            "protein_id": [protein_id],
            "translation": [protein_translation],
        },
    )
    rec.features = [source_feat, gene_feat, cds_feat]
    return rec


class TestGenoQCSequenceMetrics(unittest.TestCase):
    """Deterministic unit tests for nucleotide QC metrics and edge cases."""

    def test_clean_cds_sequence_and_translation(self):
        synthetic_record = SeqRecord(Seq("ATGGCCTAA"), id="SYNTHETIC_CDS_01")
        result = analyze_single_sequence(synthetic_record, sequence_type="CDS")

        self.assertEqual(result["sequence_length_bp"], 9)
        self.assertEqual(result["GC_percentage"], 44.44)
        self.assertEqual(result["AT_percentage"], 55.56)
        self.assertEqual(result["N_percentage"], 0.0)
        self.assertEqual(result["iupac_ambiguous_percentage"], 0.0)
        self.assertEqual(result["total_ambiguous_percentage"], 0.0)
        self.assertEqual(result["valid_nucleotide_percentage"], 100.0)
        self.assertTrue(result["cds_starts_with_atg"])
        self.assertTrue(result["cds_multiple_of_3"])
        self.assertTrue(result["cds_has_terminal_stop"])
        self.assertFalse(result["cds_has_internal_stop"])
        self.assertTrue(result["cds_valid_orf"])
        self.assertEqual(result["translated_protein_length_aa"], 2)

    def test_ambiguous_bases_calculations_and_gc_denominator(self):
        # 6 valid bases (4 GC, 2 AT) + 2 N + 1 R (IUPAC) = 9 total bases
        synthetic_record = SeqRecord(Seq("ATGCGCNNR"), id="SYNTHETIC_AMBIG_02")
        result = analyze_single_sequence(synthetic_record, sequence_type="mRNA")

        self.assertEqual(result["sequence_length_bp"], 9)
        self.assertEqual(result["N_count"], 2)
        self.assertEqual(result["other_ambiguous_count"], 1)
        self.assertEqual(result["total_ambiguous_count"], 3)
        self.assertEqual(result["GC_percentage"], 66.67)
        self.assertEqual(result["AT_percentage"], 33.33)
        self.assertEqual(result["N_percentage"], 22.22)
        self.assertEqual(result["iupac_ambiguous_percentage"], 11.11)
        self.assertEqual(result["total_ambiguous_percentage"], 33.33)
        self.assertEqual(result["valid_nucleotide_percentage"], 66.67)

    def test_empty_sequence_handling(self):
        empty_mrna = SeqRecord(Seq(""), id="EMPTY_MRNA")
        res_mrna = analyze_single_sequence(empty_mrna, sequence_type="mRNA")
        self.assertEqual(res_mrna["sequence_length_bp"], 0)
        self.assertEqual(res_mrna["GC_percentage"], 0.0)
        self.assertEqual(res_mrna["N_percentage"], 0.0)
        self.assertEqual(res_mrna["valid_nucleotide_percentage"], 0.0)

        empty_cds = SeqRecord(Seq(""), id="EMPTY_CDS")
        res_cds = analyze_single_sequence(empty_cds, sequence_type="CDS")
        self.assertFalse(res_cds["cds_starts_with_atg"])
        self.assertFalse(res_cds["cds_multiple_of_3"])
        self.assertFalse(res_cds["cds_has_terminal_stop"])
        self.assertFalse(res_cds["cds_valid_orf"])

    def test_lowercase_sequence_handling(self):
        lowercase_cds = SeqRecord(Seq("atggcctaa"), id="LOWER_CDS")
        result = analyze_single_sequence(lowercase_cds, sequence_type="CDS")
        self.assertEqual(result["A_count"], 3)
        self.assertEqual(result["T_count"], 2)
        self.assertEqual(result["G_count"], 2)
        self.assertEqual(result["C_count"], 2)
        self.assertEqual(result["GC_percentage"], 44.44)
        self.assertTrue(result["cds_valid_orf"])

    def test_rna_u_and_invalid_characters(self):
        synthetic_record = SeqRecord(Seq("AUGCX1"), id="SYNTHETIC_INVALID_03")
        result = analyze_single_sequence(synthetic_record, sequence_type="mRNA")

        self.assertEqual(result["U_count"], 1)
        self.assertEqual(result["T_count"], 0)
        self.assertEqual(result["invalid_char_count"], 2)
        self.assertEqual(result["invalid_chars_found"], "1,X")

    def test_cds_invalid_cases(self):
        # Missing ATG
        no_atg = analyze_single_sequence(SeqRecord(Seq("GTGGCCTAA"), id="NO_ATG"), sequence_type="CDS")
        self.assertFalse(no_atg["cds_starts_with_atg"])
        self.assertFalse(no_atg["cds_valid_orf"])

        # Missing terminal stop codon
        no_stop = analyze_single_sequence(SeqRecord(Seq("ATGGCCGCC"), id="NO_STOP"), sequence_type="CDS")
        self.assertFalse(no_stop["cds_has_terminal_stop"])
        self.assertFalse(no_stop["cds_valid_orf"])

        # Internal in-frame stop codon
        internal_stop = analyze_single_sequence(SeqRecord(Seq("ATGTAAGCCTAA"), id="INT_STOP"), sequence_type="CDS")
        self.assertTrue(internal_stop["cds_has_internal_stop"])
        self.assertFalse(internal_stop["cds_valid_orf"])

        # Length not divisible by 3
        not_div3 = analyze_single_sequence(SeqRecord(Seq("ATGGCCTA"), id="NOT_DIV3"), sequence_type="CDS")
        self.assertFalse(not_div3["cds_multiple_of_3"])
        self.assertFalse(not_div3["cds_valid_orf"])

    def test_n50_l50_calculation(self):
        n50, l50 = calculate_n50_l50([100, 400, 200, 300])
        self.assertEqual(n50, 300)
        self.assertEqual(l50, 2)


class TestGenoQCBioAndPipelineValidation(unittest.TestCase):
    """Unit tests for transcript selection, Gene ID, protein match, UTRs, and fail-fast behavior."""

    TARGET_CD19 = {
        "target_antigen": "CD19",
        "gene_symbol": "CD19",
        "ncbi_gene_id": 930,
        "organism": "Homo sapiens",
        "tax_id": 9606,
    }

    def test_valid_mane_select_and_utr_extraction(self):
        rec = _make_mock_genbank_record(utr5="AAACCC", cds_seq="ATGGCCTAA", utr3="GGGGTTTT")
        res = select_and_validate_transcript(self.TARGET_CD19, [rec])
        self.assertEqual(res["mrna_record"].id, "NM_001770.6")
        self.assertEqual(res["protein_accession_version"], "NP_001761.3")
        self.assertEqual(res["protein_comparison_status"], "EXACT_MATCH")
        self.assertEqual(res["utr5_length_bp"], 6)
        self.assertEqual(res["utr3_length_bp"], 8)
        self.assertEqual(res["utr_status"], "EXACT_ANNOTATED")

    def test_utr_ambiguous_orientation_and_inexact_coordinates(self):
        rec_rev = _make_mock_genbank_record(strand=-1)
        cds_feat_rev = [f for f in rec_rev.features if f.type == "CDS"][0]
        utr_rev = extract_utr_lengths(rec_rev, cds_feat_rev, 9)
        self.assertIsNone(utr_rev["utr5_length_bp"])
        self.assertIsNone(utr_rev["utr3_length_bp"])
        self.assertIn("AMBIGUOUS_ORIENTATION", utr_rev["utr_status"])

        rec_fuzzy = _make_mock_genbank_record()
        cds_feat_fuzzy = [f for f in rec_fuzzy.features if f.type == "CDS"][0]
        cds_feat_fuzzy.location = FeatureLocation(BeforePosition(6), 15, strand=1)
        utr_fuzzy = extract_utr_lengths(rec_fuzzy, cds_feat_fuzzy, 9)
        self.assertIsNone(utr_fuzzy["utr5_length_bp"])
        self.assertEqual(utr_fuzzy["utr_status"], "INEXACT_COORDINATES")

    def test_missing_mane_select_raises_without_fallback(self):
        non_mane = _make_mock_genbank_record(keywords=["RefSeq"], comment="")
        with self.assertRaises(ValueError) as ctx:
            select_and_validate_transcript(self.TARGET_CD19, [non_mane])
        self.assertIn("No MANE Select transcript found", str(ctx.exception))

    def test_multiple_mane_select_candidates_raises(self):
        mane1 = _make_mock_genbank_record(acc="NM_001770.6")
        mane2 = _make_mock_genbank_record(acc="NM_001770.7")
        with self.assertRaises(ValueError) as ctx:
            select_and_validate_transcript(self.TARGET_CD19, [mane1, mane2])
        self.assertIn("Ambiguous MANE Select selection", str(ctx.exception))

    def test_incorrect_gene_id_raises(self):
        wrong_gene = _make_mock_genbank_record(gene_id=9999)
        with self.assertRaises(ValueError) as ctx:
            select_and_validate_transcript(self.TARGET_CD19, [wrong_gene])
        self.assertIn("NCBI Gene ID 930", str(ctx.exception))

    def test_protein_reference_mismatch_raises(self):
        rec = _make_mock_genbank_record(cds_seq="ATGGCCTAA", protein_translation="MK")
        cds_feat = [f for f in rec.features if f.type == "CDS"][0]
        with self.assertRaises(ValueError) as ctx:
            validate_cds_and_protein(Seq("ATGGCCTAA"), cds_feat, self.TARGET_CD19, rec.id)
        self.assertIn("does not match annotated RefSeq protein", str(ctx.exception))

    def test_incomplete_pipeline_fails_fast_without_outputs(self):
        incomplete_df = pd.DataFrame([
            {
                "accession_version": "NM_001770.6",
                "target_antigen": "CD19",
                "gene_symbol": "CD19",
                "ncbi_gene_id": 930,
                "transcript_status": "MANE Select",
                "sequence_type": "mRNA",
                "cds_valid_orf": None,
                "protein_comparison_status": "EXACT_MATCH",
            }
        ])
        with self.assertRaises(ValueError):
            validate_pipeline_dataset(incomplete_df)

        with self.assertRaises(ValueError):
            validate_report_inputs(incomplete_df, incomplete_df, incomplete_df)


if __name__ == "__main__":
    unittest.main()
