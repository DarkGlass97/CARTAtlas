import sys
from pathlib import Path
import unittest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# Add project root directory to Python module search path
PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from src.genoqc import analyze_single_sequence, calculate_n50_l50


class TestGenoQC(unittest.TestCase):
    """
    Unit tests for GenoQC sequence quality control functions.
    NOTE: Sequences used in these tests are synthetic test strings created
    solely for algorithmic verification and do not represent biological data.
    """

    def test_clean_cds_sequence(self):
        """Test a clean synthetic CDS sequence starting with ATG and divisible by 3."""
        synthetic_record = SeqRecord(Seq("ATGGCCTAA"), id="SYNTHETIC_CDS_01")
        result = analyze_single_sequence(synthetic_record, sequence_type="CDS")

        self.assertEqual(result["sequence_length_bp"], 9)
        self.assertEqual(result["GC_percentage"], 44.44)
        self.assertEqual(result["N_percentage"], 0.0)
        self.assertEqual(result["valid_nucleotide_percentage"], 100.0)
        self.assertTrue(result["cds_multiple_of_3"])
        self.assertTrue(result["cds_starts_with_atg"])

    def test_ambiguous_bases_excluded_from_gc_denominator(self):
        """Verify that N and IUPAC ambiguous bases are excluded from the GC% denominator."""
        # 6 valid bases (4 GC, 2 AT) + 2 N + 1 R (IUPAC) = 9 total bases
        synthetic_record = SeqRecord(Seq("ATGCGCNNR"), id="SYNTHETIC_AMBIG_02")
        result = analyze_single_sequence(synthetic_record, sequence_type="mRNA")

        self.assertEqual(result["sequence_length_bp"], 9)
        self.assertEqual(result["N_count"], 2)
        self.assertEqual(result["other_ambiguous_count"], 1)
        # GC% = 4 / 6 * 100 = 66.67 (N and R excluded from denominator)
        self.assertEqual(result["GC_percentage"], 66.67)
        self.assertEqual(result["N_percentage"], 22.22)
        self.assertEqual(result["valid_nucleotide_percentage"], 66.67)

    def test_rna_u_and_invalid_characters(self):
        """Verify that RNA U bases are not auto-converted to T and invalid characters are captured."""
        synthetic_record = SeqRecord(Seq("AUGCX1"), id="SYNTHETIC_INVALID_03")
        result = analyze_single_sequence(synthetic_record, sequence_type="mRNA")

        self.assertEqual(result["U_count"], 1)
        self.assertEqual(result["T_count"], 0)
        self.assertEqual(result["invalid_char_count"], 2)
        self.assertIn("X", result["invalid_chars_found"])
        self.assertIn("1", result["invalid_chars_found"])

    def test_n50_l50_calculation(self):
        """Verify mathematical accuracy of secondary N50 and L50 calculations."""
        # Total = 1000 bp, midpoint = 500 bp -> Sorted: [400, 300, 200, 100]
        # 400 + 300 = 700 >= 500 -> N50 = 300, L50 = 2
        n50, l50 = calculate_n50_l50([100, 400, 200, 300])
        self.assertEqual(n50, 300)
        self.assertEqual(l50, 2)


if __name__ == "__main__":
    unittest.main()
