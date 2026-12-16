"""Automated report-vs-table and count-reconciliation consistency tests (CRIT-03 & Stage 6)."""

from __future__ import annotations

import re
import unittest
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
REPORT_MD = PROJECT_ROOT / "results" / "reports" / "cartatlas_three_target_scientific_report.md"
README_MD = PROJECT_ROOT / "README.md"
TABLES_DIR = PROJECT_ROOT / "results" / "tables"


class TestReportTableConsistency(unittest.TestCase):
    def test_scientific_report_numbers_match_source_tables(self) -> None:
        report = REPORT_MD.read_text(encoding="utf-8")

        # 1. MCL eBayes vs phase4_mcl_microarray_ebayes.csv
        mcl = pd.read_csv(TABLES_DIR / "phase4_mcl_microarray_ebayes.csv")
        cd19_ton = mcl[(mcl["testing_family"] == "mcl_vs_reactive_tonsil") & (mcl["gene_symbol"] == "CD19")].iloc[0]
        self.assertIn(f"log2FC = {float(cd19_ton['log2_fold_change']):+.2f}", report)
        self.assertIn(f"FDR = {float(cd19_ton['fdr_bh']):.3f}", report)

        # 2. R/R B-ALL paired PyDESeq2 vs phase4_rr_ball_paired_pseudobulk_stats.csv
        ball = pd.read_csv(TABLES_DIR / "phase4_rr_ball_paired_pseudobulk_stats.csv")
        cd19_ball = ball[ball["gene_symbol"] == "CD19"].iloc[0]
        self.assertIn(f"log2FC = {float(cd19_ball['log2_fold_change']):+.4f}", report)
        self.assertIn(f"FDR = {float(cd19_ball['fdr_bh']):.4f}", report)
        self.assertIn("18,881", report)

        # 3. Exploratory shift vs phase4_antigen_escape_treatment_shifts.csv
        shifts = pd.read_csv(TABLES_DIR / "phase4_antigen_escape_treatment_shifts.csv")
        cd19_sh = shifts[shifts["gene_symbol"] == "CD19"].iloc[0]
        self.assertIn(f"CD19 delta = {float(cd19_sh['delta_mean']):+.3f}", report)

        # 4. AlphaMissense (32,300 / 82,593) & AlphaGenome (9,000)
        am = pd.read_csv(TABLES_DIR / "phase7_alphamissense_total_audit.csv")
        active_total = int(am[am["target_symbol"] == "ACTIVE_3_TARGET_TOTAL"]["table_total_scored_variants"].iloc[0])
        legacy_total = int(am[am["target_symbol"] == "LEGACY_11_TARGET_TOTAL"]["table_total_scored_variants"].iloc[0])
        self.assertIn(f"{active_total:,}", report)
        self.assertIn(f"{legacy_total:,}", report)
        var_df = pd.read_csv(TABLES_DIR / "phase7_variant_impact_summary.csv")
        avi_total = int(var_df["avi_variants_scored"].sum())
        self.assertIn(f"{avi_total:,}", report)

    def test_readme_and_report_match_count_reconciliation(self) -> None:
        readme = README_MD.read_text(encoding="utf-8")
        report = REPORT_MD.read_text(encoding="utf-8")
        for num in ("31,426", "52", "280,874", "25,042", "18,881", "3,507", "25,728", "2,489", "788", "32,300", "9,000"):
            self.assertIn(num, readme, f"Reconciled count '{num}' missing from README.md")
            self.assertIn(num, report, f"Reconciled count '{num}' missing from scientific report")

    def test_crit01_reconstructed_h5ad_and_validate_data_contract_present(self) -> None:
        stats_txt = (PROJECT_ROOT / "src" / "statistics.py").read_text(encoding="utf-8")
        coexp_txt = (PROJECT_ROOT / "src" / "coexpression.py").read_text(encoding="utf-8")
        for mod_name, txt in (("src/statistics.py", stats_txt), ("src/coexpression.py", coexp_txt)):
            self.assertIn("_reconstructed.h5ad", txt, f"{mod_name} missing reconstructed H5AD")
            self.assertIn("validate_data_contract(", txt, f"{mod_name} missing validate_data_contract()")


if __name__ == "__main__":
    unittest.main()
