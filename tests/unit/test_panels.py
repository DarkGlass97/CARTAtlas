"""Deterministic offline unit tests for src/panels.py and panel-driven src/fetch_ncbi_data.py."""

import copy
from pathlib import Path
import sys
import tempfile
import unittest

import yaml

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.fetch_ncbi_data import (  # noqa: E402
    TARGETS,
    get_targets_for_panel,
    is_valid_protein_accession,
    is_valid_transcript_accession,
    select_and_validate_transcript,
)
from src.panels import (  # noqa: E402
    APPROVED_DISEASES,
    CANONICAL_BCELL_STAGES,
    get_alternative_surface_candidates,
    get_disease_panel,
    get_primary_reference_targets,
    load_bcell_atlas,
    load_disease_panels,
    load_target_panels,
    validate_bcell_atlas_graph,
    validate_cart_target_candidate,
    validate_ncbi_gene_id,
    validate_protein_accession,
    validate_transcript_accession,
    validate_uniprot_id,
)
from tests.test_genoqc import _make_mock_genbank_record  # noqa: E402


class TestPanelsConfigurationAndValidation(unittest.TestCase):
    """Validate declarative target, B-cell atlas, and disease panel configs offline."""

    def test_load_all_panel_configs_cleanly(self):
        tp = load_target_panels()
        ba = load_bcell_atlas()
        dp = load_disease_panels()

        self.assertEqual(tp["scope"]["tax_id"], 9606)
        self.assertEqual(ba["scope"]["organism"], "Homo sapiens")
        self.assertEqual(set(dp["diseases"].keys()), set(APPROVED_DISEASES))

    def test_primary_reference_targets_match_fetch_ncbi_targets(self):
        primary = get_primary_reference_targets()
        self.assertEqual(len(primary), 3)
        self.assertEqual(
            primary,
            [
                {
                    "target_antigen": "CD19",
                    "gene_symbol": "CD19",
                    "ncbi_gene_id": 930,
                    "organism": "Homo sapiens",
                    "tax_id": 9606,
                },
                {
                    "target_antigen": "CD20",
                    "gene_symbol": "MS4A1",
                    "ncbi_gene_id": 931,
                    "organism": "Homo sapiens",
                    "tax_id": 9606,
                },
                {
                    "target_antigen": "CD22",
                    "gene_symbol": "CD22",
                    "ncbi_gene_id": 933,
                    "organism": "Homo sapiens",
                    "tax_id": 9606,
                },
            ],
        )
        self.assertEqual(TARGETS, primary)

    def test_rejects_intracellular_diagnostic_and_missing_markers_as_cart_targets(self):
        for non_target in ("CCND1", "SOX11", "PAX5", "CD5", "BCL6", "MYC", "UNKNOWN_GENE"):
            with self.subTest(symbol=non_target):
                with self.assertRaises(ValueError):
                    validate_cart_target_candidate(non_target)

        # Valid primary and alternative plasma-membrane targets pass
        self.assertEqual(validate_cart_target_candidate("CD19")["ncbi_gene_id"], 930)
        self.assertEqual(validate_cart_target_candidate("ROR1")["ncbi_gene_id"], 4919)

    def test_cd24_disease_restriction_to_rr_ball(self):
        # Allowed in R/R B-ALL
        cd24_entry = validate_cart_target_candidate("CD24", disease="R/R B-ALL")
        self.assertEqual(cd24_entry["disease_restriction"], "R/R B-ALL")
        self.assertIn("granulocyte", cd24_entry["safety_flag"])

        # Rejected in LBCL and MCL
        for restricted_out in ("LBCL", "MCL"):
            with self.subTest(disease=restricted_out):
                with self.assertRaises(ValueError):
                    validate_cart_target_candidate("CD24", disease=restricted_out)

        ball_cands = {c["gene_symbol"] for c in get_alternative_surface_candidates(disease="R/R B-ALL")}
        lbcl_cands = {c["gene_symbol"] for c in get_alternative_surface_candidates(disease="LBCL")}
        mcl_cands = {c["gene_symbol"] for c in get_alternative_surface_candidates(disease="MCL")}

        self.assertIn("CD24", ball_cands)
        self.assertNotIn("CD24", lbcl_cands)
        self.assertNotIn("CD24", mcl_cands)
        self.assertEqual(len(get_alternative_surface_candidates()), 8)

    def test_disease_panel_enforces_three_disease_scope(self):
        for disease in ("LBCL", "MCL", "R/R B-ALL"):
            panel = get_disease_panel(disease)
            self.assertIn("primary_reference_targets", panel)

        for out_of_scope in ("CLL", "AML", "FL", "Multiple Myeloma", ""):
            with self.subTest(disease=out_of_scope):
                with self.assertRaises(ValueError):
                    get_disease_panel(out_of_scope)

    def test_bcell_atlas_12_stage_dag_validation(self):
        topo = validate_bcell_atlas_graph()
        self.assertEqual(len(topo), 12)
        self.assertEqual(set(topo), set(CANONICAL_BCELL_STAGES))
        self.assertLess(topo.index("Pro-B"), topo.index("Pre-BI"))
        self.assertLess(topo.index("Activated B"), topo.index("Germinal Center B"))
        self.assertLess(topo.index("Plasmablast"), topo.index("Plasma Cell"))

        # Cyclic graph fixture must fail fast
        base_atlas = load_bcell_atlas()
        cyclic = copy.deepcopy(base_atlas)
        cyclic["stages"]["Memory B"]["branch_targets"].append("Activated B")
        cyclic["stages"]["Activated B"]["parent_stages"].append("Memory B")
        with self.assertRaises(ValueError) as ctx:
            validate_bcell_atlas_graph(atlas_data=cyclic)
        self.assertIn("Cycle detected", str(ctx.exception))

        # Dangling stage name fixture must fail fast
        dangling = copy.deepcopy(base_atlas)
        dangling["stages"]["Plasma Cell"]["branch_targets"] = ["Invented Stage"]
        with self.assertRaises(ValueError):
            validate_bcell_atlas_graph(atlas_data=dangling)

    def test_identifier_and_accession_regex_validators(self):
        self.assertEqual(validate_ncbi_gene_id(930, "CD19"), 930)
        for bad_gene_id in (0, -5, "930", True, None):
            with self.assertRaises(ValueError):
                validate_ncbi_gene_id(bad_gene_id, "bad")

        for good_uniprot in ("P15391", "Q96RJ3", "A0A0B4J2F0"):
            self.assertEqual(validate_uniprot_id(good_uniprot), good_uniprot)
        for bad_uniprot in ("12345", "P1539", "NP_001761.3", ""):
            with self.assertRaises(ValueError):
                validate_uniprot_id(bad_uniprot)

        # Transcript accession rules
        self.assertEqual(validate_transcript_accession("NM_001770.6"), "NM_001770.6")
        with self.assertRaises(ValueError):
            validate_transcript_accession("XM_011534212.2", allow_predicted=False)
        self.assertEqual(
            validate_transcript_accession("XM_011534212.2", allow_predicted=True),
            "XM_011534212.2",
        )
        self.assertEqual(
            validate_transcript_accession("NR_002728.3", allow_noncoding=True),
            "NR_002728.3",
        )
        self.assertEqual(
            validate_transcript_accession("ENST00000324662.10", allow_ensembl=True),
            "ENST00000324662.10",
        )

        # Protein accession rules
        self.assertEqual(validate_protein_accession("NP_001761.3"), "NP_001761.3")
        with self.assertRaises(ValueError):
            validate_protein_accession("XP_011532514.1", allow_predicted=False)
        self.assertEqual(
            validate_protein_accession("XP_011532514.1", allow_predicted=True),
            "XP_011532514.1",
        )
        self.assertEqual(
            validate_protein_accession("ENSP00000325521.6", allow_ensembl=True),
            "ENSP00000325521.6",
        )

    def test_fetch_ncbi_panel_selection_and_predicted_flag_offline(self):
        self.assertEqual(len(get_targets_for_panel("primary")), 3)
        self.assertEqual(len(get_targets_for_panel("alternative")), 8)
        self.assertEqual(len(get_targets_for_panel("all_surface")), 11)
        self.assertFalse(is_valid_transcript_accession("XM_000001.1", allow_predicted=False))
        self.assertTrue(is_valid_transcript_accession("XM_000001.1", allow_predicted=True))
        self.assertFalse(is_valid_protein_accession("XP_000001.1", allow_predicted=False))
        self.assertTrue(is_valid_protein_accession("XP_000001.1", allow_predicted=True))

        target_cd19 = TARGETS[0]
        predicted_rec = _make_mock_genbank_record(
            acc="XM_011534212.2",
            protein_id="XP_011532514.1",
        )
        with self.assertRaises(ValueError):
            select_and_validate_transcript(target_cd19, [predicted_rec], allow_predicted=False)

        res = select_and_validate_transcript(target_cd19, [predicted_rec], allow_predicted=True)
        self.assertEqual(res["mrna_record"].id, "XM_011534212.2")
        self.assertEqual(res["protein_accession_version"], "XP_011532514.1")

    def test_non_human_scope_rejected_in_temp_config(self):
        data = load_target_panels()
        bad_data = copy.deepcopy(data)
        bad_data["scope"]["tax_id"] = 10090
        bad_data["scope"]["organism"] = "Mus musculus"

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            (tmp_path / "target_panels.yaml").write_text(
                yaml.safe_dump(bad_data), encoding="utf-8"
            )
            with self.assertRaises(ValueError) as ctx:
                load_target_panels(config_dir=tmp_path)
            self.assertIn("Homo sapiens", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
