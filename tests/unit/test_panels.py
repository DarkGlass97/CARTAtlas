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
    APPROVED_TARGET_GENES,
    CANONICAL_BCELL_STAGES,
    FORMER_ALTERNATIVE_TARGETS,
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

    def test_accepts_three_approved_targets_and_rejects_all_former_alternatives_and_intracellular_markers(self):
        expected_ids = {"CD19": 930, "MS4A1": 931, "CD22": 933}
        for sym in APPROVED_TARGET_GENES:
            with self.subTest(approved_target=sym):
                rec = validate_cart_target_candidate(sym)
                self.assertEqual(rec["ncbi_gene_id"], expected_ids[sym])
                for disease in APPROVED_DISEASES:
                    d_rec = validate_cart_target_candidate(sym, disease=disease)
                    self.assertEqual(d_rec["gene_symbol"], sym)

        self.assertEqual(len(FORMER_ALTERNATIVE_TARGETS), 8)
        for retired in FORMER_ALTERNATIVE_TARGETS:
            with self.subTest(retired_target=retired):
                with self.assertRaises(ValueError):
                    validate_cart_target_candidate(retired)
                for disease in APPROVED_DISEASES:
                    with self.assertRaises(ValueError):
                        validate_cart_target_candidate(retired, disease=disease)

        for non_target in ("CCND1", "SOX11", "PAX5", "EBF1", "TCF3", "IKZF1", "CD5", "BCL6", "MYC", "UNKNOWN_GENE"):
            with self.subTest(symbol=non_target):
                with self.assertRaises(ValueError):
                    validate_cart_target_candidate(non_target)

    def test_retired_alternative_candidates_empty_and_out_of_scope_config_rejected(self):
        self.assertEqual(get_alternative_surface_candidates(), [])
        for disease in APPROVED_DISEASES:
            self.assertEqual(get_alternative_surface_candidates(disease=disease), [])

        base_cfg = load_target_panels()
        bad_cfg = copy.deepcopy(base_cfg)
        bad_cfg["primary_reference_targets"]["CD79B"] = {
            "target_antigen": "CD79B",
            "gene_symbol": "CD79B",
            "ncbi_gene_id": 974,
            "uniprot_id": "P40259",
            "subcellular_location": "plasma_membrane",
            "is_cart_surface_target": True,
        }
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            (tmp_path / "target_panels.yaml").write_text(
                yaml.safe_dump(bad_cfg), encoding="utf-8"
            )
            with self.assertRaises(ValueError):
                load_target_panels(config_dir=tmp_path)

        bad_alt_cfg = copy.deepcopy(base_cfg)
        bad_alt_cfg["alternative_surface_candidates"] = {"CD79B": {"gene_symbol": "CD79B"}}
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            (tmp_path / "target_panels.yaml").write_text(
                yaml.safe_dump(bad_alt_cfg), encoding="utf-8"
            )
            with self.assertRaises(ValueError):
                load_target_panels(config_dir=tmp_path)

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
        for retired_panel in ("alternative", "all_surface"):
            with self.assertRaises(ValueError):
                get_targets_for_panel(retired_panel)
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
