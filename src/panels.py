"""Declarative configuration loader and fail-fast biological validator for CARTAtlas."""

from collections import deque
from pathlib import Path
import re
from typing import Any

import yaml


PROJECT_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_CONFIG_DIR = PROJECT_ROOT / "config"

EXPECTED_ORGANISM = "Homo sapiens"
EXPECTED_TAX_ID = 9606
APPROVED_DISEASES = ("LBCL", "MCL", "R/R B-ALL")
CANONICAL_BCELL_STAGES = (
    "Pro-B",
    "Pre-BI",
    "Large Pre-BII",
    "Small Pre-BII",
    "Immature B",
    "Transitional B",
    "Mature Naive B",
    "Activated B",
    "Germinal Center B",
    "Memory B",
    "Plasmablast",
    "Plasma Cell",
)

# UniProtKB accession format includes both 6-char [OPQ] accessions (e.g., P15391, Q96RJ3)
# and 6/10-char [A-NR-Z] accessions.
UNIPROT_ACCESSION_RE = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)

REFSEQ_CURATED_TRANSCRIPT_RE = re.compile(r"^NM_\d+\.\d+$")
REFSEQ_PREDICTED_TRANSCRIPT_RE = re.compile(r"^XM_\d+\.\d+$")
REFSEQ_NONCODING_TRANSCRIPT_RE = re.compile(r"^NR_\d+\.\d+$")
REFSEQ_CURATED_PROTEIN_RE = re.compile(r"^NP_\d+\.\d+$")
REFSEQ_PREDICTED_PROTEIN_RE = re.compile(r"^XP_\d+\.\d+$")
ENSEMBL_TRANSCRIPT_RE = re.compile(r"^ENST\d{11}(\.\d+)?$")
ENSEMBL_PROTEIN_RE = re.compile(r"^ENSP\d{11}(\.\d+)?$")


def _resolve_config_dir(config_dir: Path | str | None = None) -> Path:
    return Path(config_dir) if config_dir is not None else DEFAULT_CONFIG_DIR


def _load_yaml_mapping(file_path: Path) -> dict[str, Any]:
    if not file_path.exists():
        raise FileNotFoundError(f"Required configuration file not found: {file_path}")
    with file_path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)
    if not isinstance(data, dict):
        raise ValueError(f"Configuration file must deserialize to a mapping: {file_path}")
    return data


def validate_organism_scope(scope: Any, source_name: str = "config") -> None:
    """Ensure configuration is strictly scoped to Homo sapiens (tax_id: 9606)."""
    if not isinstance(scope, dict):
        raise ValueError(f"[{source_name}] Missing or invalid 'scope' mapping.")
    organism = scope.get("organism")
    tax_id = scope.get("tax_id")
    if organism != EXPECTED_ORGANISM:
        raise ValueError(
            f"[{source_name}] Invalid organism '{organism}'; expected '{EXPECTED_ORGANISM}'."
        )
    if isinstance(tax_id, bool) or tax_id != EXPECTED_TAX_ID:
        raise ValueError(
            f"[{source_name}] Invalid tax_id '{tax_id}'; expected {EXPECTED_TAX_ID}."
        )


def validate_ncbi_gene_id(gene_id: Any, label: str = "gene") -> int:
    """Validate that an NCBI Gene ID is a positive integer (excluding booleans)."""
    if isinstance(gene_id, bool) or not isinstance(gene_id, int) or gene_id <= 0:
        raise ValueError(
            f"[{label}] Invalid ncbi_gene_id '{gene_id}'; expected a positive integer."
        )
    return gene_id


def validate_uniprot_id(uniprot_id: Any, label: str = "gene") -> str:
    """Validate a canonical UniProtKB accession string."""
    if not isinstance(uniprot_id, str) or not UNIPROT_ACCESSION_RE.match(uniprot_id.strip()):
        raise ValueError(
            f"[{label}] Invalid UniProt accession '{uniprot_id}'."
        )
    return uniprot_id.strip()


def validate_transcript_accession(
    accession: Any,
    allow_predicted: bool = False,
    allow_noncoding: bool = False,
    allow_ensembl: bool = False,
) -> str:
    """Validate RefSeq (NM_/XM_/NR_) or Ensembl (ENST) transcript accession strings."""
    if not isinstance(accession, str) or not accession.strip():
        raise ValueError(f"Invalid transcript accession: '{accession}'.")
    cleaned = accession.strip()

    patterns = [REFSEQ_CURATED_TRANSCRIPT_RE]
    if allow_predicted:
        patterns.append(REFSEQ_PREDICTED_TRANSCRIPT_RE)
    if allow_noncoding:
        patterns.append(REFSEQ_NONCODING_TRANSCRIPT_RE)
    if allow_ensembl:
        patterns.append(ENSEMBL_TRANSCRIPT_RE)

    if any(pattern.match(cleaned) for pattern in patterns):
        return cleaned

    raise ValueError(
        f"Transcript accession '{cleaned}' does not match permitted patterns "
        f"(allow_predicted={allow_predicted}, allow_noncoding={allow_noncoding}, "
        f"allow_ensembl={allow_ensembl})."
    )


def validate_protein_accession(
    accession: Any,
    allow_predicted: bool = False,
    allow_ensembl: bool = False,
) -> str:
    """Validate RefSeq (NP_/XP_) or Ensembl (ENSP) protein accession strings."""
    if not isinstance(accession, str) or not accession.strip():
        raise ValueError(f"Invalid protein accession: '{accession}'.")
    cleaned = accession.strip()

    patterns = [REFSEQ_CURATED_PROTEIN_RE]
    if allow_predicted:
        patterns.append(REFSEQ_PREDICTED_PROTEIN_RE)
    if allow_ensembl:
        patterns.append(ENSEMBL_PROTEIN_RE)

    if any(pattern.match(cleaned) for pattern in patterns):
        return cleaned

    raise ValueError(
        f"Protein accession '{cleaned}' does not match permitted patterns "
        f"(allow_predicted={allow_predicted}, allow_ensembl={allow_ensembl})."
    )


def _validate_target_entry(
    key: str,
    entry: Any,
    section_name: str,
    require_surface_target: bool,
) -> None:
    if not isinstance(entry, dict):
        raise ValueError(f"[{section_name}.{key}] Entry must be a mapping.")
    if entry.get("gene_symbol") != key:
        raise ValueError(
            f"[{section_name}.{key}] gene_symbol '{entry.get('gene_symbol')}' must match key '{key}'."
        )
    validate_ncbi_gene_id(entry.get("ncbi_gene_id"), label=f"{section_name}.{key}")

    subcellular_location = entry.get("subcellular_location")
    if not isinstance(subcellular_location, str) or not subcellular_location.strip():
        raise ValueError(
            f"[{section_name}.{key}] Missing or empty 'subcellular_location'."
        )

    disease_restriction = entry.get("disease_restriction")
    if disease_restriction is not None and disease_restriction not in APPROVED_DISEASES:
        raise ValueError(
            f"[{section_name}.{key}] Invalid disease_restriction '{disease_restriction}'; "
            f"allowed: {APPROVED_DISEASES}."
        )

    is_surface = entry.get("is_cart_surface_target")
    if require_surface_target:
        validate_uniprot_id(entry.get("uniprot_id"), label=f"{section_name}.{key}")
        if is_surface is not True:
            raise ValueError(
                f"[{section_name}.{key}] Surface target panel entry must have is_cart_surface_target: true."
            )
        if subcellular_location != "plasma_membrane":
            raise ValueError(
                f"[{section_name}.{key}] CAR-T surface target must have subcellular_location='plasma_membrane', "
                f"got '{subcellular_location}'."
            )
    else:
        if is_surface is not False:
            raise ValueError(
                f"[{section_name}.{key}] Non-target marker must explicitly set is_cart_surface_target: false."
            )


def load_target_panels(config_dir: Path | str | None = None) -> dict[str, Any]:
    """Load and validate config/target_panels.yaml."""
    cfg_dir = _resolve_config_dir(config_dir)
    data = _load_yaml_mapping(cfg_dir / "target_panels.yaml")
    validate_organism_scope(data.get("scope"), source_name="target_panels.yaml")

    required_sections = (
        ("primary_reference_targets", True),
        ("alternative_surface_candidates", True),
        ("non_target_markers", False),
    )
    seen_symbols: set[str] = set()

    for section_name, is_surface_section in required_sections:
        section = data.get(section_name)
        if not isinstance(section, dict) or not section:
            raise ValueError(f"[target_panels.yaml] Missing or empty '{section_name}' section.")
        for key, entry in section.items():
            if key in seen_symbols:
                raise ValueError(
                    f"[target_panels.yaml] Duplicate marker symbol '{key}' across sections."
                )
            seen_symbols.add(key)
            _validate_target_entry(
                key, entry, section_name, require_surface_target=is_surface_section
            )

    return data


def _format_target_record(entry: dict[str, Any], include_candidate_meta: bool = False) -> dict[str, Any]:
    record = {
        "target_antigen": entry.get("target_antigen", entry["gene_symbol"]),
        "gene_symbol": entry["gene_symbol"],
        "ncbi_gene_id": entry["ncbi_gene_id"],
        "organism": EXPECTED_ORGANISM,
        "tax_id": EXPECTED_TAX_ID,
    }
    if include_candidate_meta:
        record.update(
            {
                "uniprot_id": entry["uniprot_id"],
                "subcellular_location": entry["subcellular_location"],
                "role": entry.get("role"),
                "status": entry.get("status"),
                "is_cart_surface_target": entry["is_cart_surface_target"],
            }
        )
        if "disease_restriction" in entry:
            record["disease_restriction"] = entry["disease_restriction"]
        if "safety_flag" in entry:
            record["safety_flag"] = entry["safety_flag"]
    return record


def get_primary_reference_targets(config_dir: Path | str | None = None) -> list[dict[str, Any]]:
    """Return canonical CD19, MS4A1 (CD20), and CD22 target dictionaries for src/fetch_ncbi_data.py."""
    data = load_target_panels(config_dir=config_dir)
    primary = data["primary_reference_targets"]
    return [_format_target_record(entry) for entry in primary.values()]


def get_alternative_surface_candidates(
    disease: str | None = None,
    config_dir: Path | str | None = None,
) -> list[dict[str, Any]]:
    """
    Return verified alternative CAR-T surface candidates (is_cart_surface_target: true),
    enforcing disease restrictions (e.g., CD24 restricted to R/R B-ALL) when disease is given.
    """
    data = load_target_panels(config_dir=config_dir)
    alternatives = data["alternative_surface_candidates"]

    allowed_for_disease: set[str] | None = None
    if disease is not None:
        panel = get_disease_panel(disease, config_dir=config_dir)
        allowed_for_disease = set(panel.get("disease_relevant_candidates", []))

    candidates: list[dict[str, Any]] = []
    for symbol, entry in alternatives.items():
        restriction = entry.get("disease_restriction")
        if disease is not None:
            if restriction is not None and restriction != disease:
                continue
            if allowed_for_disease is not None and symbol not in allowed_for_disease:
                continue
        candidates.append(_format_target_record(entry, include_candidate_meta=True))
    return candidates


def validate_cart_target_candidate(
    symbol: str,
    disease: str | None = None,
    config_dir: Path | str | None = None,
) -> dict[str, Any]:
    """
    Fail-fast check that a symbol is a verified plasma-membrane CAR-T target candidate.
    Raises ValueError if the symbol is missing, intracellular, flagged is_cart_surface_target: false,
    or restricted away from the requested disease.
    """
    if not isinstance(symbol, str) or not symbol.strip():
        raise ValueError("Target candidate symbol must be a non-empty string.")
    cleaned_symbol = symbol.strip()

    data = load_target_panels(config_dir=config_dir)
    non_targets = data["non_target_markers"]
    if cleaned_symbol in non_targets:
        marker = non_targets[cleaned_symbol]
        raise ValueError(
            f"'{cleaned_symbol}' is flagged is_cart_surface_target=false "
            f"(category='{marker.get('marker_category')}', "
            f"subcellular_location='{marker.get('subcellular_location')}') "
            "and cannot be used as a CAR-T surface target."
        )

    surface_entries = {
        **data["primary_reference_targets"],
        **data["alternative_surface_candidates"],
    }
    if cleaned_symbol not in surface_entries:
        raise ValueError(
            f"'{cleaned_symbol}' is not registered in primary_reference_targets or "
            "alternative_surface_candidates."
        )

    entry = surface_entries[cleaned_symbol]
    if entry.get("is_cart_surface_target") is not True:
        raise ValueError(f"'{cleaned_symbol}' is not flagged is_cart_surface_target=true.")
    if entry.get("subcellular_location") != "plasma_membrane":
        raise ValueError(
            f"'{cleaned_symbol}' has subcellular_location='{entry.get('subcellular_location')}', "
            "expected 'plasma_membrane'."
        )

    if disease is not None:
        if disease not in APPROVED_DISEASES:
            raise ValueError(
                f"Disease '{disease}' is out of scope; approved diseases: {APPROVED_DISEASES}."
            )
        restriction = entry.get("disease_restriction")
        if restriction is not None and restriction != disease:
            raise ValueError(
                f"Target '{cleaned_symbol}' is restricted to '{restriction}' and cannot be "
                f"selected for '{disease}'."
            )

    return _format_target_record(entry, include_candidate_meta=True)


def validate_bcell_atlas_graph(
    atlas_data: dict[str, Any] | None = None,
    config_dir: Path | str | None = None,
) -> list[str]:
    """
    Verify that all 12 canonical B-cell stages exist and that parent_stages / branch_targets
    form a symmetric, cycle-free directed acyclic graph (DAG) with no dangling stage names.
    Returns a topological ordering of stage names.
    """
    if atlas_data is None:
        cfg_dir = _resolve_config_dir(config_dir)
        atlas_data = _load_yaml_mapping(cfg_dir / "bcell_atlas_markers.yaml")

    validate_organism_scope(atlas_data.get("scope"), source_name="bcell_atlas_markers.yaml")

    stages = atlas_data.get("stages")
    if not isinstance(stages, dict):
        raise ValueError("[bcell_atlas_markers.yaml] Missing or invalid 'stages' mapping.")

    expected_set = set(CANONICAL_BCELL_STAGES)
    actual_set = set(stages.keys())
    if actual_set != expected_set:
        missing = sorted(expected_set - actual_set)
        extra = sorted(actual_set - expected_set)
        raise ValueError(
            f"[bcell_atlas_markers.yaml] Stage mismatch. Missing={missing}, Unexpected={extra}."
        )

    adjacency: dict[str, list[str]] = {stage: [] for stage in stages}
    in_degree: dict[str, int] = {stage: 0 for stage in stages}

    for stage_name, stage_info in stages.items():
        if not isinstance(stage_info, dict):
            raise ValueError(f"[bcell_atlas_markers.yaml] Stage '{stage_name}' must be a mapping.")
        parents = stage_info.get("parent_stages")
        children = stage_info.get("branch_targets")
        markers = stage_info.get("canonical_markers")
        if not isinstance(parents, list) or not isinstance(children, list):
            raise ValueError(
                f"[bcell_atlas_markers.yaml] Stage '{stage_name}' must define list fields "
                "'parent_stages' and 'branch_targets'."
            )
        if not isinstance(markers, dict) or not markers.get("positive"):
            raise ValueError(
                f"[bcell_atlas_markers.yaml] Stage '{stage_name}' must define non-empty "
                "'canonical_markers.positive'."
            )

        for parent in parents:
            if parent not in stages:
                raise ValueError(
                    f"[bcell_atlas_markers.yaml] Dangling parent stage '{parent}' in '{stage_name}'."
                )
            if parent == stage_name:
                raise ValueError(
                    f"[bcell_atlas_markers.yaml] Self-loop detected on stage '{stage_name}'."
                )
            parent_children = stages[parent].get("branch_targets", [])
            if stage_name not in parent_children:
                raise ValueError(
                    f"[bcell_atlas_markers.yaml] Asymmetric edge: '{stage_name}' lists parent "
                    f"'{parent}', but '{parent}' does not list '{stage_name}' in branch_targets."
                )

        for child in children:
            if child not in stages:
                raise ValueError(
                    f"[bcell_atlas_markers.yaml] Dangling branch target '{child}' in '{stage_name}'."
                )
            if child == stage_name:
                raise ValueError(
                    f"[bcell_atlas_markers.yaml] Self-loop detected on stage '{stage_name}'."
                )
            child_parents = stages[child].get("parent_stages", [])
            if stage_name not in child_parents:
                raise ValueError(
                    f"[bcell_atlas_markers.yaml] Asymmetric edge: '{stage_name}' lists branch_target "
                    f"'{child}', but '{child}' does not list '{stage_name}' in parent_stages."
                )
            adjacency[stage_name].append(child)
            in_degree[child] += 1

    # Verify branched topology (not strictly linear)
    if not any(len(stage_info["branch_targets"]) > 1 for stage_info in stages.values()):
        raise ValueError(
            "[bcell_atlas_markers.yaml] Expected branched differentiation graph with at least one branch point."
        )

    # Kahn's topological sort to guarantee strict DAG (zero cycles)
    queue: deque[str] = deque(
        stage for stage in CANONICAL_BCELL_STAGES if in_degree[stage] == 0
    )
    topo_order: list[str] = []
    while queue:
        current = queue.popleft()
        topo_order.append(current)
        for nxt in adjacency[current]:
            in_degree[nxt] -= 1
            if in_degree[nxt] == 0:
                queue.append(nxt)

    if len(topo_order) != len(stages):
        cycle_nodes = sorted(stage for stage, deg in in_degree.items() if deg > 0)
        raise ValueError(
            f"[bcell_atlas_markers.yaml] Cycle detected involving stages: {cycle_nodes}."
        )

    return topo_order


def load_bcell_atlas(config_dir: Path | str | None = None) -> dict[str, Any]:
    """Load and validate config/bcell_atlas_markers.yaml including DAG topology checks."""
    cfg_dir = _resolve_config_dir(config_dir)
    data = _load_yaml_mapping(cfg_dir / "bcell_atlas_markers.yaml")
    validate_bcell_atlas_graph(atlas_data=data, config_dir=cfg_dir)
    return data


def load_disease_panels(config_dir: Path | str | None = None) -> dict[str, Any]:
    """Load and validate config/disease_panels.yaml against the 3 approved diseases and target panels."""
    cfg_dir = _resolve_config_dir(config_dir)
    data = _load_yaml_mapping(cfg_dir / "disease_panels.yaml")
    validate_organism_scope(data.get("scope"), source_name="disease_panels.yaml")

    scope_diseases = data.get("scope", {}).get("approved_disease_groups")
    if not isinstance(scope_diseases, list) or set(scope_diseases) != set(APPROVED_DISEASES):
        raise ValueError(
            f"[disease_panels.yaml] scope.approved_disease_groups must match {list(APPROVED_DISEASES)}."
        )

    diseases = data.get("diseases")
    if not isinstance(diseases, dict):
        raise ValueError("[disease_panels.yaml] Missing or invalid 'diseases' mapping.")
    if set(diseases.keys()) != set(APPROVED_DISEASES):
        raise ValueError(
            f"[disease_panels.yaml] Diseases must be strictly {list(APPROVED_DISEASES)}, "
            f"got {sorted(diseases.keys())}."
        )

    # Cross-validate all listed reference and candidate surface targets against target_panels.yaml
    for disease_code, panel in diseases.items():
        if not isinstance(panel, dict):
            raise ValueError(f"[disease_panels.yaml] Entry '{disease_code}' must be a mapping.")
        for symbol in panel.get("primary_reference_targets", []):
            validate_cart_target_candidate(symbol, disease=disease_code, config_dir=cfg_dir)
        for symbol in panel.get("disease_relevant_candidates", []):
            validate_cart_target_candidate(symbol, disease=disease_code, config_dir=cfg_dir)

    return data


def get_disease_panel(disease_code: str, config_dir: Path | str | None = None) -> dict[str, Any]:
    """Return validated panel configuration for LBCL, MCL, or R/R B-ALL; fail fast otherwise."""
    if disease_code not in APPROVED_DISEASES:
        raise ValueError(
            f"Unsupported disease '{disease_code}'. Allowed diseases are strictly: {APPROVED_DISEASES}."
        )
    data = load_disease_panels(config_dir=config_dir)
    return data["diseases"][disease_code]
