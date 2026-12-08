"""Dataset manifest validation and reproducible provenance logging for CARTAtlas."""

import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import sys
from typing import Any

import yaml

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.panels import (  # noqa: E402
    APPROVED_DISEASES,
    DEFAULT_CONFIG_DIR,
    EXPECTED_ORGANISM,
    EXPECTED_TAX_ID,
    validate_organism_scope,
)


PIPELINE_NAME = "CARTAtlas"
REPOSITORY_URL = "https://github.com/DarkGlass97/CARTAtlas"

REQUIRED_MANIFEST_FIELDS = (
    "accession_id",
    "source_url",
    "publication",
    "version",
    "download_date",
    "organism",
    "disease_annotation",
    "sample_count",
    "cell_count",
    "treatment_status",
    "tissue_origin",
    "processing_method",
    "inclusion_status",
    "inclusion_exclusion_rationale",
)

EVIDENCE_GAP_DISCLAIMER = (
    "RNA expression does not prove surface protein density or CAR recognition"
)

MALIGNANT_BCELL_QUANTIFICATION_ROLES = {
    "malignant_bcell_quantification",
    "malignant_bcell_surface_quantification",
    "surface_target_quantification",
    "target_expression_quantification",
}

ALLOWED_EXCLUDED_ROLES = {
    "exclusion_audit",
    "microenvironment_only",
}


def _resolve_manifest_path(manifest_path: Path | str | None = None) -> Path:
    if manifest_path is not None:
        return Path(manifest_path)
    return DEFAULT_CONFIG_DIR / "dataset_manifest.yaml"


def load_dataset_manifest(manifest_path: Path | str | None = None) -> dict[str, Any]:
    """Load and fail-fast validate config/dataset_manifest.yaml against the 14-field schema."""
    path = _resolve_manifest_path(manifest_path)
    if not path.exists():
        raise FileNotFoundError(f"Dataset manifest not found: {path}")

    with path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)
    if not isinstance(data, dict):
        raise ValueError(f"Dataset manifest must deserialize to a mapping: {path}")

    validate_organism_scope(data.get("scope"), source_name="dataset_manifest.yaml")

    declared_required = data.get("required_fields")
    if not isinstance(declared_required, list) or not set(REQUIRED_MANIFEST_FIELDS).issubset(
        set(declared_required)
    ):
        missing_decl = sorted(set(REQUIRED_MANIFEST_FIELDS) - set(declared_required or []))
        raise ValueError(
            f"[dataset_manifest.yaml] 'required_fields' is missing mandatory fields: {missing_decl}."
        )

    datasets = data.get("datasets")
    if not isinstance(datasets, dict) or not datasets:
        raise ValueError("[dataset_manifest.yaml] Missing or empty 'datasets' mapping.")

    for dataset_key, entry in datasets.items():
        if not isinstance(entry, dict):
            raise ValueError(f"[dataset_manifest.yaml] Entry '{dataset_key}' must be a mapping.")

        missing_fields = [field for field in REQUIRED_MANIFEST_FIELDS if field not in entry]
        if missing_fields:
            raise ValueError(
                f"[dataset_manifest.yaml] Dataset '{dataset_key}' is missing required fields: "
                f"{missing_fields}."
            )

        if entry["accession_id"] != dataset_key:
            raise ValueError(
                f"[dataset_manifest.yaml] Dataset key '{dataset_key}' does not match "
                f"accession_id '{entry['accession_id']}'."
            )

        source_url = entry["source_url"]
        if not isinstance(source_url, str) or not source_url.startswith(("http://", "https://")):
            raise ValueError(
                f"[dataset_manifest.yaml] Dataset '{dataset_key}' has invalid source_url '{source_url}'."
            )

        if entry["organism"] != EXPECTED_ORGANISM:
            raise ValueError(
                f"[dataset_manifest.yaml] Dataset '{dataset_key}' organism '{entry['organism']}' "
                f"is out of scope; expected '{EXPECTED_ORGANISM}'."
            )

        disease = entry["disease_annotation"]
        if disease not in APPROVED_DISEASES:
            raise ValueError(
                f"[dataset_manifest.yaml] Dataset '{dataset_key}' disease_annotation '{disease}' "
                f"must be one of {APPROVED_DISEASES}."
            )

        for count_field in ("sample_count", "cell_count"):
            val = entry[count_field]
            if val is not None and (isinstance(val, bool) or not isinstance(val, int) or val < 0):
                raise ValueError(
                    f"[dataset_manifest.yaml] Dataset '{dataset_key}' field '{count_field}' "
                    f"must be null or a non-negative integer, got {val!r}."
                )

        for non_empty_str_field in (
            "publication",
            "version",
            "treatment_status",
            "tissue_origin",
            "processing_method",
            "inclusion_status",
            "inclusion_exclusion_rationale",
        ):
            val = entry[non_empty_str_field]
            if not isinstance(val, str) or not val.strip():
                raise ValueError(
                    f"[dataset_manifest.yaml] Dataset '{dataset_key}' field '{non_empty_str_field}' "
                    "must be a non-empty string."
                )

    return data


def validate_dataset_for_role(
    accession_id: str,
    analytical_role: str = "malignant_bcell_quantification",
    manifest: dict[str, Any] | None = None,
    manifest_path: Path | str | None = None,
) -> dict[str, Any]:
    """
    Validate that a registered dataset is permitted for the requested analytical role.
    Fails fast if an excluded dataset (e.g., GSE184031 with CD19+ depletion) is requested
    for malignant B-cell quantification or surface target evaluation.
    """
    if not isinstance(analytical_role, str) or not analytical_role.strip():
        raise ValueError("analytical_role must be a non-empty string.")
    role_norm = analytical_role.strip().lower()

    if manifest is None:
        manifest = load_dataset_manifest(manifest_path=manifest_path)

    datasets = manifest.get("datasets", {})
    if accession_id not in datasets:
        raise ValueError(
            f"Dataset '{accession_id}' is not registered in dataset_manifest.yaml."
        )

    entry = datasets[accession_id]
    inclusion_status = entry["inclusion_status"].strip()
    rationale = entry["inclusion_exclusion_rationale"].strip()

    if inclusion_status == "excluded_from_malignant_bcell_quantification":
        if (
            role_norm in MALIGNANT_BCELL_QUANTIFICATION_ROLES
            or "malignant_bcell" in role_norm
            or "surface" in role_norm
        ):
            raise ValueError(
                f"Dataset '{accession_id}' is blocked from role '{analytical_role}' "
                f"(inclusion_status='{inclusion_status}'): {rationale}"
            )

    if inclusion_status.startswith("excluded") and role_norm not in ALLOWED_EXCLUDED_ROLES:
        raise ValueError(
            f"Dataset '{accession_id}' has inclusion_status='{inclusion_status}' and cannot be used "
            f"for role '{analytical_role}': {rationale}"
        )

    return entry


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _summarize_files(paths: list[Path | str] | None, read_yaml_version: bool = False) -> list[dict[str, Any]]:
    summaries: list[dict[str, Any]] = []
    for raw_path in paths or []:
        path = Path(raw_path)
        info: dict[str, Any] = {
            "path": str(path),
            "exists": path.exists(),
        }
        if path.exists() and path.is_file():
            info["size_bytes"] = path.stat().st_size
            info["sha256"] = _sha256_file(path)
            if read_yaml_version and path.suffix.lower() in {".yaml", ".yml"}:
                try:
                    loaded = yaml.safe_load(path.read_text(encoding="utf-8"))
                    if isinstance(loaded, dict) and "schema_version" in loaded:
                        info["schema_version"] = loaded["schema_version"]
                except yaml.YAMLError:
                    pass
        summaries.append(info)
    return summaries


def record_analysis_provenance(
    analysis_name: str,
    output_path: Path | str,
    input_files: list[Path | str] | None = None,
    config_files: list[Path | str] | None = None,
    parameters: dict[str, Any] | None = None,
    datasets: list[str] | None = None,
    disclaimers: list[str] | None = None,
    fmt: str | None = None,
    extra_metadata: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """
    Write a reproducible JSON or CSV provenance log capturing input files, config versions,
    software parameters, dataset accessions, and mandatory biological evidence-gap disclaimers.
    """
    if not isinstance(analysis_name, str) or not analysis_name.strip():
        raise ValueError("analysis_name must be a non-empty string.")

    out_path = Path(output_path)
    resolved_fmt = (fmt or ("csv" if out_path.suffix.lower() == ".csv" else "json")).lower()
    if resolved_fmt not in {"json", "csv"}:
        raise ValueError(f"Unsupported provenance format '{resolved_fmt}'; expected 'json' or 'csv'.")

    merged_disclaimers = [EVIDENCE_GAP_DISCLAIMER]
    for item in disclaimers or []:
        if item and item not in merged_disclaimers:
            merged_disclaimers.append(item)

    record: dict[str, Any] = {
        "pipeline_name": PIPELINE_NAME,
        "repository_url": REPOSITORY_URL,
        "analysis_name": analysis_name.strip(),
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "organism": EXPECTED_ORGANISM,
        "tax_id": EXPECTED_TAX_ID,
        "research_mode": "100% dry-lab computational research",
        "python_version": platform.python_version(),
        "input_files": _summarize_files(input_files, read_yaml_version=False),
        "config_versions": _summarize_files(config_files, read_yaml_version=True),
        "parameters": parameters or {},
        "datasets": list(datasets or []),
        "evidence_gap_disclaimers": merged_disclaimers,
        "extra_metadata": extra_metadata or {},
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    if resolved_fmt == "json":
        with out_path.open("w", encoding="utf-8") as handle:
            json.dump(record, handle, indent=2, sort_keys=False)
            handle.write("\n")
    else:
        flat_row = {
            "pipeline_name": record["pipeline_name"],
            "repository_url": record["repository_url"],
            "analysis_name": record["analysis_name"],
            "timestamp_utc": record["timestamp_utc"],
            "organism": record["organism"],
            "tax_id": record["tax_id"],
            "research_mode": record["research_mode"],
            "python_version": record["python_version"],
            "input_files_json": json.dumps(record["input_files"]),
            "config_versions_json": json.dumps(record["config_versions"]),
            "parameters_json": json.dumps(record["parameters"]),
            "datasets_json": json.dumps(record["datasets"]),
            "evidence_gap_disclaimers_json": json.dumps(record["evidence_gap_disclaimers"]),
            "extra_metadata_json": json.dumps(record["extra_metadata"]),
        }
        with out_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(flat_row.keys()))
            writer.writeheader()
            writer.writerow(flat_row)

    return record
