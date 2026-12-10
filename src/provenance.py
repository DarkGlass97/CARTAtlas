"""Dataset manifest validation and reproducible provenance logging for CARTAtlas."""

import csv
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import shutil
import subprocess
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
    "downloaded_file_urls",
    "publication",
    "pmid",
    "doi",
    "release_date",
    "download_date",
    "version",
    "organism",
    "disease_annotation",
    "sample_count",
    "cell_count",
    "donor_ids",
    "timepoints",
    "sample_types",
    "treatment_status",
    "tissue_origin",
    "sorting_enrichment_protocol",
    "cd19_cd20_fraction_separation",
    "processing_method",
    "inclusion_status",
    "inclusion_exclusion_rationale",
    "source_files",
)

ALLOWED_INCLUSION_STATUSES = (
    "included",
    "pending_download",
    "pending_validation",
    "excluded",
    "reference_only",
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


def _validate_portable_relative_path(raw_path: Any, label: str) -> str:
    if not isinstance(raw_path, str) or not raw_path.strip():
        raise ValueError(f"{label}: path must be a non-empty relative string, got {raw_path!r}.")
    cleaned = raw_path.strip()
    if cleaned.startswith(("/", "\\", "~")) or (len(cleaned) >= 2 and cleaned[1] == ":"):
        raise ValueError(
            f"{label}: hardcoded absolute or user-specific path '{cleaned}' is prohibited; "
            "use portable repository-relative paths."
        )
    return cleaned


def _validate_source_files_list(source_files: Any, dataset_key: str, inclusion_status: str) -> None:
    if not isinstance(source_files, list):
        raise ValueError(
            f"[dataset_manifest.yaml] Dataset '{dataset_key}' field 'source_files' must be a list."
        )
    if inclusion_status not in {"pending_download", "pending_validation"} and not source_files:
        raise ValueError(
            f"[dataset_manifest.yaml] Dataset '{dataset_key}' (inclusion_status='{inclusion_status}') "
            "must declare at least one entry in 'source_files' with sha256."
        )
    for idx, item in enumerate(source_files):
        if not isinstance(item, dict):
            raise ValueError(
                f"[dataset_manifest.yaml] Dataset '{dataset_key}' source_files[{idx}] must be a mapping."
            )
        _validate_portable_relative_path(
            item.get("path"), label=f"[dataset_manifest.yaml] {dataset_key}.source_files[{idx}].path"
        )
        sha = item.get("sha256")
        if not isinstance(sha, str) or len(sha.strip()) != 64 or any(c not in "0123456789abcdefABCDEF" for c in sha.strip()):
            raise ValueError(
                f"[dataset_manifest.yaml] Dataset '{dataset_key}' source_files[{idx}] has invalid sha256 '{sha}'."
            )


def load_dataset_manifest(manifest_path: Path | str | None = None) -> dict[str, Any]:
    """Load and fail-fast validate config/dataset_manifest.yaml against the Phase 2 provenance schema."""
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

        dl_urls = entry["downloaded_file_urls"]
        if not isinstance(dl_urls, list) or not all(
            isinstance(u, str) and u.startswith(("http://", "https://", "ftp://")) for u in dl_urls
        ):
            raise ValueError(
                f"[dataset_manifest.yaml] Dataset '{dataset_key}' downloaded_file_urls must be a list of URLs."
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

        inclusion_status = entry["inclusion_status"]
        if not isinstance(inclusion_status, str) or inclusion_status not in ALLOWED_INCLUSION_STATUSES:
            raise ValueError(
                f"[dataset_manifest.yaml] Dataset '{dataset_key}' inclusion_status '{inclusion_status}' "
                f"must be one of {ALLOWED_INCLUSION_STATUSES}."
            )

        for count_field in ("sample_count", "cell_count"):
            val = entry[count_field]
            if val is not None and (isinstance(val, bool) or not isinstance(val, int) or val < 0):
                raise ValueError(
                    f"[dataset_manifest.yaml] Dataset '{dataset_key}' field '{count_field}' "
                    f"must be null or a non-negative integer, got {val!r}."
                )

        for list_field in ("donor_ids", "timepoints", "sample_types"):
            if not isinstance(entry[list_field], list):
                raise ValueError(
                    f"[dataset_manifest.yaml] Dataset '{dataset_key}' field '{list_field}' must be a list."
                )

        for non_empty_str_field in (
            "publication",
            "version",
            "release_date",
            "treatment_status",
            "tissue_origin",
            "sorting_enrichment_protocol",
            "cd19_cd20_fraction_separation",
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

        _validate_source_files_list(entry["source_files"], dataset_key, inclusion_status)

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

    if inclusion_status in {"pending_download", "pending_validation"}:
        raise ValueError(
            f"Dataset '{accession_id}' is not active for analytical role '{analytical_role}' "
            f"(inclusion_status='{inclusion_status}'): {rationale}"
        )

    if inclusion_status == "reference_only":
        if (
            role_norm in MALIGNANT_BCELL_QUANTIFICATION_ROLES
            or "malignant_bcell" in role_norm
        ):
            raise ValueError(
                f"Dataset '{accession_id}' is 'reference_only' and cannot be used for "
                f"malignant role '{analytical_role}': {rationale}"
            )

    if inclusion_status == "excluded":
        allowed_roles = {str(r).strip().lower() for r in entry.get("allowed_roles", [])}
        if role_norm not in (ALLOWED_EXCLUDED_ROLES & allowed_roles) and role_norm not in allowed_roles:
            raise ValueError(
                f"Dataset '{accession_id}' is blocked from role '{analytical_role}' "
                f"(inclusion_status='{inclusion_status}'): {rationale}"
            )

    return entry


def verify_source_file_checksums(
    manifest: dict[str, Any] | None = None,
    manifest_path: Path | str | None = None,
    project_root: Path | str | None = None,
    strict: bool = True,
) -> dict[str, Any]:
    """
    Verify SHA-256 checksums for all registered source_files in datasets and reference_atlases.
    Skips datasets with inclusion_status='pending_download'. Fails fast on mismatch/missing if strict=True.
    """
    loaded = manifest if manifest is not None else load_dataset_manifest(manifest_path=manifest_path)
    root = Path(project_root) if project_root is not None else PROJECT_ROOT

    verified: list[dict[str, Any]] = []
    mismatches: list[dict[str, Any]] = []
    missing_files: list[str] = []

    def _check_entry(entry_name: str, source_files: list[dict[str, Any]]) -> None:
        for item in source_files:
            rel_path = _validate_portable_relative_path(item["path"], label=entry_name)
            expected_sha = str(item["sha256"]).strip().lower()
            full_path = root / rel_path
            if not full_path.exists():
                missing_files.append(rel_path)
                continue
            actual_sha = _sha256_file(full_path)
            if actual_sha != expected_sha:
                mismatches.append(
                    {
                        "entry": entry_name,
                        "path": rel_path,
                        "expected_sha256": expected_sha,
                        "actual_sha256": actual_sha,
                    }
                )
            else:
                verified.append({"entry": entry_name, "path": rel_path, "sha256": actual_sha})

    for ds_name, ds_entry in loaded.get("datasets", {}).items():
        if ds_entry.get("inclusion_status") in {"pending_download", "pending_validation"}:
            continue
        _check_entry(ds_name, ds_entry.get("source_files", []))

    for comp_name, comp_entry in loaded.get("complementary_stage4_datasets", {}).items():
        if comp_entry.get("inclusion_status") in {"pending_download", "pending_validation"}:
            continue
        _check_entry(comp_name, comp_entry.get("source_files", []))

    for ref_name, ref_entry in loaded.get("reference_atlases", {}).items():
        if ref_entry.get("source_files"):
            _check_entry(ref_name, ref_entry["source_files"])

    if strict and (missing_files or mismatches):
        raise ValueError(
            f"SHA-256 verification failed: missing={missing_files}, mismatches={mismatches}."
        )

    return {
        "verified_count": len(verified),
        "verified": verified,
        "missing_files": missing_files,
        "mismatches": mismatches,
    }


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _to_portable_path(raw_path: Path | str, project_root: Path | None = None) -> str:
    """Convert paths inside PROJECT_ROOT to portable POSIX relative strings; preserve external tmp paths."""
    root = (project_root or PROJECT_ROOT).resolve()
    p = Path(raw_path)
    try:
        resolved = p.resolve() if p.is_absolute() else (root / p).resolve()
        rel = resolved.relative_to(root)
        return rel.as_posix()
    except ValueError:
        return p.as_posix()


def _normalize_paths_recursive(obj: Any, project_root: Path | None = None) -> Any:
    """Recursively normalize any path strings inside dict/list metadata to portable relative paths."""
    root = (project_root or PROJECT_ROOT).resolve()
    root_prefix = root.as_posix().rstrip("/") + "/"
    if isinstance(obj, dict):
        return {k: _normalize_paths_recursive(v, project_root=root) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_normalize_paths_recursive(v, project_root=root) for v in obj]
    if isinstance(obj, Path):
        return _to_portable_path(obj, project_root=root)
    if isinstance(obj, str) and obj.startswith(root_prefix):
        return _to_portable_path(obj, project_root=root)
    return obj


def get_git_commit_info(project_root: Path | None = None) -> dict[str, Any]:
    """Retrieve current Git commit SHA, branch, and dirty flag safely without failing offline CI."""
    root = project_root or PROJECT_ROOT
    try:
        sha = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=root, stderr=subprocess.DEVNULL, text=True
        ).strip()
        branch = subprocess.check_output(
            ["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=root, stderr=subprocess.DEVNULL, text=True
        ).strip()
        status = subprocess.check_output(
            ["git", "status", "--porcelain"], cwd=root, stderr=subprocess.DEVNULL, text=True
        ).strip()
        return {"git_commit": sha or "unavailable", "git_branch": branch or "unavailable", "git_dirty": bool(status)}
    except Exception:
        return {"git_commit": "unavailable", "git_branch": "unavailable", "git_dirty": None}


def get_software_versions() -> dict[str, Any]:
    """Record exact Python runtime, core bioinformatics packages, and R/limma availability."""
    packages = (
        "biopython",
        "pandas",
        "numpy",
        "scipy",
        "matplotlib",
        "anndata",
        "scanpy",
        "statsmodels",
        "pydeseq2",
        "pyyaml",
        "python-dotenv",
        "requests",
        "alphagenome",
    )
    pkg_versions: dict[str, str] = {}
    for pkg in packages:
        try:
            pkg_versions[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            pkg_versions[pkg] = "not_installed"

    rscript = shutil.which("Rscript")
    if rscript:
        try:
            limma_ver = subprocess.check_output(
                [rscript, "-e", "cat(as.character(packageVersion('limma')))"],
                stderr=subprocess.DEVNULL,
                text=True,
            ).strip()
            r_limma_env = f"R_installed_limma_{limma_ver}" if limma_ver else "R_installed_limma_unavailable"
        except Exception:
            r_limma_env = "R_installed_limma_check_failed"
    else:
        r_limma_env = "not_installed_python_smyth_ebayes_used"

    return {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "r_limma_environment": r_limma_env,
        "packages": pkg_versions,
    }


def _summarize_files(paths: list[Path | str] | None, read_yaml_version: bool = False) -> list[dict[str, Any]]:
    summaries: list[dict[str, Any]] = []
    for raw_path in paths or []:
        path = Path(raw_path)
        portable = _to_portable_path(path)
        info: dict[str, Any] = {
            "path": portable,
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
    portable relative paths, Git commit, software versions, execution date, datasets, and disclaimers.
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

    now_utc = datetime.now(timezone.utc)
    git_info = get_git_commit_info()
    sw_info = get_software_versions()
    norm_extra = _normalize_paths_recursive(extra_metadata or {})
    norm_params = _normalize_paths_recursive(parameters or {})

    record: dict[str, Any] = {
        "pipeline_name": PIPELINE_NAME,
        "repository_url": REPOSITORY_URL,
        "analysis_name": analysis_name.strip(),
        "execution_date": now_utc.strftime("%Y-%m-%d"),
        "timestamp_utc": now_utc.isoformat(),
        "organism": EXPECTED_ORGANISM,
        "tax_id": EXPECTED_TAX_ID,
        "research_mode": "100% dry-lab computational research",
        "git_commit": git_info["git_commit"],
        "git_branch": git_info["git_branch"],
        "git_dirty": git_info["git_dirty"],
        "python_version": platform.python_version(),
        "software_versions": sw_info,
        "input_files": _summarize_files(input_files, read_yaml_version=False),
        "config_versions": _summarize_files(config_files, read_yaml_version=True),
        "parameters": norm_params,
        "datasets": list(datasets or []),
        "evidence_gap_disclaimers": merged_disclaimers,
        "extra_metadata": norm_extra,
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
            "execution_date": record["execution_date"],
            "timestamp_utc": record["timestamp_utc"],
            "organism": record["organism"],
            "tax_id": record["tax_id"],
            "research_mode": record["research_mode"],
            "git_commit": record["git_commit"],
            "python_version": record["python_version"],
            "software_versions_json": json.dumps(record["software_versions"]),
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


def normalize_existing_provenance_file(path: Path | str) -> dict[str, Any]:
    """Normalize paths in an existing provenance JSON to portable relative paths and inject Git/software metadata."""
    p = Path(path)
    data = json.loads(p.read_text(encoding="utf-8"))
    norm = _normalize_paths_recursive(data)
    git_info = get_git_commit_info()
    sw_info = get_software_versions()
    ts = str(norm.get("timestamp_utc") or "")
    norm.setdefault("execution_date", ts[:10] if len(ts) >= 10 else datetime.now(timezone.utc).strftime("%Y-%m-%d"))
    norm["git_commit"] = git_info["git_commit"]
    norm["git_branch"] = git_info["git_branch"]
    norm["git_dirty"] = git_info["git_dirty"]
    norm["software_versions"] = sw_info
    with p.open("w", encoding="utf-8") as handle:
        json.dump(norm, handle, indent=2, sort_keys=False)
        handle.write("\n")
    return norm
