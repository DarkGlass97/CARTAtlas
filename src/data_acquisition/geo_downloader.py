"""Manifest-driven GEO/reference source retrieval and SHA-256 verification."""

from pathlib import Path
from typing import Any, Callable
import urllib.request

from src.provenance import (
    PROJECT_ROOT,
    _sha256_file,
    load_dataset_manifest,
    validate_dataset_for_role,
)


def _default_url_downloader(url: str, dest_path: Path) -> None:
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    urllib.request.urlretrieve(url, dest_path)  # noqa: S310


def retrieve_dataset_sources(
    accession_id: str,
    *,
    analytical_role: str = "malignant_bcell_quantification",
    manifest_path: Path | str | None = None,
    project_root: Path | str | None = None,
    downloader: Callable[[str, Path], None] | None = None,
    force: bool = False,
) -> dict[str, Any]:
    """
    Validate dataset inclusion status, download missing source files from manifest URLs
    if not yet present locally (or when force=True), and verify SHA-256 checksums.
    Blocks 'pending_download' and 'excluded' datasets for disallowed roles.
    """
    manifest = load_dataset_manifest(manifest_path=manifest_path)
    entry = validate_dataset_for_role(
        accession_id,
        analytical_role=analytical_role,
        manifest=manifest,
        manifest_path=manifest_path,
    )

    root = Path(project_root) if project_root is not None else PROJECT_ROOT
    dl_func = downloader or _default_url_downloader

    source_files = entry.get("source_files", [])
    urls = entry.get("downloaded_file_urls", [])
    url_by_basename = {u.rsplit("/", 1)[-1]: u for u in urls}

    results: list[dict[str, Any]] = []
    for item in source_files:
        rel_path = item["path"]
        expected_sha = str(item["sha256"]).strip().lower()
        dest_path = root / rel_path
        basename = dest_path.name

        downloaded_now = False
        if force or not dest_path.exists():
            src_url = url_by_basename.get(basename)
            if not src_url:
                raise ValueError(
                    f"[{accession_id}] Missing local file '{rel_path}' and no matching URL in downloaded_file_urls."
                )
            dl_func(src_url, dest_path)
            downloaded_now = True

        actual_sha = _sha256_file(dest_path)
        if actual_sha != expected_sha:
            raise ValueError(
                f"[{accession_id}] SHA-256 mismatch for '{rel_path}': "
                f"expected {expected_sha}, got {actual_sha}."
            )

        results.append(
            {
                "path": rel_path,
                "sha256": actual_sha,
                "size_bytes": dest_path.stat().st_size,
                "downloaded_now": downloaded_now,
            }
        )

    return {
        "accession_id": accession_id,
        "inclusion_status": entry["inclusion_status"],
        "verified_files": results,
    }
