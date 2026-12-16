"""Deterministic validation suite for CARTAtlas tables, Markdown reports, provenance logs, and figures."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import re
import sys
from typing import Any

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.panels import APPROVED_TARGET_GENES, FORMER_ALTERNATIVE_TARGETS  # noqa: E402


_ABS_USER_PATH_RE = re.compile(r"(?:^|[\s\"'])(?:/Users/|/home/|[A-Za-z]:[\\/])")
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")

ACTIVE_THREE_TARGET_TABLES = (
    "genoqc_sequence_metrics.csv",
    "phase4_lbcl_descriptive_summary.csv",
    "phase4_mcl_microarray_ebayes.csv",
    "phase4_rr_ball_paired_pseudobulk_stats.csv",
    "phase4_rr_ball_pseudobulk_counts.csv",
    "phase4_antigen_escape_treatment_shifts.csv",
    "phase4_disease_differential_stats.csv",
    "phase5_rna_detection_donor_metrics.csv",
    "phase5_rna_detection_summary.csv",
    "phase5_coexpression_donor_metrics.csv",
    "phase5_coexpression_summary.csv",
    "phase5_depth_and_threshold_sensitivity.csv",
    "phase6_bcell_development_rna_donor_metrics.csv",
    "phase6_bcell_development_rna_summary.csv",
    "phase6_bcell_development_protein_summary.csv",
    "phase6_gse132509_pediatric_evaluation.csv",
    "phase6_safety_normal_tissue_rna.csv",
    "phase6_safety_normal_tissue_protein_hpa_v26.csv",
    "phase6_safety_normal_tissue_profile.csv",
    "phase7_transcript_integrity_qc.csv",
    "phase7_variant_impact_summary.csv",
)

ACTIVE_AUDIT_TABLES = ("phase7_alphamissense_total_audit.csv",)

ACTIVE_PROVENANCE_JSONS = (
    "phase4_statistics_provenance.json",
    "phase5_rna_detection_coexpression_provenance.json",
    "phase6_development_safety_provenance.json",
    "phase7_antigen_escape_provenance.json",
)

PHASE8_REQUIRED_FIGURES = (
    "phase8_01_sequence_length_comparison.png",
    "phase8_02_gc_percentage_comparison.png",
    "phase8_03_nucleotide_composition_qc.png",
    "phase8_04_bcell_development_atlas.png",
    "phase8_05_disease_target_profiles.png",
    "phase8_07_target_coexpression_combinations.png",
    "phase8_08_transcript_integrity_and_relapse_shifts.png",
    "phase8_09_normal_tissue_safety.png",
)


def validate_csv_table(csv_path: Path | str, *, allow_legacy_audit: bool = False) -> dict[str, Any]:
    """
    Validate CSV structural integrity, numeric bounds (0-100 percentages, 0-1 p-values & fractions),
    missing-data vs. measured-zero distinctness, and strict 3-target scope (CD19, MS4A1, CD22).
    """
    path = Path(csv_path)
    if not path.exists():
        raise FileNotFoundError(f"CSV file not found: {path}")

    with path.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle))
    if not rows:
        raise ValueError(f"[{path.name}] CSV file is empty.")
    header = rows[0]
    if not header or any(not str(col).strip() for col in header):
        raise ValueError(f"[{path.name}] CSV header contains empty column names.")
    expected_ncols = len(header)
    for idx, row in enumerate(rows[1:], start=2):
        if len(row) != expected_ncols:
            raise ValueError(
                f"[{path.name}] Row {idx} has {len(row)} columns, expected {expected_ncols}."
            )

    df = pd.read_csv(path)
    errors: list[str] = []

    # 1. Strict 3-target scope
    scope_df = df
    if allow_legacy_audit and "in_approved_three_target_scope" in df.columns:
        scope_df = df[df["in_approved_three_target_scope"].astype(bool)]
    for col in ("gene_symbol", "target_symbol", "target_a", "target_b"):
        if col in scope_df.columns:
            vals = set(scope_df[col].dropna().astype(str).str.strip().unique()) - {"", "ACTIVE_3_TARGET_TOTAL"}
            bad_vals = sorted(vals - set(APPROVED_TARGET_GENES))
            if bad_vals:
                errors.append(
                    f"Column '{col}' contains out-of-scope symbols {bad_vals} (retired alternatives or non-targets)."
                )

    # 2. Percentages in [0, 100] (deltas in [-100, 100]) & fractions in [0, 1]
    for col in df.columns:
        cl = col.lower()
        is_delta = cl.startswith("delta_") or "_sd" in cl or "_std" in cl or "min_pct" in cl or "max_pct" in cl
        if ("percentage" in cl or cl.endswith("_pct") or "_pct_" in cl) and not is_delta:
            num = pd.to_numeric(df[col], errors="coerce").dropna()
            if not num.empty and ((num < -1e-9) | (num > 100.0 + 1e-9)).any():
                errors.append(f"Percentage column '{col}' outside [0, 100]: min={num.min()}, max={num.max()}.")
        elif is_delta and ("pct" in cl or "percentage" in cl):
            num = pd.to_numeric(df[col], errors="coerce").dropna()
            if not num.empty and ((num < -100.0 - 1e-9) | (num > 100.0 + 1e-9)).any():
                errors.append(f"Delta percentage column '{col}' outside [-100, 100]: min={num.min()}, max={num.max()}.")

        if cl in {"p_value", "fdr_bh", "q_value", "padj", "adj_p_value", "raw_p_value"}:
            num = pd.to_numeric(df[col], errors="coerce").dropna()
            if not num.empty and ((num < -1e-12) | (num > 1.0 + 1e-12)).any():
                errors.append(f"P-value column '{col}' outside [0, 1]: min={num.min()}, max={num.max()}.")

        if (
            cl.startswith("fraction_")
            or cl.startswith("frac_")
            or cl.endswith("_fraction")
            or cl.endswith("_fraction_mean")
            or cl in {"coexpression_mean_donor", "union_mean_donor", "single_a_only_mean", "single_b_only_mean", "double_negative_mean"}
        ):
            num = pd.to_numeric(df[col], errors="coerce").dropna()
            if not num.empty and ((num < -1e-9) | (num > 1.0 + 1e-9)).any():
                errors.append(f"Fraction column '{col}' outside [0, 1]: min={num.min()}, max={num.max()}.")

    # 3. Missing data must remain distinct from measured zero
    missing_guards = (
        ("sampling_status", "not_sampled_in_dataset", ("rna_mean_expression", "rna_pct_expressing", "donor_level_detection_fraction_mean")),
        ("gene_presence_status", "not_measured", ("rna_mean_expression", "log2_fold_change", "p_value")),
        ("gtex_rna_status", "tissue_not_sampled", ("gtex_rna_tpm",)),
    )
    for status_col, missing_tag, num_cols in missing_guards:
        if status_col in df.columns:
            mask = df[status_col].astype(str) == missing_tag
            if mask.any():
                for n_col in num_cols:
                    if n_col in df.columns and df.loc[mask, n_col].notna().any():
                        errors.append(
                            f"Missing-data row ({status_col}='{missing_tag}') has non-null numeric value in '{n_col}'."
                        )

    if errors:
        raise ValueError(f"[{path.name}] CSV validation failed:\n  - " + "\n  - ".join(errors))

    return {
        "path": str(path),
        "rows": int(len(df)),
        "columns": int(len(header)),
        "status": "passed",
    }


def _split_markdown_row(line: str) -> list[str]:
    stripped = line.strip()
    if stripped.startswith("|"):
        stripped = stripped[1:]
    if stripped.endswith("|"):
        stripped = stripped[:-1]
    return [cell.strip() for cell in stripped.split("|")]


def validate_markdown_tables(md_path: Path | str) -> dict[str, Any]:
    """Verify every Markdown pipe table block has consistent header, separator, and row column counts."""
    path = Path(md_path)
    if not path.exists():
        raise FileNotFoundError(f"Markdown file not found: {path}")

    lines = path.read_text(encoding="utf-8").splitlines()
    tables_checked = 0
    in_code_fence = False
    i = 0
    while i < len(lines):
        stripped = lines[i].strip()
        if stripped.startswith("```"):
            in_code_fence = not in_code_fence
            i += 1
            continue
        if in_code_fence or not stripped.startswith("|"):
            i += 1
            continue

        block: list[tuple[int, str]] = []
        while i < len(lines) and lines[i].strip().startswith("|"):
            block.append((i + 1, lines[i].strip()))
            i += 1
        if len(block) < 2:
            raise ValueError(f"[{path.name}] Incomplete Markdown table near line {block[0][0]}.")
        tables_checked += 1
        header_cols = _split_markdown_row(block[0][1])
        expected = len(header_cols)
        for line_no, raw_line in block[1:]:
            cells = _split_markdown_row(raw_line)
            if len(cells) != expected:
                raise ValueError(
                    f"[{path.name}] Markdown table row at line {line_no} has {len(cells)} columns, expected {expected}."
                )

    return {"path": str(path), "tables_checked": tables_checked, "status": "passed"}


def validate_provenance_json(prov_path: Path | str, *, check_sha256: bool = True) -> dict[str, Any]:
    """Verify required provenance metadata, SHA-256 digests, and absence of non-portable paths."""
    path = Path(prov_path)
    if not path.exists():
        raise FileNotFoundError(f"Provenance JSON not found: {path}")

    raw_text = path.read_text(encoding="utf-8")
    if _ABS_USER_PATH_RE.search(raw_text):
        raise ValueError(f"[{path.name}] Provenance JSON contains non-portable absolute user path.")

    data = json.loads(raw_text)
    required_keys = (
        "pipeline_name",
        "analysis_name",
        "execution_date",
        "timestamp_utc",
        "git_commit",
        "software_versions",
        "input_files",
        "config_versions",
        "parameters",
        "datasets",
        "evidence_gap_disclaimers",
    )
    missing = [k for k in required_keys if k not in data]
    if missing:
        raise ValueError(f"[{path.name}] Provenance JSON missing required fields: {missing}.")

    if check_sha256:
        for grp in ("input_files", "config_versions"):
            for item in data.get(grp, []):
                if item.get("exists") and item.get("sha256"):
                    if not _SHA256_RE.match(str(item["sha256"]).lower()):
                        raise ValueError(f"[{path.name}] Invalid SHA-256 in {grp}: {item['sha256']!r}.")

    return {"path": str(path), "status": "passed"}


def run_phase8_full_validation(
    *,
    processed_dir: Path | str = PROJECT_ROOT / "data" / "processed",
    tables_dir: Path | str = PROJECT_ROOT / "results" / "tables",
    figures_dir: Path | str = PROJECT_ROOT / "results" / "figures",
    report_path: Path | str = PROJECT_ROOT / "results" / "reports" / "cartatlas_three_target_scientific_report.md",
    report_provenance_path: Path | str | None = None,
) -> dict[str, Any]:
    """Run deterministic Phase 8 validation across all active Phase 1-8 tables, provenance, figures, and report."""
    p_dir = Path(processed_dir)
    t_dir = Path(tables_dir)
    f_dir = Path(figures_dir)
    rep_path = Path(report_path)
    rep_prov = (
        Path(report_provenance_path)
        if report_provenance_path is not None
        else rep_path.with_name(f"{rep_path.stem}_provenance.json")
    )

    csv_results: list[dict[str, Any]] = []
    for name in ACTIVE_THREE_TARGET_TABLES:
        csv_path = (p_dir / name) if name == "genoqc_sequence_metrics.csv" else (t_dir / name)
        csv_results.append(validate_csv_table(csv_path, allow_legacy_audit=False))
    for name in ACTIVE_AUDIT_TABLES:
        csv_results.append(validate_csv_table(t_dir / name, allow_legacy_audit=True))

    prov_results: list[dict[str, Any]] = []
    for name in ACTIVE_PROVENANCE_JSONS:
        prov_results.append(validate_provenance_json(t_dir / name))
    prov_results.append(validate_provenance_json(rep_prov))

    fig_results: list[dict[str, Any]] = []
    for name in PHASE8_REQUIRED_FIGURES:
        fp = f_dir / name
        if not fp.exists() or fp.read_bytes()[:8] != b"\x89PNG\r\n\x1a\n":
            raise ValueError(f"Validated Phase 8 figure missing or invalid PNG: {fp}")
        fig_results.append({"path": str(fp), "size_bytes": fp.stat().st_size, "status": "passed"})

    md_res = validate_markdown_tables(rep_path)
    rep_text = rep_path.read_text(encoding="utf-8")
    leaked_legacy = [sym for sym in FORMER_ALTERNATIVE_TARGETS if sym in rep_text]
    if leaked_legacy:
        raise ValueError(
            f"Validated 3-target report references retired alternative targets {leaked_legacy}."
        )

    return {
        "csv_validated": len(csv_results),
        "provenance_validated": len(prov_results),
        "figures_validated": len(fig_results),
        "markdown_tables_validated": md_res["tables_checked"],
        "retired_targets_leaked": leaked_legacy,
        "status": "passed",
    }
