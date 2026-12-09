"""Targeted AlphaMissense (EBI AlphaFold DB) and AlphaGenome Atlas AVI acquisition for CD19, MS4A1, and CD22."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import math
import os
from pathlib import Path
import sys
from typing import Any

from dotenv import load_dotenv
import numpy as np
import pandas as pd
import requests

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from src.panels import APPROVED_TARGET_GENES  # noqa: E402


PINNED_ALPHAGENOME_SDK_VERSION = "2.1.0"
ALPHAGENOME_MODEL_VERSION = "AlphaGenome 1 (AG1 / v1)"
ALPHAGENOME_ATLAS_RELEASE = "AlphaGenome Atlas (GENCODE v46 / GRCh38)"
AVI_PREDICTION_TYPE = "AlphaGenome Variant Impact (AVI) Phred-scaled composite & modality scores"
ALPHAMISSENSE_MODEL_VERSION = "AlphaMissense_v1_AFDB_v4"

# Strictly scoped to CD19, MS4A1 (CD20), and CD22
THREE_TARGET_VARIANT_SPECS: dict[str, dict[str, Any]] = {
    "CD19": {
        "target_symbol": "CD19",
        "uniprot_id": "P15391",
        "transcript_id": "NM_001770.6",
        "ensembl_transcript_id": "ENST00000538922.8",
        "ensembl_gene_id": "ENSG00000177455",
        "protein_id": "NP_001761.3",
        "expected_protein_length_aa": 556,
        "extracellular_aa_ranges": ((20, 291),),
        "alphamissense_url": "https://alphafold.ebi.ac.uk/files/AF-P15391-F1-aa-substitutions.csv",
        "chromosome": "chr16",
        "genomic_interval_hg38": "chr16:28931965-28939342",
        "avi_windows_1based": (
            ("promoter_tss_exon1", 28931965, 28932464),
            ("ectodomain_exon4_6_junction", 28933750, 28934249),
        ),
    },
    "MS4A1": {
        "target_symbol": "MS4A1",
        "uniprot_id": "P11836",
        "transcript_id": "NM_152866.3",
        "ensembl_transcript_id": "ENST00000345732.9",
        "ensembl_gene_id": "ENSG00000156738",
        "protein_id": "NP_690605.1",
        "expected_protein_length_aa": 297,
        "extracellular_aa_ranges": ((80, 83), (142, 184)),
        "alphamissense_url": "https://alphafold.ebi.ac.uk/files/AF-P11836-F1-aa-substitutions.csv",
        "chromosome": "chr11",
        "genomic_interval_hg38": "chr11:60455752-60470752",
        "avi_windows_1based": (
            ("promoter_5utr_tss", 60455752, 60456251),
            ("ecl2_exon5_6_junction", 60465700, 60466199),
        ),
    },
    "CD22": {
        "target_symbol": "CD22",
        "uniprot_id": "P20273",
        "transcript_id": "NM_001771.4",
        "ensembl_transcript_id": "ENST00000085219.10",
        "ensembl_gene_id": "ENSG00000012124",
        "protein_id": "NP_001762.2",
        "expected_protein_length_aa": 847,
        "extracellular_aa_ranges": ((20, 687),),
        "alphamissense_url": "https://alphafold.ebi.ac.uk/files/AF-P20273-F1-aa-substitutions.csv",
        "chromosome": "chr19",
        "genomic_interval_hg38": "chr19:35319261-35347361",
        "avi_windows_1based": (
            ("promoter_tss_window", 35319261, 35319760),
            ("ectodomain_exon2_6_junction", 35331850, 35332349),
        ),
    },
}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _resolve_api_key(api_key: str | None = None) -> str | None:
    if api_key and str(api_key).strip():
        return str(api_key).strip()
    env_path = PROJECT_ROOT / ".env"
    if env_path.exists():
        load_dotenv(env_path, override=False)
    val = os.environ.get("ALPHAGENOME_API_KEY") or os.environ.get("ALPHA_GENOME_API_KEY") or ""
    cleaned = val.strip()
    return cleaned if cleaned else None


def _in_ranges(pos: int, ranges: tuple[tuple[int, int], ...]) -> bool:
    return any(lo <= pos <= hi for lo, hi in ranges)


def fetch_alphamissense_three_targets(
    output_dir: Path | str = PROJECT_ROOT / "data" / "raw" / "reference",
    *,
    raw_subdir: str = "alphamissense_three_targets",
    timeout: int = 60,
    overwrite: bool = True,
) -> dict[str, Any]:
    """
    Download raw EBI AlphaFold DB AlphaMissense substitution tables strictly for CD19, MS4A1, CD22
    and assemble the complete per-variant records table with full provenance.
    """
    ref_dir = Path(output_dir)
    raw_dir = ref_dir / raw_subdir
    raw_dir.mkdir(parents=True, exist_ok=True)
    unified_out = ref_dir / "phase7_alphamissense_three_targets_variants.csv.gz"

    ts_utc = datetime.now(timezone.utc).isoformat()
    all_frames: list[pd.DataFrame] = []
    file_records: list[dict[str, Any]] = []

    for sym in APPROVED_TARGET_GENES:
        spec = THREE_TARGET_VARIANT_SPECS[sym]
        uid = spec["uniprot_id"]
        url = spec["alphamissense_url"]
        raw_csv = raw_dir / f"AF-{uid}-F1-aa-substitutions.csv"

        if overwrite or not raw_csv.exists():
            resp = requests.get(url, timeout=timeout)
            resp.raise_for_status()
            raw_csv.write_bytes(resp.content)

        raw_df = pd.read_csv(raw_csv)
        expected_rows = int(spec["expected_protein_length_aa"]) * 19
        if len(raw_df) != expected_rows:
            raise ValueError(
                f"Unexpected AlphaMissense row count for {sym} ({uid}): "
                f"expected {expected_rows}, observed {len(raw_df)}."
            )

        parsed = raw_df["protein_variant"].astype(str).str.extract(r"^([A-Z*])(\d+)([A-Z*])$")
        pos_series = pd.to_numeric(parsed[1], errors="raise").astype(int)
        ec_flags = pos_series.map(lambda p: _in_ranges(int(p), spec["extracellular_aa_ranges"]))

        norm_df = pd.DataFrame(
            {
                "target_symbol": sym,
                "reference_genome": "GRCh38",
                "genomic_coordinate": "not_applicable_protein_level_aa_substitution",
                "reference_allele": "not_applicable_protein_level_aa_substitution",
                "alternate_allele": "not_applicable_protein_level_aa_substitution",
                "protein_variant": raw_df["protein_variant"].astype(str),
                "reference_aa": parsed[0].astype(str),
                "protein_position": pos_series,
                "alternate_aa": parsed[2].astype(str),
                "in_extracellular_domain": ec_flags.astype(bool),
                "transcript_id": spec["transcript_id"],
                "ensembl_transcript_id": spec["ensembl_transcript_id"],
                "protein_id": spec["protein_id"],
                "uniprot_id": uid,
                "prediction_model": "AlphaMissense",
                "model_or_package_version": ALPHAMISSENSE_MODEL_VERSION,
                "score": pd.to_numeric(raw_df["am_pathogenicity"], errors="raise").astype(float),
                "score_metric": "am_pathogenicity_probability",
                "am_class": raw_df["am_class"].astype(str).str.strip().str.lower(),
                "source": url,
                "scoring_timestamp": ts_utc,
                "variant_origin_class": "theoretically_enumerated_aa_substitution",
                "is_theoretically_enumerated": True,
                "is_observed_human_or_tumor_variant": False,
                "evidence_category": "predicted_structural_or_regulatory_impact",
            }
        )
        all_frames.append(norm_df)
        file_records.append(
            {
                "target_symbol": sym,
                "uniprot_id": uid,
                "raw_csv_path": str(raw_csv),
                "row_count": int(len(norm_df)),
                "size_bytes": int(raw_csv.stat().st_size),
                "sha256": _sha256_file(raw_csv),
            }
        )

    combined = pd.concat(all_frames, ignore_index=True)
    combined.to_csv(unified_out, index=False, compression="gzip")

    return {
        "status": "downloaded_and_verified",
        "total_variants": int(len(combined)),
        "unified_variants_path": unified_out,
        "unified_sha256": _sha256_file(unified_out),
        "raw_files": file_records,
    }


def _cdf_to_phred(cdf_quantile: float) -> tuple[float, float]:
    tail = max(1e-7, 1.0 - float(cdf_quantile))
    return tail, -10.0 * math.log10(tail)


def fetch_alphagenome_avi_three_targets(
    output_dir: Path | str = PROJECT_ROOT / "data" / "raw" / "reference",
    *,
    api_key: str | None = None,
) -> dict[str, Any]:
    """
    Optional authenticated workflow querying live AlphaGenome Atlas AVI scores strictly for
    CD19, MS4A1, and CD22, saving both complete input variants and complete per-variant scores.
    If no API key is configured, returns 'unavailable_pending_api_key' without fabricating scores.
    """
    ref_dir = Path(output_dir)
    ref_dir.mkdir(parents=True, exist_ok=True)
    inputs_out = ref_dir / "phase7_alphagenome_input_variants.csv.gz"
    scores_out = ref_dir / "phase7_alphagenome_avi_variant_scores.csv.gz"

    resolved_key = _resolve_api_key(api_key)
    if resolved_key is None:
        return {
            "status": "unavailable_pending_api_key",
            "reason": "ALPHAGENOME_API_KEY / ALPHA_GENOME_API_KEY not configured; no variant scores fabricated.",
            "input_variants_path": None,
            "scored_variants_path": None,
        }

    sdk_version = importlib.metadata.version("alphagenome")
    if sdk_version != PINNED_ALPHAGENOME_SDK_VERSION:
        raise RuntimeError(
            f"Pinned AlphaGenome SDK version mismatch: expected '{PINNED_ALPHAGENOME_SDK_VERSION}', "
            f"found '{sdk_version}'."
        )

    from alphagenome.atlas import atlas
    from alphagenome.data import genome

    client = atlas.create(resolved_key)
    ts_utc = datetime.now(timezone.utc).isoformat()
    input_rows: list[dict[str, Any]] = []
    score_rows: list[dict[str, Any]] = []

    for sym in APPROVED_TARGET_GENES:
        spec = THREE_TARGET_VARIANT_SPECS[sym]
        chrom = spec["chromosome"]
        for win_label, start_1, end_1 in spec["avi_windows_1based"]:
            interval = genome.Interval(
                chromosome=chrom,
                start=int(start_1) - 1,
                end=int(end_1),
            )
            window_hg38 = f"{chrom}:{start_1}-{end_1}"
            res = client.query_interval(
                interval,
                requested_scorers=["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"],
                progress_bar=False,
            )
            if "AVI_SCORE" not in res:
                raise ValueError(
                    f"AlphaGenome Atlas did not return 'AVI_SCORE' for {sym} ({window_hg38})."
                )
            avi_adata = res["AVI_SCORE"]
            fi_adata = res.get("AVI_SCORE_FEATURE_IMPORTANCE")

            variant_objs = list(avi_adata.obs["variant"])
            raw_vals = np.ravel(avi_adata.X) if avi_adata.X is not None else np.full(len(variant_objs), np.nan)
            quantiles = (
                np.ravel(avi_adata.layers["quantiles"])
                if "quantiles" in avi_adata.layers
                else np.full(len(variant_objs), np.nan)
            )
            fi_matrix = fi_adata.X if (fi_adata is not None and fi_adata.X is not None) else None
            if fi_adata is not None and hasattr(fi_adata, "var") and "name" in fi_adata.var.columns:
                fi_names = [str(n) for n in fi_adata.var["name"]]
            elif fi_adata is not None and hasattr(fi_adata, "var_names"):
                fi_names = [str(n) for n in fi_adata.var_names]
            else:
                fi_names = []

            has_fi = fi_matrix is not None and bool(fi_names) and fi_matrix.shape[1] == len(fi_names)

            for idx, v_obj in enumerate(variant_objs):
                if isinstance(v_obj, genome.Variant):
                    v_chr = str(v_obj.chromosome)
                    v_pos = int(v_obj.position)
                    v_ref = str(v_obj.reference_bases)
                    v_alt = str(v_obj.alternate_bases)
                else:
                    parsed_v = genome.Variant.from_str(str(v_obj))
                    v_chr = str(parsed_v.chromosome)
                    v_pos = int(parsed_v.position)
                    v_ref = str(parsed_v.reference_bases)
                    v_alt = str(parsed_v.alternate_bases)

                coord_1 = f"{v_chr}:{v_pos}"
                var_str = f"{v_chr}:{v_pos}:{v_ref}>{v_alt}"

                raw_score = float(raw_vals[idx]) if np.isfinite(raw_vals[idx]) else np.nan
                q_val = float(quantiles[idx]) if np.isfinite(quantiles[idx]) else np.nan
                if np.isfinite(q_val):
                    tail_q, phred_score = _cdf_to_phred(q_val)
                else:
                    tail_q, phred_score = np.nan, np.nan

                top_mod = ""
                top_mod_val = np.nan
                if has_fi and fi_matrix is not None:
                    row_fi = np.ravel(fi_matrix[idx])
                    max_i = int(np.argmax(np.abs(row_fi)))
                    top_mod = fi_names[max_i]
                    top_mod_val = float(row_fi[max_i])

                input_rows.append(
                    {
                        "target_symbol": sym,
                        "reference_genome": "GRCh38",
                        "chromosome": v_chr,
                        "position_1based": v_pos,
                        "genomic_coordinate": coord_1,
                        "reference_allele": v_ref,
                        "alternate_allele": v_alt,
                        "variant_id": var_str,
                        "transcript_id": spec["transcript_id"],
                        "ensembl_transcript_id": spec["ensembl_transcript_id"],
                        "ensembl_gene_id": spec["ensembl_gene_id"],
                        "protein_id": spec["protein_id"],
                        "uniprot_id": spec["uniprot_id"],
                        "window_label": win_label,
                        "window_interval_hg38": window_hg38,
                        "variant_origin_class": "theoretically_enumerated_genomic_snv",
                        "is_theoretically_enumerated": True,
                        "is_observed_human_or_tumor_variant": False,
                    }
                )
                score_rows.append(
                    {
                        "target_symbol": sym,
                        "reference_genome": "GRCh38",
                        "chromosome": v_chr,
                        "position_1based": v_pos,
                        "genomic_coordinate": coord_1,
                        "reference_allele": v_ref,
                        "alternate_allele": v_alt,
                        "variant_id": var_str,
                        "transcript_id": spec["transcript_id"],
                        "ensembl_transcript_id": spec["ensembl_transcript_id"],
                        "ensembl_gene_id": spec["ensembl_gene_id"],
                        "protein_id": spec["protein_id"],
                        "uniprot_id": spec["uniprot_id"],
                        "window_label": win_label,
                        "window_interval_hg38": window_hg38,
                        "prediction_model": "AlphaGenome_AVI",
                        "model_or_package_version": f"{ALPHAGENOME_MODEL_VERSION} | SDK {sdk_version}",
                        "alphagenome_model_version": ALPHAGENOME_MODEL_VERSION,
                        "alphagenome_atlas_release": ALPHAGENOME_ATLAS_RELEASE,
                        "avi_prediction_type": AVI_PREDICTION_TYPE,
                        "alphagenome_sdk_version": sdk_version,
                        "score": float(phred_score),
                        "score_metric": "avi_phred_score",
                        "avi_raw_score": raw_score,
                        "avi_cdf_quantile": q_val,
                        "avi_tail_quantile": tail_q,
                        "avi_top_modality": top_mod,
                        "avi_top_modality_weight": top_mod_val,
                        "source": f"https://deepmind.google.com/science/alphagenome/atlas?q={window_hg38}&m=locus",
                        "scoring_timestamp": ts_utc,
                        "variant_origin_class": "theoretically_enumerated_genomic_snv",
                        "is_theoretically_enumerated": True,
                        "is_observed_human_or_tumor_variant": False,
                        "evidence_category": "predicted_structural_or_regulatory_impact",
                    }
                )

    inputs_df = pd.DataFrame(input_rows)
    scores_df = pd.DataFrame(score_rows)
    inputs_df.to_csv(inputs_out, index=False, compression="gzip")
    scores_df.to_csv(scores_out, index=False, compression="gzip")

    return {
        "status": "scored_and_saved",
        "total_input_variants": int(len(inputs_df)),
        "total_scored_variants": int(len(scores_df)),
        "alphagenome_sdk_version": sdk_version,
        "alphagenome_model_version": ALPHAGENOME_MODEL_VERSION,
        "alphagenome_atlas_release": ALPHAGENOME_ATLAS_RELEASE,
        "input_variants_path": inputs_out,
        "input_variants_sha256": _sha256_file(inputs_out),
        "scored_variants_path": scores_out,
        "scored_variants_sha256": _sha256_file(scores_out),
    }


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Acquire authentic individual AlphaMissense and AlphaGenome AVI records for CD19, MS4A1, CD22."
    )
    parser.add_argument("--skip-alphamissense", action="store_true")
    parser.add_argument("--skip-alphagenome", action="store_true")
    args = parser.parse_args(argv)

    if not args.skip_alphamissense:
        am_res = fetch_alphamissense_three_targets()
        print(
            f"[OK] AlphaMissense 3-target variants saved: {am_res['total_variants']} rows -> "
            f"{am_res['unified_variants_path']} (sha256={am_res['unified_sha256']})"
        )
        for rec in am_res["raw_files"]:
            print(
                f"     - {rec['target_symbol']} ({rec['uniprot_id']}): {rec['row_count']} rows | "
                f"{rec['size_bytes']} B | sha256={rec['sha256']}"
            )

    if not args.skip_alphagenome:
        ag_res = fetch_alphagenome_avi_three_targets()
        print(f"[OK] AlphaGenome AVI status: {ag_res['status']}")
        if ag_res["status"] == "scored_and_saved":
            print(
                f"     - Input variants: {ag_res['total_input_variants']} rows -> "
                f"{ag_res['input_variants_path']} (sha256={ag_res['input_variants_sha256']})"
            )
            print(
                f"     - Scored variants: {ag_res['total_scored_variants']} rows -> "
                f"{ag_res['scored_variants_path']} (sha256={ag_res['scored_variants_sha256']})"
            )


if __name__ == "__main__":
    main()
