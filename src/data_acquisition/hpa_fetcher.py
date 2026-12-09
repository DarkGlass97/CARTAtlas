"""Polite Human Protein Atlas (HPA) XML fetcher for CD19, MS4A1, and CD22.

Retains tissue, cell_type, protein_evidence, antibody_reliability,
source_release, and missing_data_status strictly for the 3 approved CAR-T targets.
Follows HPA terms of use with sequential rate-limited HTTPS requests.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
import sys
import time
import urllib.request
import xml.etree.ElementTree as ET

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

HPA_TARGETS: tuple[tuple[str, str], ...] = (
    ("CD19", "ENSG00000177455"),
    ("MS4A1", "ENSG00000156738"),
    ("CD22", "ENSG00000012124"),
)

DEFAULT_HPA_V26_OUTPUT = PROJECT_ROOT / "data" / "raw" / "reference" / "hpa_v26_three_targets_protein.csv"


def _strip_namespaces(root: ET.Element) -> None:
    for elem in root.iter():
        if "}" in elem.tag:
            elem.tag = elem.tag.split("}", 1)[1]


def fetch_hpa_xml(ensembl_id: str, *, timeout: float = 30.0) -> bytes:
    url = f"https://www.proteinatlas.org/{ensembl_id}.xml"
    req = urllib.request.Request(
        url,
        headers={
            "User-Agent": "CARTAtlas-Research/1.0 (dry-lab bioinformatics audit; https://www.proteinatlas.org/about/licence)"
        },
    )
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def parse_hpa_ihc_xml(xml_bytes: bytes, gene_symbol: str, ensembl_id: str) -> list[dict[str, str]]:
    root = ET.fromstring(xml_bytes)
    _strip_namespaces(root)

    # Extract explicit HPA release version (e.g., <proteinAtlas schemaVersion="..." version="26.0"> or <entry version="...">)
    source_release = root.get("version") or ""
    if not source_release:
        entry_node = root.find(".//entry")
        if entry_node is not None and entry_node.get("version"):
            source_release = entry_node.get("version") or ""
    release_label = f"HPA_v{source_release.strip()}" if source_release.strip() else "HPA_live_unspecified_version"

    subcell_locs = [
        el.text.strip()
        for el in root.findall(".//subcellularLocation//location")
        if el.text and el.text.strip()
    ]
    subcellular_str = "; ".join(dict.fromkeys(subcell_locs)) if subcell_locs else "not_annotated"

    rows: list[dict[str, str]] = []
    entry_tes = root.findall("./entry/tissueExpression") or root.findall("./tissueExpression")
    ihc_tes = [te for te in entry_tes if te.get("technology") == "IHC" and te.get("assayType", "tissue") == "tissue"]
    if not ihc_tes:
        ihc_tes = [te for te in root.findall(".//tissueExpression") if te.get("technology") == "IHC" and te.get("source") == "HPA"][:1]
    for te in ihc_tes:
        ver_node = te.find("./verification[@type='validation']") or te.find("./verification")
        antibody_reliability = (
            ver_node.text.strip() if (ver_node is not None and ver_node.text and ver_node.text.strip()) else "unspecified"
        )

        for data_node in te.findall("./data"):
            tissue_node = data_node.find("tissue")
            if tissue_node is None or not (tissue_node.text and tissue_node.text.strip()):
                continue
            hpa_tissue_name = tissue_node.text.strip()
            organ_name = (tissue_node.get("organ") or "").strip()

            tissue_level_node = data_node.find("./level[@type='expression']") or data_node.find("./level")
            tissue_level = (
                tissue_level_node.text.strip()
                if (tissue_level_node is not None and tissue_level_node.text and tissue_level_node.text.strip())
                else ""
            )

            cell_nodes = data_node.findall("./tissueCell")
            if cell_nodes:
                for c_node in cell_nodes:
                    ct_el = c_node.find("cellType")
                    ct_name = (
                        ct_el.text.strip()
                        if (ct_el is not None and ct_el.text and ct_el.text.strip())
                        else "unspecified_cell_type"
                    )
                    c_lvl_el = c_node.find("./level[@type='expression']") or c_node.find("./level")
                    c_lvl = (
                        c_lvl_el.text.strip()
                        if (c_lvl_el is not None and c_lvl_el.text and c_lvl_el.text.strip())
                        else ""
                    )
                    lvl = c_lvl or tissue_level
                    missing_status = "measured" if lvl else "missing_protein_evidence"
                    rows.append(
                        {
                            "gene_symbol": gene_symbol,
                            "ensembl_id": ensembl_id,
                            "tissue": hpa_tissue_name.lower().replace(" ", "_").replace("-", "_"),
                            "hpa_tissue_name": hpa_tissue_name,
                            "organ": organ_name,
                            "cell_type": ct_name,
                            "protein_level": lvl or "missing_protein_evidence",
                            "tissue_summary_level": tissue_level or "missing_protein_evidence",
                            "reliability_score": antibody_reliability,
                            "subcellular_location": subcellular_str,
                            "source_release": release_label,
                            "missing_data_status": missing_status,
                        }
                    )
            else:
                missing_status = "measured" if tissue_level else "missing_protein_evidence"
                rows.append(
                    {
                        "gene_symbol": gene_symbol,
                        "ensembl_id": ensembl_id,
                        "tissue": hpa_tissue_name.lower().replace(" ", "_").replace("-", "_"),
                        "hpa_tissue_name": hpa_tissue_name,
                        "organ": organ_name,
                        "cell_type": "tissue_summary_unspecified_cell_type",
                        "protein_level": tissue_level or "missing_protein_evidence",
                        "tissue_summary_level": tissue_level or "missing_protein_evidence",
                        "reliability_score": antibody_reliability,
                        "subcellular_location": subcellular_str,
                        "source_release": release_label,
                        "missing_data_status": missing_status,
                    }
                )
    return rows


def fetch_and_save_hpa_three_targets(output_path: Path = DEFAULT_HPA_V26_OUTPUT) -> Path:
    all_rows: list[dict[str, str]] = []
    for idx, (sym, ensg) in enumerate(HPA_TARGETS):
        if idx > 0:
            time.sleep(0.6)
        xml_bytes = fetch_hpa_xml(ensg)
        parsed = parse_hpa_ihc_xml(xml_bytes, sym, ensg)
        all_rows.extend(parsed)
        rels = sorted({r["source_release"] for r in parsed})
        reliabilities = sorted({r["reliability_score"] for r in parsed})
        print(f"[HPA] {sym} ({ensg}): {len(parsed)} cell-type/tissue records | release={rels} | reliability={reliabilities}")

    df = pd.DataFrame(all_rows)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_path, index=False)
    sha = hashlib.sha256(output_path.read_bytes()).hexdigest()
    print(f"[OK] Saved {output_path} ({len(df)} rows, {output_path.stat().st_size} bytes, sha256={sha})")
    return output_path


if __name__ == "__main__":
    fetch_and_save_hpa_three_targets()
