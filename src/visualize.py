"""Publication-grade 300 DPI Matplotlib visualizers for CARTAtlas sequence QC (01_-03_) and Phases 2-7 (04_-09_)."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from src.panels import CANONICAL_BCELL_STAGES


PROCESSED_METRICS_PATH = Path("data/processed/genoqc_sequence_metrics.csv")
FIGURES_DIR = Path("results/figures")
EXPECTED_ANTIGENS = ["CD19", "CD20", "CD22"]
PRIMARY_SURFACE_ANTIGENS = ["CD19", "CD20", "CD22"]
ALL_SURFACE_ANTIGENS = PRIMARY_SURFACE_ANTIGENS

_ANTIGEN_SYMBOL_LABELS = {
    "CD20": "CD20\n(MS4A1)",
    "CD19": "CD19\n(CD19)",
    "CD22": "CD22\n(CD22)",
}


def _format_stratum_display(raw_stratum: str) -> str:
    """Compact verbose GEO metadata strings for clean figure tick labels."""
    return str(raw_stratum).replace("not_specified_in_geo_metadata", "Tx: unspecified")


def set_publication_style():
    """Apply clean, publication-grade Matplotlib style settings for scientific figures."""
    plt.rcParams.update({
        "font.sans-serif": "Arial",
        "font.size": 11,
        "axes.titlesize": 13,
        "axes.titleweight": "bold",
        "axes.labelsize": 11,
        "axes.labelweight": "bold",
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "legend.fontsize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def validate_metrics_dataframe(df: pd.DataFrame) -> None:
    """Ensure primary targets (and all present targets) are paired mRNA/CDS with valid ORFs."""
    mrna_present = set(df.loc[df["sequence_type"] == "mRNA", "target_antigen"].dropna().tolist())
    cds_present = set(df.loc[df["sequence_type"] == "CDS", "target_antigen"].dropna().tolist())
    for seq_type, present in (("mRNA", mrna_present), ("CDS", cds_present)):
        missing = sorted(set(EXPECTED_ANTIGENS) - present)
        if missing:
            raise ValueError(
                f"Cannot generate figures: missing {seq_type} metrics for {', '.join(missing)}."
            )
    if mrna_present != cds_present:
        raise ValueError(
            f"Cannot generate figures: unpaired mRNA/CDS targets ({sorted(mrna_present ^ cds_present)})."
        )
    out_of_scope = sorted((mrna_present | cds_present) - set(EXPECTED_ANTIGENS))
    if out_of_scope:
        raise ValueError(
            f"Cannot generate figures: out-of-scope targets detected ({out_of_scope}); "
            f"strictly permitted antigens are {EXPECTED_ANTIGENS}."
        )
    cds_rows = df[df["sequence_type"] == "CDS"]
    if not cds_rows["cds_valid_orf"].astype("boolean").fillna(False).all():
        raise ValueError("Cannot generate figures: one or more CDS records failed ORF validation.")


def _ordered_antigens_from_df(df: pd.DataFrame) -> list[str]:
    present = set(df["target_antigen"].dropna().astype(str).tolist())
    ordered = [a for a in ALL_SURFACE_ANTIGENS if a in present]
    extras = sorted(present - set(ordered))
    return ordered + extras


def prepare_paired_data(df: pd.DataFrame) -> tuple[list[str], pd.DataFrame, pd.DataFrame]:
    """Align mRNA and CDS records in canonical target order (Primary Ref then Alt Candidates)."""
    ordered_antigens = _ordered_antigens_from_df(df)
    mrna_df = (
        df[df["sequence_type"] == "mRNA"]
        .set_index("target_antigen")
        .reindex(ordered_antigens)
    )
    cds_df = (
        df[df["sequence_type"] == "CDS"]
        .set_index("target_antigen")
        .reindex(ordered_antigens)
    )
    labels: list[str] = []
    for ant in ordered_antigens:
        if ant in _ANTIGEN_SYMBOL_LABELS:
            labels.append(_ANTIGEN_SYMBOL_LABELS[ant])
        else:
            sym = str(mrna_df.loc[ant, "gene_symbol"]) if "gene_symbol" in mrna_df.columns and pd.notna(mrna_df.loc[ant, "gene_symbol"]) else ant
            labels.append(ant if sym == ant else f"{ant}\n({sym})")
    return labels, mrna_df, cds_df


def _annotate_sequence_groups(ax, ordered_antigens: list[str], bars_per_target: int, top_y: float) -> None:
    """Add subtle shading, divider, and header labels between Primary and Alt targets when both exist."""
    n_primary = sum(1 for a in ordered_antigens if a in PRIMARY_SURFACE_ANTIGENS)
    n_alt = len(ordered_antigens) - n_primary
    if n_primary == 0 or n_alt == 0:
        return
    split_x = n_primary * bars_per_target - 0.5
    ax.axvspan(-0.5, split_x, color="#F3F7FB", zorder=0)
    ax.axvline(split_x, color="#5C6B73", linestyle="--", linewidth=1.1, zorder=1)
    prim_mid = (n_primary * bars_per_target - 1) / 2.0
    alt_mid = n_primary * bars_per_target + (n_alt * bars_per_target - 1) / 2.0
    ax.text(
        prim_mid,
        top_y,
        f"Primary Reference (n={n_primary})",
        ha="center",
        va="top",
        fontsize=9.5,
        fontweight="bold",
        color="#2B5C8F",
    )
    ax.text(
        alt_mid,
        top_y,
        f"Alternative Surface Candidates (n={n_alt})",
        ha="center",
        va="top",
        fontsize=9.5,
        fontweight="bold",
        color="#3D5A6C",
    )


def plot_length_comparison(
    labels: list[str],
    mrna_df: pd.DataFrame,
    cds_df: pd.DataFrame,
    output_path: Path | str | None = None,
):
    """Figure 1: Grouped bar chart comparing mRNA and CDS sequence lengths across targets."""
    n_targets = len(labels)
    is_expanded = n_targets > 3
    x = np.arange(n_targets)
    width = 0.36

    fig, ax = plt.subplots(figsize=(16, 6.5) if is_expanded else (9, 5.5))
    ordered_antigens = list(mrna_df.index)
    max_len = float(max(mrna_df["sequence_length_bp"].max(), cds_df["sequence_length_bp"].max()))
    ylim_top = max_len * (1.26 if is_expanded else 1.18)
    _annotate_sequence_groups(ax, ordered_antigens, bars_per_target=1, top_y=ylim_top * 0.97)

    rects1 = ax.bar(
        x - width / 2,
        mrna_df["sequence_length_bp"],
        width,
        label="mRNA (MANE Select Transcript)",
        color="#2B5C8F",
        edgecolor="black",
        linewidth=0.7,
        zorder=2,
    )
    rects2 = ax.bar(
        x + width / 2,
        cds_df["sequence_length_bp"],
        width,
        label="CDS (Coding Sequence)",
        color="#4EA8DE",
        edgecolor="black",
        linewidth=0.7,
        zorder=2,
    )

    ax.set_title(
        f"Sequence Length Comparison: {n_targets} Human CAR-T Surface Targets (mRNA vs. CDS)",
        pad=14,
    )
    ax.set_ylabel("Sequence Length (bp)")
    ax.set_xlabel("Target Antigen (Official Gene Symbol)")
    ax.set_xticks(x)
    ax.set_xticklabels(
        labels,
        rotation=45 if is_expanded else 0,
        ha="right" if is_expanded else "center",
        fontsize=9.5 if is_expanded else 10,
    )
    ax.set_xlim(-0.6, n_targets - 0.4)
    ax.set_ylim(0, ylim_top)
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)
    ax.legend(frameon=True, loc="upper left" if is_expanded else "upper right", bbox_to_anchor=(0.0, 0.91) if is_expanded else None)

    lbl_size = 8.2 if is_expanded else 9.5
    ax.bar_label(rects1, padding=3, fontsize=lbl_size, fontweight="bold")
    ax.bar_label(rects2, padding=3, fontsize=lbl_size, fontweight="bold")

    out_path = Path(output_path) if output_path is not None else FIGURES_DIR / "01_sequence_length_comparison.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {out_path}")
    return out_path


def plot_gc_comparison(
    labels: list[str],
    mrna_df: pd.DataFrame,
    cds_df: pd.DataFrame,
    output_path: Path | str | None = None,
):
    """Figure 2: Grouped bar chart comparing mRNA and CDS GC percentages across targets."""
    n_targets = len(labels)
    is_expanded = n_targets > 3
    x = np.arange(n_targets)
    width = 0.36

    fig, ax = plt.subplots(figsize=(16, 6.5) if is_expanded else (9, 5.5))
    ordered_antigens = list(mrna_df.index)
    max_gc = float(max(mrna_df["GC_percentage"].max(), cds_df["GC_percentage"].max()))
    ylim_top = max(92.0 if is_expanded else 75.0, max_gc * 1.24)
    _annotate_sequence_groups(ax, ordered_antigens, bars_per_target=1, top_y=ylim_top * 0.97)

    rects1 = ax.bar(
        x - width / 2,
        mrna_df["GC_percentage"],
        width,
        label="mRNA GC%",
        color="#2A9D8F",
        edgecolor="black",
        linewidth=0.7,
        zorder=2,
    )
    rects2 = ax.bar(
        x + width / 2,
        cds_df["GC_percentage"],
        width,
        label="CDS GC%",
        color="#E9C46A",
        edgecolor="black",
        linewidth=0.7,
        zorder=2,
    )

    ax.axhline(50.0, color="#6C757D", linestyle=":", linewidth=1.2, label="50% GC Reference", zorder=1)

    ax.set_title(
        f"GC Content (%) Comparison Across {n_targets} Human CAR-T Surface Targets",
        pad=14,
    )
    ax.set_ylabel("GC Percentage (%)")
    ax.set_xlabel("Target Antigen (Official Gene Symbol)")
    ax.set_xticks(x)
    ax.set_xticklabels(
        labels,
        rotation=45 if is_expanded else 0,
        ha="right" if is_expanded else "center",
        fontsize=9.5 if is_expanded else 10,
    )
    ax.set_xlim(-0.6, n_targets - 0.4)
    ax.set_ylim(0, ylim_top)
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)
    ax.legend(frameon=True, loc="upper left" if is_expanded else "upper right", ncol=3 if is_expanded else 1, bbox_to_anchor=(0.0, 0.91) if is_expanded else None)

    fmt_str = "%.1f%%" if is_expanded else "%.2f%%"
    lbl_size = 7.8 if is_expanded else 9.5
    ax.bar_label(rects1, fmt=fmt_str, padding=3, fontsize=lbl_size, fontweight="bold")
    ax.bar_label(rects2, fmt=fmt_str, padding=3, fontsize=lbl_size, fontweight="bold")

    out_path = Path(output_path) if output_path is not None else FIGURES_DIR / "02_gc_percentage_comparison.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {out_path}")
    return out_path


def plot_nucleotide_composition(df: pd.DataFrame, output_path: Path | str | None = None):
    """Figure 3: Stacked bar chart showing A, T, G, C, and ambiguous base percentages."""
    ordered_antigens = _ordered_antigens_from_df(df)
    order_map = {ant: idx for idx, ant in enumerate(ordered_antigens)}
    type_map = {"mRNA": 0, "CDS": 1}
    df_sorted = df.copy()
    df_sorted["t_order"] = df_sorted["target_antigen"].map(order_map)
    df_sorted["s_order"] = df_sorted["sequence_type"].map(type_map)
    df_sorted = df_sorted.sort_values(["t_order", "s_order"]).reset_index(drop=True)

    is_expanded = len(ordered_antigens) > 3
    x_labels = []
    for _, row in df_sorted.iterrows():
        ant = str(row["target_antigen"])
        sym = str(row["gene_symbol"])
        seq_t = str(row["sequence_type"])
        head = ant if ant == sym else f"{ant} ({sym})"
        x_labels.append(f"{head} [{seq_t}]" if is_expanded else f"{ant} ({sym})\n[{seq_t}]")

    total = df_sorted["sequence_length_bp"]
    a_pct = df_sorted["A_count"] / total * 100
    t_pct = df_sorted["T_count"] / total * 100
    g_pct = df_sorted["G_count"] / total * 100
    c_pct = df_sorted["C_count"] / total * 100
    ambig_pct = df_sorted["total_ambiguous_percentage"]

    fig, ax = plt.subplots(figsize=(18, 6.8) if is_expanded else (10.5, 5.8))
    x = np.arange(len(x_labels))
    width = 0.62 if is_expanded else 0.55

    if is_expanded:
        _annotate_sequence_groups(ax, ordered_antigens, bars_per_target=2, top_y=110.5)

    ax.bar(x, a_pct, width, label="A (%)", color="#4C72B0", edgecolor="white", zorder=2)
    ax.bar(x, t_pct, width, bottom=a_pct, label="T (%)", color="#DD8452", edgecolor="white", zorder=2)
    ax.bar(x, g_pct, width, bottom=a_pct + t_pct, label="G (%)", color="#55A868", edgecolor="white", zorder=2)
    ax.bar(x, c_pct, width, bottom=a_pct + t_pct + g_pct, label="C (%)", color="#C44E52", edgecolor="white", zorder=2)
    ax.bar(
        x,
        ambig_pct,
        width,
        bottom=a_pct + t_pct + g_pct + c_pct,
        label="N / Ambiguous (%)",
        color="#333333",
        zorder=2,
    )

    ax.set_title(
        f"Nucleotide Base Composition Across {len(ordered_antigens)} Human Reference Targets (mRNA & CDS)",
        pad=14,
    )
    ax.set_ylabel("Nucleotide Composition (%)")
    ax.set_xlabel("Target Sequence & Type", labelpad=8)
    ax.set_xticks(x)
    ax.set_xticklabels(
        x_labels,
        rotation=45 if is_expanded else 0,
        ha="right" if is_expanded else "center",
        fontsize=8.6 if is_expanded else 9.5,
    )
    ax.set_xlim(-0.7, len(x_labels) - 0.3)
    ax.set_ylim(0, 113 if is_expanded else 108)
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.36 if is_expanded else -0.14),
        ncol=5,
        frameon=True,
    )

    out_path = Path(output_path) if output_path is not None else FIGURES_DIR / "03_nucleotide_composition_qc.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {out_path}")
    return out_path


def prepare_measured_bcell_development_panels(
    summary_df: pd.DataFrame,
    genes: list[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Filter B-cell development summary strictly to measured RNA and measured CITE-seq ADT rows."""
    required_cols = {
        "stage",
        "stage_order",
        "tissue_origin",
        "anatomical_compartment",
        "sampling_status",
        "gene_symbol",
        "target_tier",
        "rna_mean_expression",
        "rna_pct_expressing",
    }
    missing_cols = sorted(required_cols - set(summary_df.columns))
    if missing_cols:
        raise ValueError(
            f"Cannot plot B-cell development atlas: missing columns {missing_cols}."
        )
    if summary_df.empty:
        raise ValueError("Cannot plot B-cell development atlas: summary_df is empty.")

    tier_priority = {"primary_reference": 0}
    work = summary_df.copy()
    if "source_dataset" not in work.columns:
        work["source_dataset"] = "reference_cohort"
    if "age_group" not in work.columns:
        work["age_group"] = "not_reported"
    if "sorting_fraction" not in work.columns:
        work["sorting_fraction"] = "not_applicable"
    else:
        work["sorting_fraction"] = (
            work["sorting_fraction"].astype("object").fillna("not_applicable").astype(str)
        )

    work["_rna_mean_num"] = pd.to_numeric(work["rna_mean_expression"], errors="coerce")
    work["_rna_pct_num"] = pd.to_numeric(work["rna_pct_expressing"], errors="coerce")
    rna_df = work[
        (work["sampling_status"].astype(str) == "sampled")
        & work["_rna_mean_num"].notna()
        & work["_rna_pct_num"].notna()
    ].copy()
    if rna_df.empty:
        raise ValueError("Cannot plot B-cell development atlas: no measured RNA observations remain.")

    if "surface_protein_source" in work.columns and "surface_protein_abundance" in work.columns:
        work["_adt_num"] = pd.to_numeric(work["surface_protein_abundance"], errors="coerce")
        adt_df = work[
            (work["sampling_status"].astype(str) == "sampled")
            & (work["surface_protein_source"].astype(str) == "cite_seq_adt")
            & work["_adt_num"].notna()
        ].copy()
    else:
        adt_df = work.iloc[0:0].copy()

    gene_meta_df = rna_df[["gene_symbol", "target_tier"]].drop_duplicates().copy()
    if genes is not None:
        gene_rank = {g: i for i, g in enumerate(genes)}
        gene_meta_df = gene_meta_df[gene_meta_df["gene_symbol"].isin(gene_rank)].copy()
        gene_meta_df["gene_rank"] = gene_meta_df["gene_symbol"].map(gene_rank)
        gene_meta_df = gene_meta_df.sort_values(["gene_rank"], kind="mergesort").reset_index(drop=True)
    else:
        gene_meta_df["tier_rank"] = gene_meta_df["target_tier"].map(lambda t: tier_priority.get(str(t), 99))
        gene_meta_df = gene_meta_df.sort_values(["tier_rank", "gene_symbol"], kind="mergesort").reset_index(drop=True)

    if gene_meta_df.empty:
        raise ValueError("Cannot plot B-cell development atlas: no matching genes to display.")

    return rna_df, adt_df, gene_meta_df


def plot_bcell_development_atlas(
    summary_df: pd.DataFrame,
    output_path: Path | str | None = None,
    genes: list[str] | None = None,
    title: str | None = None,
) -> Path:
    """
    Figure 4: Measurement-aware normal B-cell development figure strictly separating:
      Panel A — Measured donor-stratified RNA expression & detection fraction ONLY.
      Panel B — Measured CITE-seq ADT surface protein abundance ONLY (omitted where unmeasured).
    """
    rna_df, adt_df, gene_meta_df = prepare_measured_bcell_development_panels(summary_df, genes=genes)

    set_publication_style()
    out_path = Path(output_path) if output_path is not None else FIGURES_DIR / "04_bcell_development_atlas.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    compartment_priority = {
        "bone_marrow": 0,
        "peripheral_blood": 1,
        "secondary_lymphoid": 2,
        "mucosa": 3,
    }
    col_key_cols = [
        "source_dataset",
        "anatomical_compartment",
        "tissue_origin",
        "age_group",
        "sorting_fraction",
        "stage",
        "stage_order",
        "sampling_status",
    ]

    def _build_sorted_cols(df_sub: pd.DataFrame) -> pd.DataFrame:
        keep_cols = list(col_key_cols)
        if "donor_count" in df_sub.columns:
            keep_cols.append("donor_count")
        if "single_donor_warning" in df_sub.columns:
            keep_cols.append("single_donor_warning")
        cols_df = df_sub[keep_cols].drop_duplicates(subset=col_key_cols[:-1]).copy()
        cols_df["comp_rank"] = cols_df["anatomical_compartment"].map(
            lambda c: compartment_priority.get(str(c), 99)
        )
        return cols_df.sort_values(
            ["stage_order", "comp_rank", "source_dataset", "sorting_fraction", "tissue_origin", "age_group"],
            kind="mergesort",
        ).reset_index(drop=True)

    rna_col_df = _build_sorted_cols(rna_df)
    has_adt = not adt_df.empty
    adt_col_df = _build_sorted_cols(adt_df) if has_adt else rna_col_df.iloc[0:0].copy()

    def _format_col_labels(cols_df: pd.DataFrame, *, compact: bool = True) -> list[str]:
        ds_short = {
            "Jardine_2021_Fetal_BM": "Jardine",
            "King_2021_Tonsil": "King",
            "GSE182434_Tonsil_T2": "T2",
        }
        frac_short = {
            "Total": "Tot",
            "MBC_enriched": "MBC",
            "CD19+CD20+": "CD19+20+",
        }
        age_short_map = {
            "3-year-old stage": "3y",
            "5-year-old stage": "5y",
            "6-year-old stage": "6y",
            "9-year-old stage": "9y",
        }
        labels = []
        multi_ds = cols_df["source_dataset"].nunique() > 1
        for _, c_row in cols_df.iterrows():
            d_cnt = int(c_row["donor_count"]) if "donor_count" in c_row and pd.notna(c_row["donor_count"]) else 0
            warn = "*" if bool(c_row.get("single_donor_warning", False)) else ""
            ds_txt = ds_short.get(str(c_row["source_dataset"]), str(c_row["source_dataset"]))
            sort_txt = str(c_row["sorting_fraction"])
            sort_tag = frac_short.get(sort_txt, sort_txt)
            age_tag = age_short_map.get(str(c_row["age_group"]), "")
            if compact:
                parts = [ds_txt] if multi_ds else []
                parts.append(str(c_row["stage"]))
                if sort_txt not in {"not_applicable", "unspecified"}:
                    parts.append(sort_tag)
                meta_bits = [b for b in (age_tag, f"n={d_cnt}{warn}") if b]
                labels.append(f"{' | '.join(parts)} ({', '.join(meta_bits)})")
            else:
                labels.append(f"{c_row['stage']} (n={d_cnt}{warn})")
        return labels

    n_rows = len(gene_meta_df)
    n_rna_cols = len(rna_col_df)
    n_adt_cols = len(adt_col_df)
    fig_w = max(11.5, 0.56 * n_rna_cols + 4.2)

    if has_adt:
        fig_h = max(8.8, 0.62 * n_rows * 2 + 5.8)
        fig = plt.figure(figsize=(fig_w, fig_h))
        adt_frac = min(0.55, max(0.24, (n_adt_cols * 2.2 + 2.0) / max(fig_w, 12.0)))
        gs = fig.add_gridspec(
            2,
            2,
            height_ratios=[1.15, 1.0],
            width_ratios=[adt_frac, 1.0 - adt_frac],
            hspace=0.78,
            wspace=0.12,
        )
        ax_rna = fig.add_subplot(gs[0, :])
        ax_prot = fig.add_subplot(gs[1, 0])
        ax_note = fig.add_subplot(gs[1, 1])
        ax_note.axis("off")
    else:
        fig_h = max(5.2, 0.62 * n_rows + 3.4)
        fig, ax_rna = plt.subplots(figsize=(fig_w, fig_h))
        ax_prot = None
        ax_note = None

    rna_lookup = {
        (
            row["source_dataset"],
            row["tissue_origin"],
            row["age_group"],
            row["sorting_fraction"],
            row["stage"],
            row["gene_symbol"],
        ): row
        for _, row in rna_df.iterrows()
    }
    measured_means = rna_df["_rna_mean_num"].dropna()
    vmin = float(measured_means.min()) if not measured_means.empty else 0.0
    vmax = float(measured_means.max()) if not measured_means.empty else 1.0
    if vmax <= vmin:
        vmax = vmin + 1.0

    xs, ys, sizes, colors = [], [], [], []
    for c_idx, c_row in rna_col_df.iterrows():
        for r_idx, g_row in gene_meta_df.iterrows():
            rec = rna_lookup.get(
                (
                    c_row["source_dataset"],
                    c_row["tissue_origin"],
                    c_row["age_group"],
                    c_row["sorting_fraction"],
                    c_row["stage"],
                    g_row["gene_symbol"],
                )
            )
            if rec is None:
                continue
            xs.append(c_idx)
            ys.append(r_idx)
            sizes.append(max(24.0, (float(rec["_rna_pct_num"]) / 100.0) * 240.0))
            colors.append(float(rec["_rna_mean_num"]))

    scatter = ax_rna.scatter(
        xs,
        ys,
        s=sizes,
        c=colors,
        cmap="viridis",
        vmin=vmin,
        vmax=vmax,
        edgecolors="#222222",
        linewidths=0.6,
        zorder=3,
    )
    ax_rna.set_yticks(range(n_rows))
    ax_rna.set_yticklabels(gene_meta_df["gene_symbol"].tolist(), fontsize=9.5)
    ax_rna.set_xlim(-0.6, n_rna_cols - 0.4)
    ax_rna.set_ylim(-0.6, n_rows - 0.4)
    ax_rna.invert_yaxis()
    ax_rna.grid(True, linestyle=":", alpha=0.35, zorder=1)
    ax_rna.set_ylabel("Target Gene (RNA)")
    ax_rna.set_xticks(range(n_rna_cols))
    ax_rna.set_xticklabels(_format_col_labels(rna_col_df, compact=True), rotation=42, ha="right", fontsize=7.6)
    ax_rna.set_title(
        f"Panel A: Measured Donor-Stratified Single-Cell RNA Expression (n={n_rna_cols} Measured Strata Only)",
        fontsize=10.5,
        fontweight="bold",
        pad=10,
    )
    for idx in range(1, n_rna_cols):
        if (
            rna_col_df.loc[idx, "source_dataset"] != rna_col_df.loc[idx - 1, "source_dataset"]
            or rna_col_df.loc[idx, "anatomical_compartment"] != rna_col_df.loc[idx - 1, "anatomical_compartment"]
        ):
            ax_rna.axvline(idx - 0.5, color="#888888", linestyle="--", linewidth=0.9, zorder=2)

    dot_handles = [
        ax_rna.scatter([], [], s=max(24.0, (pct / 100.0) * 240.0), color="#4C78A8", edgecolors="#222222", linewidths=0.6, label=f"{pct}%")
        for pct in (25, 50, 75, 100)
    ]
    ax_rna.legend(
        handles=dot_handles,
        title="Dot size: % detected (raw > 0)",
        loc="upper left",
        bbox_to_anchor=(1.075, 1.02),
        frameon=True,
        fontsize=7.6,
        title_fontsize=7.8,
        labelspacing=0.9,
    )

    cbar_rna = fig.colorbar(scatter, ax=ax_rna, pad=0.015, fraction=0.020, shrink=0.9)
    cbar_rna.set_label("Donor Mean RNA Expr.\n(log1p_normalized)", fontsize=8.3, fontweight="bold")

    if has_adt and ax_prot is not None:
        adt_lookup = {
            (
                row["source_dataset"],
                row["tissue_origin"],
                row["age_group"],
                row["sorting_fraction"],
                row["stage"],
                row["gene_symbol"],
            ): float(row["_adt_num"])
            for _, row in adt_df.iterrows()
        }
        prot_mat = np.full((n_rows, n_adt_cols), np.nan, dtype=float)
        for c_idx, c_row in adt_col_df.iterrows():
            for r_idx, g_row in gene_meta_df.iterrows():
                val = adt_lookup.get(
                    (
                        c_row["source_dataset"],
                        c_row["tissue_origin"],
                        c_row["age_group"],
                        c_row["sorting_fraction"],
                        c_row["stage"],
                        g_row["gene_symbol"],
                    )
                )
                if val is not None and np.isfinite(val):
                    prot_mat[r_idx, c_idx] = val

        finite_p = prot_mat[np.isfinite(prot_mat)]
        p_vmin = float(finite_p.min()) if finite_p.size else 0.0
        p_vmax = float(finite_p.max()) if (finite_p.size and finite_p.max() > p_vmin) else p_vmin + 1.0
        cmap_prot = plt.get_cmap("magma").with_extremes(bad="white")
        im_prot = ax_prot.imshow(prot_mat, aspect="auto", cmap=cmap_prot, vmin=p_vmin, vmax=p_vmax)
        for r_idx in range(n_rows):
            for c_idx in range(n_adt_cols):
                val = prot_mat[r_idx, c_idx]
                if np.isfinite(val):
                    txt_col = "white" if val < (p_vmin + p_vmax) / 2.0 else "#111111"
                    ax_prot.text(
                        c_idx,
                        r_idx,
                        f"{val:.1f}\nADT",
                        ha="center",
                        va="center",
                        fontsize=8.2,
                        color=txt_col,
                        fontweight="bold",
                    )

        ax_prot.set_yticks(range(n_rows))
        ax_prot.set_yticklabels(gene_meta_df["gene_symbol"].tolist(), fontsize=9.5)
        ax_prot.set_ylabel("Target Protein (ADT)")
        ax_prot.set_xticks(range(n_adt_cols))
        ax_prot.set_xticklabels(_format_col_labels(adt_col_df, compact=False), rotation=20, ha="right", fontsize=8.2)
        ax_prot.set_title(
            f"Panel B: Measured Surface CITE-seq ADT Protein Only\n(Jardine 2021 Fetal BM; 1 Pooled Sample, Descriptive Only; n={n_adt_cols} Measured Stages)",
            fontsize=9.8,
            fontweight="bold",
            pad=10,
        )
        cbar_prot = fig.colorbar(im_prot, ax=ax_prot, pad=0.04, fraction=0.055, shrink=0.92)
        cbar_prot.set_label("CITE-seq ADT\n(background_normalized_adt)", fontsize=8.0, fontweight="bold")

        if ax_note is not None:
            ax_note.text(
                0.04,
                0.52,
                "Measurement-Aware Coverage & Scale Policy:\n"
                "• Panel A: Phase 6 canonical 12-stage scRNA-seq subset (log1p_normalized; dot size = % raw > 0).\n"
                "  unknown_stage_policy='exclude' omits 2,489 Jardine (Pre-Pro-B, Pre-B unsplit) & 788 King (Pre-GC, Pre-PB);\n"
                "  zero-loss atlas in results/phase9c_normal_bcell_atlas/. Unsampled canonical stages omitted.\n"
                "• Compact labels: Jardine = Fetal BM (5th LMP mo); King = Pediatric tonsil (3/5/6/9y, Tot vs MBC);\n"
                "  T2 = GSE182434 Tonsil (adult/unspecified, CD19+20+). * = single or pooled donor (descriptive only).\n"
                "• Panel B: Jardine 2021 obsm['adt'] protein ONLY (scale: background_normalized_adt; 1 pooled fetal sample);\n"
                "  never mixed with RNA. RNA-only cohorts (King, T2) excluded from Panel B rather than imputed.",
                va="center",
                ha="left",
                fontsize=7.9,
                color="#333333",
                bbox={"boxstyle": "round,pad=0.6", "facecolor": "#F8F9FA", "edgecolor": "#CCCCCC"},
            )
    else:
        ax_rna.set_xlabel(
            "Measured Developmental Stages Stratified by Dataset, Tissue, Age (* = single/pooled donor descriptive only)",
            labelpad=10,
        )

    plot_title = title or "Normal Human B-Cell Development Reference Atlas (Measured RNA vs. Measured ADT)"
    fig.suptitle(plot_title, fontsize=13, fontweight="bold", y=0.985)
    fig.text(
        0.5,
        0.01,
        "Note: Unmeasured modalities and unsampled stages are excluded from panels rather than plotted as zeros or placeholders; RNA expression never implies surface CAR epitope density.",
        ha="center",
        va="bottom",
        fontsize=8.2,
        style="italic",
        color="#555555",
    )

    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {out_path}")
    return out_path


def _render_disease_heatmap_panel(
    ax,
    panel_df: pd.DataFrame,
    gene_rows: pd.DataFrame,
    col_df: pd.DataFrame,
    vmin: float,
    vmax: float,
    panel_title: str,
    show_x_labels: bool,
):
    """Render one heatmap sub-panel (surface targets vs. intracellular/diagnostic markers)."""
    n_rows = len(gene_rows)
    n_cols = len(col_df)
    mat = np.full((n_rows, n_cols), np.nan, dtype=float)

    lookup = {
        (row["disease"], row["dataset_accession"], row["stratum_label"], row["gene_symbol"]): row
        for _, row in panel_df.iterrows()
    }
    safety_map = {}
    for _, g_row in gene_rows.iterrows():
        gene = g_row["gene_symbol"]
        flags = panel_df.loc[panel_df["gene_symbol"] == gene, "safety_flag"].dropna().astype(str)
        non_empty = [f for f in flags.tolist() if f.strip()]
        safety_map[gene] = non_empty[0] if non_empty else ""

    for r_idx, g_row in gene_rows.iterrows():
        gene = g_row["gene_symbol"]
        for c_idx, c_row in col_df.iterrows():
            rec = lookup.get(
                (c_row["disease"], c_row["dataset_accession"], c_row["stratum_label"], gene)
            )
            if rec is not None and pd.notna(rec["rna_mean_expression"]):
                mat[r_idx, c_idx] = float(rec["rna_mean_expression"])

    cmap = plt.get_cmap("YlGnBu").with_extremes(bad="#EEEEEE")
    im = ax.imshow(mat, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax)

    mid_val = (vmin + vmax) / 2.0
    for r_idx in range(n_rows):
        for c_idx in range(n_cols):
            val = mat[r_idx, c_idx]
            if np.isnan(val):
                ax.text(c_idx, r_idx, "N/M", ha="center", va="center", fontsize=8, color="#777777")
            else:
                txt_color = "white" if val > mid_val else "#111111"
                ax.text(c_idx, r_idx, f"{val:.1f}", ha="center", va="center", fontsize=8, color=txt_color)

    y_labels = []
    for _, g_row in gene_rows.iterrows():
        gene = g_row["gene_symbol"]
        if safety_map.get(gene):
            y_labels.append(f"{gene} [safety flag]")
        elif g_row["target_tier"] == "primary_reference":
            y_labels.append(f"{gene} (Ref)")
        else:
            y_labels.append(gene)

    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(y_labels, fontsize=9)
    ax.set_title(panel_title, fontsize=11, fontweight="bold", loc="left", pad=8)

    # Divider between primary_reference and alternative_surface_candidate when both appear
    tiers = gene_rows["target_tier"].tolist()
    for idx in range(1, len(tiers)):
        if tiers[idx] != tiers[idx - 1]:
            ax.axhline(idx - 0.5, color="#222222", linestyle="-", linewidth=1.1)

    # Vertical dividers between diseases / datasets
    col_keys = list(zip(col_df["disease"], col_df["dataset_accession"]))
    for idx in range(1, len(col_keys)):
        if col_keys[idx] != col_keys[idx - 1]:
            ax.axvline(idx - 0.5, color="#444444", linestyle="--", linewidth=0.9)

    ax.set_xticks(range(n_cols))
    if show_x_labels:
        x_labels = [
            f"{c_row['disease']} [{c_row['dataset_accession']}]\n{_format_stratum_display(c_row['stratum_label'])}"
            for _, c_row in col_df.iterrows()
        ]
        ax.set_xticklabels(x_labels, rotation=28, ha="right", fontsize=8.8)
    else:
        ax.set_xticklabels([])

    return im


def plot_disease_target_profiles(
    summary_df: pd.DataFrame,
    output_path: Path | str | None = None,
    genes: list[str] | None = None,
    title: str | None = None,
) -> Path:
    """
    Figure 5: Stratified comparative heatmap across LBCL subtypes, MCL, and R/R B-ALL
    (pre-treatment vs. relapse), strictly separating CAR-T surface targets from
    intracellular/diagnostic biology markers.
    """
    required_cols = {
        "disease",
        "disease_category",
        "dataset_accession",
        "stratum_label",
        "gene_symbol",
        "target_tier",
        "is_cart_surface_target",
        "rna_mean_expression",
    }
    missing_cols = sorted(required_cols - set(summary_df.columns))
    if missing_cols:
        raise ValueError(
            f"Cannot plot disease target profiles: missing columns {missing_cols}."
        )
    if summary_df.empty:
        raise ValueError("Cannot plot disease target profiles: summary_df is empty.")

    set_publication_style()
    out_path = (
        Path(output_path)
        if output_path is not None
        else FIGURES_DIR / "05_disease_target_profiles.png"
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)

    plot_df = summary_df.copy()
    if "safety_flag" not in plot_df.columns:
        plot_df["safety_flag"] = ""

    if genes is not None:
        plot_df = plot_df[plot_df["gene_symbol"].isin(set(genes))].copy()
        if plot_df.empty:
            raise ValueError("Cannot plot disease target profiles: no matching genes found.")

    disease_order = {"LBCL": 0, "MCL": 1, "R/R B-ALL": 2}
    col_df = (
        plot_df[["disease", "disease_category", "dataset_accession", "stratum_label"]]
        .drop_duplicates()
        .copy()
    )
    col_df["disease_rank"] = col_df["disease"].map(lambda d: disease_order.get(str(d), 99))
    col_df = col_df.sort_values(
        ["disease_rank", "dataset_accession", "stratum_label"], kind="mergesort"
    ).reset_index(drop=True)

    # Deduplicate each gene into either surface panel or intracellular/diagnostic panel
    gene_info = (
        plot_df[["gene_symbol", "target_tier", "is_cart_surface_target"]]
        .drop_duplicates(subset=["gene_symbol"])
        .copy()
    )
    tier_rank_map = {
        "primary_reference": 0,
        "alternative_surface_candidate": 1,
        "intracellular_or_diagnostic": 2,
    }
    gene_info["tier_rank"] = gene_info["target_tier"].map(lambda t: tier_rank_map.get(str(t), 99))
    gene_info = gene_info.sort_values(["tier_rank", "gene_symbol"], kind="mergesort").reset_index(
        drop=True
    )

    surface_genes = gene_info[gene_info["is_cart_surface_target"].astype(bool)].reset_index(drop=True)
    non_target_genes = gene_info[~gene_info["is_cart_surface_target"].astype(bool)].reset_index(
        drop=True
    )

    measured_vals = pd.to_numeric(plot_df["rna_mean_expression"], errors="coerce").dropna()
    vmin = float(measured_vals.min()) if not measured_vals.empty else 0.0
    vmax = float(measured_vals.max()) if not measured_vals.empty else 1.0
    if vmax <= vmin:
        vmax = vmin + 1.0

    panels_to_draw = []
    if not surface_genes.empty:
        panels_to_draw.append(
            ("CAR-T Surface Targets (Primary Reference & Candidates)", surface_genes)
        )
    if not non_target_genes.empty:
        panels_to_draw.append(
            ("Intracellular / Diagnostic Biology Markers (Non-CAR-T Targets)", non_target_genes)
        )

    n_cols = len(col_df)
    height_ratios = [max(2, len(g_df)) for _, g_df in panels_to_draw]
    total_rows = sum(height_ratios)
    fig_w = max(10.0, 1.35 * n_cols + 3.5)
    fig_h = max(5.5, 0.44 * total_rows + 2.8)

    fig, axes = plt.subplots(
        nrows=len(panels_to_draw),
        ncols=1,
        figsize=(fig_w, fig_h),
        gridspec_kw={"height_ratios": height_ratios, "hspace": 0.25},
        squeeze=False,
    )

    last_im = None
    for idx, (panel_title, g_df) in enumerate(panels_to_draw):
        ax = axes[idx, 0]
        show_x = idx == (len(panels_to_draw) - 1)
        last_im = _render_disease_heatmap_panel(
            ax=ax,
            panel_df=plot_df,
            gene_rows=g_df,
            col_df=col_df,
            vmin=vmin,
            vmax=vmax,
            panel_title=panel_title,
            show_x_labels=show_x,
        )

    if last_im is not None:
        fig.subplots_adjust(left=0.14, right=0.87, bottom=0.20, top=0.88)
        cbar_ax = fig.add_axes([0.895, 0.25, 0.018, 0.54])
        cbar = fig.colorbar(last_im, cax=cbar_ax)
        cbar.set_label("Donor-Level Mean RNA Expression", fontsize=9.5, fontweight="bold")

    fig_title = title or "Disease-Stratified CAR-T Surface Targets & Biology Markers (LBCL, MCL, R/R B-ALL)"
    fig.suptitle(fig_title, fontsize=13, fontweight="bold", y=0.97)
    pending_diseases = [d for d in ("LBCL", "MCL", "R/R B-ALL") if d not in set(plot_df["disease"])]
    if pending_diseases:
        fig.text(
            0.5,
            0.935,
            f"Cohort Pending Download (Phase 3 Pilot Step 3): {', '.join(pending_diseases)}",
            ha="center",
            va="top",
            fontsize=9.2,
            color="#555555",
        )
    fig.text(
        0.5,
        0.015,
        "Note: Donor-level RNA summaries within each cohort (no cross-cohort pooling); R/R B-ALL is a precursor ALL (not a lymphoma). RNA does not prove surface protein density.",
        ha="center",
        va="bottom",
        fontsize=8.2,
        style="italic",
        color="#555555",
    )

    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {out_path}")
    return out_path


def plot_target_evidence_matrix(
    evidence_df: pd.DataFrame,
    output_path: Path | str | None = None,
    title: str | None = None,
) -> Path:
    """
    Figure 6: Non-composite multi-panel target discovery evidence grid displaying
    independent evidence dimensions across targets for LBCL, MCL, and R/R B-ALL.
    """
    forbidden_cols = {
        "composite_score",
        "total_score",
        "overall_score",
        "weighted_score",
        "rank_score",
        "priority_score",
        "combined_score",
        "target_score",
    }
    found_forbidden = sorted(forbidden_cols.intersection(set(evidence_df.columns)))
    if found_forbidden:
        raise ValueError(
            f"Refusing to plot forbidden composite score columns: {found_forbidden}."
        )

    required_cols = {
        "disease",
        "target_symbol",
        "target_role",
        "dim01_mean_expression",
        "dim01_pct_expressing",
        "dim04_inter_donor_cv",
        "dim05_protein_status",
        "dim06_tissue_audit_status",
        "dim08_evidence_tier",
    }
    missing_cols = sorted(required_cols - set(evidence_df.columns))
    if missing_cols:
        raise ValueError(
            f"Cannot plot target evidence matrix: missing columns {missing_cols}."
        )
    if evidence_df.empty:
        raise ValueError("Cannot plot target evidence matrix: evidence_df is empty.")

    set_publication_style()
    out_path = (
        Path(output_path)
        if output_path is not None
        else FIGURES_DIR / "06_target_discovery_matrix.png"
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)

    disease_order = ["LBCL", "MCL", "R/R B-ALL"]
    present_diseases = [d for d in disease_order if d in set(evidence_df["disease"])]
    for d in sorted(set(evidence_df["disease"])):
        if d not in present_diseases:
            present_diseases.append(d)

    dim_labels = [
        "Dim01:\nRNA Mean",
        "Dim03:\n% Expr",
        "Dim04:\nDonor CV",
        "Dim05:\nProtein",
        "Dim06:\nTissue Audit",
        "Dim08:\nCAR-T Tier",
    ]
    tier_text_map = {
        "clinically_approved_reference": "Approved\nRef",
        "clinical_trial_evidence": "Clinical\nTrial",
        "preclinical_evidence": "Preclinical",
        "hypothesis_exploratory": "Exploratory",
    }
    tier_color_map = {
        "clinically_approved_reference": "#2B5C8F",
        "clinical_trial_evidence": "#4EA8DE",
        "preclinical_evidence": "#A8DADC",
        "hypothesis_exploratory": "#E5E5E5",
    }

    max_targets = max(
        len(evidence_df[evidence_df["disease"] == d]) for d in present_diseases
    )
    n_panels = len(present_diseases)
    fig_w = max(18.0, 6.8 * n_panels)
    fig_h = max(6.4, 0.50 * max_targets + 3.0)

    fig, axes = plt.subplots(
        nrows=1,
        ncols=n_panels,
        figsize=(fig_w, fig_h),
        gridspec_kw={"wspace": 0.45} if n_panels > 1 else None,
        squeeze=False,
    )

    for p_idx, disease in enumerate(present_diseases):
        ax = axes[0, p_idx]
        sub = evidence_df[evidence_df["disease"] == disease].copy()
        role_rank = {"surface_reference": 0, "surface_candidate": 1}
        sub["role_rank"] = sub["target_role"].map(lambda r: role_rank.get(str(r), 99))
        sub = sub.sort_values(["role_rank", "target_symbol"], kind="mergesort").reset_index(
            drop=True
        )

        n_rows = len(sub)
        n_cols = len(dim_labels)
        ax.set_xlim(-0.5, n_cols - 0.5)
        ax.set_ylim(-0.5, n_rows - 0.5)
        ax.invert_yaxis()

        for r_idx, row in sub.iterrows():
            rna_mean = row["dim01_mean_expression"]
            pct_expr = row["dim01_pct_expressing"]
            cv_val = row["dim04_inter_donor_cv"]
            prot_status = str(row["dim05_protein_status"])
            tissue_status = str(row["dim06_tissue_audit_status"])
            tier_raw = str(row["dim08_evidence_tier"])

            cells = [
                (
                    f"{float(rna_mean):.2f}" if pd.notna(rna_mean) else "N/A",
                    "#D8ECFA" if pd.notna(rna_mean) else "#F1F1F1",
                    "#111111",
                ),
                (
                    f"{float(pct_expr):.0f}%" if pd.notna(pct_expr) else "N/A",
                    "#D8F3DC" if pd.notna(pct_expr) else "#F1F1F1",
                    "#111111",
                ),
                (
                    f"{float(cv_val):.2f}" if pd.notna(cv_val) else "N/A",
                    "#FFF3CD" if pd.notna(cv_val) else "#F1F1F1",
                    "#111111",
                ),
                (
                    "Available" if prot_status == "available" else "Missing",
                    "#B7E4C7" if prot_status == "available" else "#FADBD8",
                    "#111111" if prot_status == "available" else "#78281F",
                ),
                (
                    "Loaded" if tissue_status == "loaded" else "Pending P7",
                    "#D1ECF1" if tissue_status == "loaded" else "#EAECEE",
                    "#111111",
                ),
                (
                    tier_text_map.get(tier_raw, tier_raw),
                    tier_color_map.get(tier_raw, "#EAECEE"),
                    "white" if tier_raw == "clinically_approved_reference" else "#111111",
                ),
            ]

            for c_idx, (txt, bg_color, fg_color) in enumerate(cells):
                rect = plt.Rectangle(
                    (c_idx - 0.48, r_idx - 0.44),
                    0.96,
                    0.88,
                    facecolor=bg_color,
                    edgecolor="#CCCCCC",
                    linewidth=0.7,
                )
                ax.add_patch(rect)
                ax.text(
                    c_idx,
                    r_idx,
                    txt,
                    ha="center",
                    va="center",
                    fontsize=7.2,
                    fontweight="bold" if c_idx in {3, 5} else "normal",
                    color=fg_color,
                )

        # Divider between surface_reference and surface_candidate
        roles = sub["target_role"].tolist()
        for idx in range(1, len(roles)):
            if roles[idx] != roles[idx - 1]:
                ax.axhline(idx - 0.5, color="#222222", linewidth=1.2)

        y_labels = [
            f"{row['target_symbol']} (Ref)" if row["target_role"] == "surface_reference" else str(row["target_symbol"])
            for _, row in sub.iterrows()
        ]
        ax.set_yticks(range(n_rows))
        ax.set_yticklabels(y_labels, fontsize=8.8)
        ax.set_xticks(range(n_cols))
        ax.set_xticklabels(dim_labels, fontsize=8.2)
        if sub["dim01_mean_expression"].isna().all():
            panel_title = f"{disease} (Independent Dimensions)\nCohort Pending Download (Pilot Step 3)"
        else:
            panel_title = f"{disease} (Independent Dimensions)"
        ax.set_title(panel_title, fontsize=10.5, fontweight="bold", pad=10)
        ax.spines["left"].set_visible(False)
        ax.spines["bottom"].set_visible(False)

    fig_title = title or "Non-Composite Multi-Dimensional CAR-T Target Evidence Matrix"
    fig.suptitle(fig_title, fontsize=13, fontweight="bold", y=0.97)
    fig.subplots_adjust(bottom=0.14, top=0.84)
    fig.text(
        0.5,
        0.02,
        "Disclaimer: Independent dimensions only (no composite target score). RNA expression does not prove surface protein density or CAR recognition.",
        ha="center",
        va="bottom",
        fontsize=8.5,
        style="italic",
        color="#555555",
    )

    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {out_path}")
    return out_path


def plot_target_coexpression(
    summary_df: pd.DataFrame,
    output_path: Path | str | None = None,
    title: str | None = None,
) -> Path:
    """
    Figure 7: Donor-stratified stacked horizontal bar chart of single-cell target
    RNA co-detection patterns across disease, treatment, subtype, and sorting strata.
    """
    required_cols = {
        "disease",
        "stratum_label",
        "combination_label",
        "combo_size",
        "fraction_cells_all_targets_rna_detected_mean",
        "fraction_cells_target_a_only_rna_detected_mean",
        "fraction_cells_target_b_only_rna_detected_mean",
        "fraction_cells_no_target_rna_detected_mean",
        "fraction_cells_any_target_rna_detected_mean",
        "donor_count",
    }
    missing_cols = sorted(required_cols - set(summary_df.columns))
    if missing_cols:
        raise ValueError(
            f"Cannot plot target co-expression: missing columns {missing_cols}."
        )
    if summary_df.empty:
        raise ValueError("Cannot plot target co-expression: summary_df is empty.")

    plot_df = summary_df.copy()
    if "combination_measurement_status" in plot_df.columns:
        plot_df = plot_df[plot_df["combination_measurement_status"] == "measured"].copy()
    if plot_df.empty:
        raise ValueError("Cannot plot target co-expression: no measured combinations available.")

    set_publication_style()
    out_path = (
        Path(output_path)
        if output_path is not None
        else FIGURES_DIR / "07_target_coexpression_combinations.png"
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)

    disease_order = {"LBCL": 0, "MCL": 1, "R/R B-ALL": 2}
    plot_df["disease_rank"] = plot_df["disease"].map(lambda d: disease_order.get(str(d), 99))
    sort_cols = ["disease_rank", "stratum_label", "combo_size", "combination_label"]
    if "detection_threshold" in plot_df.columns:
        sort_cols.insert(2, "detection_threshold")
    if "sorting_fraction" in plot_df.columns:
        sort_cols.insert(2, "sorting_fraction")
    plot_df = plot_df.sort_values(sort_cols, kind="mergesort").reset_index(drop=True)

    y_labels = []
    for _, row in plot_df.iterrows():
        thresh_suffix = (
            f" [>{row['detection_threshold']:.1f}]"
            if "detection_threshold" in plot_df.columns and plot_df["detection_threshold"].nunique() > 1
            else ""
        )
        sort_suffix = (
            f" | {row['sorting_fraction']}"
            if "sorting_fraction" in plot_df.columns and str(row["sorting_fraction"]) != "unavailable_in_metadata"
            else ""
        )
        y_labels.append(
            f"{row['disease']} | {_format_stratum_display(row['stratum_label'])}{sort_suffix}\n"
            f"{row['combination_label']}{thresh_suffix} (n={int(row['donor_count'])})"
        )

    all_det = pd.to_numeric(
        plot_df["fraction_cells_all_targets_rna_detected_mean"], errors="coerce"
    ).fillna(0.0).to_numpy()
    a_only = np.where(
        plot_df["combo_size"] == 2,
        pd.to_numeric(plot_df["fraction_cells_target_a_only_rna_detected_mean"], errors="coerce").fillna(0.0),
        0.0,
    )
    b_only = np.where(
        plot_df["combo_size"] == 2,
        pd.to_numeric(plot_df["fraction_cells_target_b_only_rna_detected_mean"], errors="coerce").fillna(0.0),
        0.0,
    )
    if "fraction_cells_partial_targets_rna_detected_mean" in plot_df.columns:
        partial_vals = pd.to_numeric(
            plot_df["fraction_cells_partial_targets_rna_detected_mean"], errors="coerce"
        ).fillna(0.0)
    else:
        partial_vals = pd.Series(0.0, index=plot_df.index)
    partial_multi = np.where(plot_df["combo_size"] >= 3, partial_vals, 0.0)
    no_det = pd.to_numeric(
        plot_df["fraction_cells_no_target_rna_detected_mean"], errors="coerce"
    ).fillna(0.0).to_numpy()
    any_det = pd.to_numeric(
        plot_df["fraction_cells_any_target_rna_detected_mean"], errors="coerce"
    ).fillna(0.0).to_numpy()

    y = np.arange(len(plot_df))
    fig_h = max(5.5, 0.56 * len(plot_df) + 2.4)
    fig, ax = plt.subplots(figsize=(11.8, fig_h))

    bar_h = 0.68
    ax.barh(y, all_det, height=bar_h, color="#2B5C8F", edgecolor="white", label="All targets RNA detected")
    left_1 = all_det
    ax.barh(y, a_only, left=left_1, height=bar_h, color="#4EA8DE", edgecolor="white", label="Target A RNA only")
    left_2 = left_1 + a_only
    ax.barh(y, b_only, left=left_2, height=bar_h, color="#2A9D8F", edgecolor="white", label="Target B RNA only")
    left_3 = left_2 + b_only
    if (partial_multi > 0).any():
        ax.barh(
            y,
            partial_multi,
            left=left_3,
            height=bar_h,
            color="#E9C46A",
            edgecolor="white",
            label="Partial targets RNA detected (3-target)",
        )
    left_4 = left_3 + partial_multi
    ax.barh(
        y,
        no_det,
        left=left_4,
        height=bar_h,
        color="#D95F59",
        edgecolor="white",
        label="No target RNA detected (not proven antigen loss)",
    )

    for idx, any_frac in enumerate(any_det):
        ax.text(
            1.015,
            idx,
            f"Any RNA: {any_frac:.2f}",
            va="center",
            ha="left",
            fontsize=8.5,
            fontweight="bold",
            color="#222222",
        )

    ax.set_yticks(y)
    ax.set_yticklabels(y_labels, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0.0, 1.22)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Donor-Level Mean Fraction of Cells with Detected Transcript (0–1)")
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)
    fig.subplots_adjust(bottom=0.25, top=0.88)
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.45, -0.10),
        ncol=2,
        frameon=True,
        fontsize=8.5,
    )

    plot_title = title or "Single-Cell Target RNA Co-Detection Patterns & Sorting Strata (Donor-Aware)"
    ax.set_title(plot_title, pad=22)
    pending_dis = [d for d in ("LBCL", "MCL", "R/R B-ALL") if d not in set(plot_df["disease"])]
    if pending_dis:
        ax.text(
            0.5,
            1.01,
            f"Not represented in single-cell panel (bulk/pending): {', '.join(pending_dis)}",
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=9.2,
            color="#555555",
        )
    ax.text(
        0.45,
        -0.29,
        "Caveat: RNA detection does not prove surface antigen positivity or dual-target CAR superiority; sorting selection bias applies.",
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=8.3,
        style="italic",
        color="#555555",
    )

    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {out_path}")
    return out_path


def plot_antigen_escape_profiles(
    transcript_qc_df: pd.DataFrame | None = None,
    treatment_shifts_df: pd.DataFrame | None = None,
    output_path: Path | str | None = None,
    title: str | None = None,
) -> Path:
    """
    Figure 8: Two-panel antigen escape & transcript integrity figure (CD19, MS4A1, CD22).
    Panel A: Canonical vs. alternative transcript CDS length, ORF integrity, and evidence category.
    Panel B: Donor-stratified pre_treatment vs. relapse expression across CD19, MS4A1, and CD22.
    """
    has_qc = transcript_qc_df is not None and not transcript_qc_df.empty
    has_shifts = treatment_shifts_df is not None and not treatment_shifts_df.empty
    if not has_qc and not has_shifts:
        raise ValueError(
            "Cannot plot antigen escape profiles: both transcript_qc_df and treatment_shifts_df are empty."
        )

    set_publication_style()
    out_path = (
        Path(output_path)
        if output_path is not None
        else FIGURES_DIR / "08_antigen_escape_analysis.png"
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)

    n_panels = int(has_qc) + int(has_shifts)
    fig_w = 14.5 if n_panels == 2 else 8.5
    fig_h = 6.2
    fig, axes = plt.subplots(nrows=1, ncols=n_panels, figsize=(fig_w, fig_h), squeeze=False)
    ax_idx = 0

    if has_qc:
        req_qc = {
            "target_symbol",
            "transcript_id",
            "sequence_length_bp",
            "cds_valid_orf",
            "evidence_classification",
        }
        missing_qc = sorted(req_qc - set(transcript_qc_df.columns))
        if missing_qc:
            raise ValueError(f"transcript_qc_df missing required columns: {missing_qc}.")

        ax_a = axes[0, ax_idx]
        ax_idx += 1

        qc_df = transcript_qc_df.copy().reset_index(drop=True)
        class_colors = {
            "canonical_reference": "#2B5C8F",
            "experimentally_demonstrated_escape": "#C44E52",
            "experimentally_demonstrated_antigen_escape": "#C44E52",
            "predicted_structural_or_orf_impact": "#E9C46A",
            "predicted_structural_or_regulatory_impact": "#E9C46A",
            "transcript_isoform_observed_unverified": "#8D99AE",
            "observed_transcript_variation": "#8D99AE",
        }
        class_labels = {
            "canonical_reference": "Canonical Reference",
            "experimentally_demonstrated_escape": "Exp. Demonstrated Escape",
            "experimentally_demonstrated_antigen_escape": "Exp. Demonstrated Antigen Escape",
            "predicted_structural_or_orf_impact": "Predicted ORF/Structural Impact",
            "predicted_structural_or_regulatory_impact": "Predicted Structural/Reg. Impact",
            "transcript_isoform_observed_unverified": "Observed Isoform (Unverified)",
            "observed_transcript_variation": "Observed Transcript Variation",
        }

        y = np.arange(len(qc_df))
        colors = [
            class_colors.get(str(c), "#8D99AE") for c in qc_df["evidence_classification"]
        ]
        lengths = pd.to_numeric(qc_df["sequence_length_bp"], errors="coerce").fillna(0.0)
        bars = ax_a.barh(y, lengths, height=0.65, color=colors, edgecolor="#222222", linewidth=0.7)

        max_len = float(lengths.max()) if len(lengths) else 100.0
        for idx, row in qc_df.iterrows():
            status_tags = []
            if bool(row.get("frameshift_detected", False)):
                status_tags.append("Frameshift")
            elif bool(row.get("premature_stop_codon_detected", False)):
                status_tags.append("PTC")
            elif bool(row["cds_valid_orf"]):
                status_tags.append("Valid ORF")
            else:
                status_tags.append("Invalid ORF")

            delta_aa = row.get("delta_aa")
            if pd.notna(delta_aa) and not bool(row.get("is_canonical_reference", False)):
                status_tags.append(f"Δ{int(delta_aa)} aa")

            ax_a.text(
                float(lengths.iloc[idx]) + max_len * 0.02,
                idx,
                " | ".join(status_tags),
                va="center",
                ha="left",
                fontsize=8,
                color="#222222",
            )

        y_labels = [
            f"{row['target_symbol']} | {row['transcript_id']}"
            for _, row in qc_df.iterrows()
        ]
        ax_a.set_yticks(y)
        ax_a.set_yticklabels(y_labels, fontsize=8.5)
        ax_a.invert_yaxis()
        ax_a.set_xlim(0, max_len * 1.38 if max_len > 0 else 100)
        ax_a.set_xlabel("CDS Length (bp)")
        ax_a.set_title("Panel A: Transcript CDS Integrity & Evidence Tier", fontsize=11, fontweight="bold")
        ax_a.grid(axis="x", linestyle="--", alpha=0.4)
        ax_a.set_axisbelow(True)

        seen_classes = []
        for cls_name in qc_df["evidence_classification"].astype(str):
            if cls_name not in seen_classes:
                seen_classes.append(cls_name)
        handles = [
            plt.Rectangle((0, 0), 1, 1, facecolor=class_colors.get(c, "#8D99AE"), edgecolor="#222222")
            for c in seen_classes
        ]
        ax_a.legend(
            handles,
            [class_labels.get(c, c) for c in seen_classes],
            loc="lower right",
            fontsize=7.8,
            frameon=True,
        )

    if has_shifts:
        req_shifts = {
            "gene_symbol",
            "gene_group",
            "is_cart_surface_target",
            "gene_presence_status",
            "pre_donor_mean",
            "relapse_donor_mean",
        }
        missing_shifts = sorted(req_shifts - set(treatment_shifts_df.columns))
        if missing_shifts:
            raise ValueError(f"treatment_shifts_df missing required columns: {missing_shifts}.")

        ax_b = axes[0, ax_idx]
        sub = treatment_shifts_df[treatment_shifts_df["gene_presence_status"] == "measured"].copy()
        if sub.empty:
            raise ValueError("treatment_shifts_df has no measured genes to plot.")

        group_rank = {
            "primary_reference": 0,
            "alternative_surface_candidate": 1,
            "bcell_identity_regulator": 2,
        }
        sub["grp_rank"] = sub["gene_group"].map(lambda g: group_rank.get(str(g), 99))
        sub = sub.sort_values(["grp_rank", "gene_symbol"], kind="mergesort").reset_index(drop=True)

        y = np.arange(len(sub))
        bar_h = 0.36
        pre_vals = pd.to_numeric(sub["pre_donor_mean"], errors="coerce").fillna(0.0)
        rel_vals = pd.to_numeric(sub["relapse_donor_mean"], errors="coerce").fillna(0.0)

        ax_b.barh(
            y - bar_h / 2,
            pre_vals,
            height=bar_h,
            color="#4EA8DE",
            edgecolor="#222222",
            linewidth=0.6,
            label="Pre-treatment (Donor Mean)",
        )
        ax_b.barh(
            y + bar_h / 2,
            rel_vals,
            height=bar_h,
            color="#C44E52",
            edgecolor="#222222",
            linewidth=0.6,
            label="Relapse / Post-treatment (Donor Mean)",
        )

        # Divider separating CAR-T surface targets from intracellular identity regulators
        is_surf_list = sub["is_cart_surface_target"].astype(bool).tolist()
        for idx in range(1, len(is_surf_list)):
            if is_surf_list[idx] != is_surf_list[idx - 1]:
                ax_b.axhline(idx - 0.5, color="#222222", linestyle="--", linewidth=1.1)

        y_labels = [
            f"{row['gene_symbol']} (TF)" if not bool(row["is_cart_surface_target"]) else str(row["gene_symbol"])
            for _, row in sub.iterrows()
        ]
        max_x_b = float(max(pre_vals.max(), rel_vals.max(), 0.5))
        if {"delta_mean", "p_value", "fdr_bh"}.issubset(sub.columns):
            for idx, row in sub.iterrows():
                bar_max = float(max(pre_vals.iloc[idx], rel_vals.iloc[idx]))
                d_val = float(row["delta_mean"])
                p_val = float(row["p_value"])
                f_val = float(row["fdr_bh"])
                ax_b.text(
                    bar_max + max_x_b * 0.025,
                    idx,
                    f"Δ={d_val:+.3f} (p={p_val:.3f}, FDR={f_val:.3f})",
                    va="center",
                    ha="left",
                    fontsize=7.8,
                    color="#222222",
                )
        ax_b.set_xlim(0, max_x_b * 1.52)
        ax_b.set_yticks(y)
        ax_b.set_yticklabels(y_labels, fontsize=8.5)
        ax_b.invert_yaxis()
        ax_b.set_xlabel("Donor-Level Mean log1p RNA Expression (exploratory_paired_t_log_expr)")
        ax_b.set_title(
            "Panel B: Exploratory Paired t-Test on Donor Mean log1p Expression\n(GSE130116 n=7; Primary PyDESeq2 Pseudobulk in phase8_05 Panel C)",
            fontsize=10.0,
            fontweight="bold",
        )
        ax_b.grid(axis="x", linestyle="--", alpha=0.4)
        ax_b.set_axisbelow(True)
        ax_b.legend(loc="lower right", fontsize=8, frameon=True)

    fig_title = title or "Antigen Escape, Transcript Integrity & Relapse Expression Analysis"
    fig.suptitle(fig_title, fontsize=13, fontweight="bold", y=0.98)
    fig.text(
        0.5,
        0.01,
        "Caveat: RNA isoform detection does not prove surface epitope loss; predicted ORF truncation requires protein-level evidence.",
        ha="center",
        va="bottom",
        fontsize=8.3,
        style="italic",
        color="#555555",
    )

    plt.tight_layout(rect=[0, 0.04, 1, 0.94])
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {out_path}")
    return out_path


_MEASURED_HPA_LEVEL_MAP = {"not detected": 0.0, "low": 1.0, "medium": 2.0, "high": 3.0}


def prepare_measured_safety_panels(
    safety_df: pd.DataFrame | None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Split normal-tissue safety table strictly into measured GTEx RNA rows and measured HPA IHC rows."""
    if safety_df is None or safety_df.empty:
        empty = pd.DataFrame()
        return empty, empty

    req_safety = {
        "target_symbol",
        "tissue",
        "gtex_rna_status",
        "gtex_rna_tpm",
        "hpa_protein_status",
        "hpa_protein_level",
        "non_bcell_liability_flag",
    }
    missing_s = sorted(req_safety - set(safety_df.columns))
    if missing_s:
        raise ValueError(f"safety_df missing required columns: {missing_s}.")

    work = safety_df.copy()
    work["_gtex_num"] = pd.to_numeric(work["gtex_rna_tpm"], errors="coerce")
    work["_hpa_lvl_norm"] = work["hpa_protein_level"].astype(str).str.strip().str.lower()

    rna_measured = work[
        (work["gtex_rna_status"].astype(str) == "measured") & work["_gtex_num"].notna()
    ].copy()
    prot_measured = work[
        (work["hpa_protein_status"].astype(str) == "measured")
        & work["_hpa_lvl_norm"].isin(_MEASURED_HPA_LEVEL_MAP.keys())
    ].copy()
    return rna_measured, prot_measured


def plot_safety_and_tme_context(
    safety_df: pd.DataFrame | None = None,
    tme_summary_df: pd.DataFrame | None = None,
    output_path: Path | str | None = None,
    title: str | None = None,
) -> Path:
    """
    Figure 9: Measurement-aware Safety & TME context visualization strictly separating:
      Panel A1 — Measured GTEx normal tissue RNA expression ONLY.
      Panel A2 — Measured HPA normal tissue protein IHC ONLY.
      Panel B  — Donor-stratified TME T-cell state signatures (when provided).
    """
    rna_meas_df, prot_meas_df = prepare_measured_safety_panels(safety_df)
    has_rna = not rna_meas_df.empty
    has_prot = not prot_meas_df.empty

    tme_plot_df = None
    if tme_summary_df is not None and not tme_summary_df.empty:
        tme_plot_df = tme_summary_df.copy()
        if "record_type" in tme_plot_df.columns:
            tme_plot_df = tme_plot_df[
                tme_plot_df["record_type"] == "tme_signature_summary"
            ].copy()
        if tme_plot_df.empty:
            tme_plot_df = None
    has_tme = tme_plot_df is not None and not tme_plot_df.empty

    if not has_rna and not has_prot and not has_tme:
        raise ValueError(
            "Cannot plot safety and TME context: no measured RNA, HPA protein, or TME observations exist."
        )

    set_publication_style()
    out_path = (
        Path(output_path)
        if output_path is not None
        else FIGURES_DIR / "09_safety_and_tme_context.png"
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)

    ax_rna = None
    ax_prot = None
    ax_b = None

    if has_tme and (has_rna or has_prot):
        safety_rows = int(has_rna) + int(has_prot)
        fig = plt.figure(figsize=(21.0, 5.2 + 4.0 * safety_rows))
        gs = fig.add_gridspec(safety_rows, 2, width_ratios=[1.65, 1.0], wspace=0.58, hspace=0.52)
        row_idx = 0
        if has_rna:
            ax_rna = fig.add_subplot(gs[row_idx, 0])
            row_idx += 1
        if has_prot:
            ax_prot = fig.add_subplot(gs[row_idx, 0])
        ax_b = fig.add_subplot(gs[:, 1])
    elif has_rna and has_prot:
        fig = plt.figure(figsize=(16.5, 9.2))
        gs = fig.add_gridspec(
            2,
            2,
            height_ratios=[1.0, 1.1],
            width_ratios=[0.54, 0.46],
            hspace=0.58,
            wspace=0.14,
        )
        ax_rna = fig.add_subplot(gs[0, 0])
        ax_info = fig.add_subplot(gs[0, 1])
        ax_info.axis("off")
        ax_prot = fig.add_subplot(gs[1, :])
        ax_info.text(
            0.04,
            0.52,
            "Measurement-Aware Safety Scope:\n"
            f"• Panel A1 plots GTEx v10 tissues with measured RNA only\n  (n={rna_meas_df['tissue'].nunique()} measured tissues).\n"
            f"• Panel A2 plots HPA IHC tissues with measured protein\n  evidence only (n={prot_meas_df['tissue'].nunique()} measured tissues).\n"
            "• Unmeasured compartments (including GTEx missing\n  tissues and HPA missing_protein_evidence) are omitted\n  and never displayed as zero or 'Miss' placeholders.",
            va="center",
            ha="left",
            fontsize=9.0,
            color="#333333",
            bbox={"boxstyle": "round,pad=0.6", "facecolor": "#F8F9FA", "edgecolor": "#CCCCCC"},
        )
    elif has_rna:
        fig, ax_rna = plt.subplots(figsize=(10.5, 4.6))
    elif has_prot:
        fig, ax_prot = plt.subplots(figsize=(15.5, 4.8))
    else:
        fig, ax_b = plt.subplots(figsize=(11.5, 7.5))

    if has_rna and ax_rna is not None:
        targets_rna = rna_meas_df["target_symbol"].drop_duplicates().tolist()
        tissues_rna = rna_meas_df["tissue"].drop_duplicates().tolist()
        rna_mat = np.full((len(targets_rna), len(tissues_rna)), np.nan, dtype=float)
        rna_lookup = {
            (row["target_symbol"], row["tissue"]): float(row["_gtex_num"])
            for _, row in rna_meas_df.iterrows()
        }
        liab_map = (
            rna_meas_df.drop_duplicates("target_symbol")
            .set_index("target_symbol")["non_bcell_liability_flag"]
            .to_dict()
        )
        for r_idx, sym in enumerate(targets_rna):
            for c_idx, tissue in enumerate(tissues_rna):
                val = rna_lookup.get((sym, tissue))
                if val is not None and np.isfinite(val):
                    rna_mat[r_idx, c_idx] = val

        log_mat = np.where(np.isfinite(rna_mat), np.log10(np.maximum(rna_mat, 0.0) + 1.0), np.nan)
        finite_log = log_mat[np.isfinite(log_mat)]
        vmin = 0.0
        vmax = float(finite_log.max()) if finite_log.size and finite_log.max() > 0 else 1.0

        cmap_rna = plt.get_cmap("YlOrRd").with_extremes(bad="white")
        im_rna = ax_rna.imshow(log_mat, aspect="auto", cmap=cmap_rna, vmin=vmin, vmax=vmax)
        mid_val = (vmin + vmax) / 2.0
        for r_idx in range(len(targets_rna)):
            for c_idx in range(len(tissues_rna)):
                val = rna_mat[r_idx, c_idx]
                log_val = log_mat[r_idx, c_idx]
                if np.isfinite(val):
                    txt_col = "white" if log_val > mid_val else "#111111"
                    ax_rna.text(c_idx, r_idx, f"{val:.1f}", ha="center", va="center", fontsize=8.0, fontweight="bold", color=txt_col)

        y_labels = [f"{sym} [!]" if liab_map.get(sym, False) else sym for sym in targets_rna]
        ax_rna.set_yticks(range(len(targets_rna)))
        ax_rna.set_yticklabels(y_labels, fontsize=9.2)
        ax_rna.set_xticks(range(len(tissues_rna)))
        ax_rna.set_xticklabels([t.replace("_", " ") for t in tissues_rna], rotation=32, ha="right", fontsize=8.4)
        ax_rna.set_title(
            f"Panel A1: Measured Normal Tissue RNA Expression (GTEx TPM; n={len(tissues_rna)} Measured Tissues)",
            fontsize=10.3,
            fontweight="bold",
            pad=10,
        )
        cbar_rna = fig.colorbar(im_rna, ax=ax_rna, fraction=0.04, pad=0.03)
        cbar_rna.set_label("RNA: log10(TPM + 1)", fontsize=8.5, fontweight="bold")

    if has_prot and ax_prot is not None:
        targets_prot = prot_meas_df["target_symbol"].drop_duplicates().tolist()
        tissues_prot = prot_meas_df["tissue"].drop_duplicates().tolist()
        prot_mat = np.full((len(targets_prot), len(tissues_prot)), np.nan, dtype=float)
        prot_lookup = {
            (row["target_symbol"], row["tissue"]): row
            for _, row in prot_meas_df.iterrows()
        }
        hpa_rel_str = (
            str(prot_meas_df["hpa_source_release"].dropna().iloc[0])
            if "hpa_source_release" in prot_meas_df.columns and not prot_meas_df["hpa_source_release"].dropna().empty
            else "HPA"
        )
        for r_idx, sym in enumerate(targets_prot):
            for c_idx, tissue in enumerate(tissues_prot):
                rec = prot_lookup.get((sym, tissue))
                if rec is not None:
                    prot_mat[r_idx, c_idx] = _MEASURED_HPA_LEVEL_MAP[rec["_hpa_lvl_norm"]]

        cmap_prot = plt.get_cmap("Blues").with_extremes(bad="white")
        im_prot = ax_prot.imshow(prot_mat, aspect="auto", cmap=cmap_prot, vmin=0.0, vmax=3.0)
        short_lvl = {0.0: "ND", 1.0: "Low", 2.0: "Med", 3.0: "High"}
        for r_idx, sym in enumerate(targets_prot):
            for c_idx, tissue in enumerate(tissues_prot):
                p_code = prot_mat[r_idx, c_idx]
                if np.isfinite(p_code):
                    rec = prot_lookup.get((sym, tissue))
                    rel_short = str(rec.get("hpa_reliability", ""))[:3].title() if rec is not None else ""
                    txt_col = "white" if p_code >= 2.0 else "#111111"
                    lbl = f"{short_lvl[p_code]}\n{rel_short}" if rel_short else short_lvl[p_code]
                    ax_prot.text(c_idx, r_idx, lbl, ha="center", va="center", fontsize=6.4, color=txt_col)

        ax_prot.set_yticks(range(len(targets_prot)))
        ax_prot.set_yticklabels(targets_prot, fontsize=9.2)
        ax_prot.set_xticks(range(len(tissues_prot)))
        ax_prot.set_xticklabels([t.replace("_", " ") for t in tissues_prot], rotation=38, ha="right", fontsize=7.8)
        ax_prot.set_title(
            f"Panel A2: Measured Normal Tissue Protein IHC ({hpa_rel_str}; n={len(tissues_prot)} Measured Tissues Only)",
            fontsize=10.3,
            fontweight="bold",
            pad=10,
        )
        cbar_prot = fig.colorbar(im_prot, ax=ax_prot, fraction=0.022, pad=0.018, ticks=[0, 1, 2, 3])
        cbar_prot.ax.set_yticklabels(["Not detected", "Low", "Medium", "High"], fontsize=7.8)

    if has_tme and ax_b is not None:
        req_tme = {
            "disease",
            "dataset_accession",
            "stratum_label",
            "tme_only_mode",
            "signature_name",
            "signature_mean",
            "donor_count",
        }
        missing_t = sorted(req_tme - set(tme_plot_df.columns))
        if missing_t:
            raise ValueError(f"tme_summary_df missing required columns: {missing_t}.")

        sig_order = [
            "t_cell_activation_cytotoxicity",
            "t_cell_exhaustion_checkpoints",
            "t_cell_memory_persistence",
            "immunosuppressive_tme",
        ]
        sig_labels_map = {
            "t_cell_activation_cytotoxicity": "Activation /\nCytotoxicity",
            "t_cell_exhaustion_checkpoints": "Exhaustion /\nCheckpoints",
            "t_cell_memory_persistence": "Memory /\nPersistence",
            "immunosuppressive_tme": "Immuno-\nsuppression",
        }
        sigs_present = [s for s in sig_order if s in set(tme_plot_df["signature_name"])]
        for s in sorted(set(tme_plot_df["signature_name"])):
            if s not in sigs_present:
                sigs_present.append(s)

        strata_df = tme_plot_df[
            ["disease", "dataset_accession", "stratum_label", "tme_only_mode", "donor_count"]
        ].drop_duplicates().reset_index(drop=True)

        mat_b = np.full((len(strata_df), len(sigs_present)), np.nan, dtype=float)
        tme_lookup = {
            (row["disease"], row["dataset_accession"], row["stratum_label"], row["signature_name"]): row["signature_mean"]
            for _, row in tme_plot_df.iterrows()
        }
        for r_idx, s_row in strata_df.iterrows():
            for c_idx, sig_name in enumerate(sigs_present):
                val = tme_lookup.get(
                    (s_row["disease"], s_row["dataset_accession"], s_row["stratum_label"], sig_name)
                )
                if val is not None and pd.notna(val):
                    mat_b[r_idx, c_idx] = float(val)

        finite_b = mat_b[np.isfinite(mat_b)]
        vmin_b = float(finite_b.min()) if finite_b.size else 0.0
        vmax_b = float(finite_b.max()) if finite_b.size and finite_b.max() > vmin_b else vmin_b + 1.0

        cmap_b = plt.get_cmap("YlGnBu").with_extremes(bad="white")
        im_b = ax_b.imshow(mat_b, aspect="auto", cmap=cmap_b, vmin=vmin_b, vmax=vmax_b)

        mid_b = (vmin_b + vmax_b) / 2.0
        for r_idx in range(len(strata_df)):
            for c_idx in range(len(sigs_present)):
                val = mat_b[r_idx, c_idx]
                if np.isfinite(val):
                    txt_col = "white" if val > mid_b else "#111111"
                    ax_b.text(c_idx, r_idx, f"{val:.2f}", ha="center", va="center", fontsize=8.5, color=txt_col)

        y_labels_b = [
            f"{r['disease']} [{r['dataset_accession']}]"
            f"{' [TME-only]' if bool(r['tme_only_mode']) else ''}\n"
            f"{_format_stratum_display(r['stratum_label'])} (n={int(r['donor_count'])})"
            for _, r in strata_df.iterrows()
        ]
        ax_b.set_yticks(range(len(strata_df)))
        ax_b.set_yticklabels(y_labels_b, fontsize=8.2)
        ax_b.set_xticks(range(len(sigs_present)))
        ax_b.set_xticklabels([sig_labels_map.get(s, s) for s in sigs_present], fontsize=8.3)
        ax_b.set_title("Panel B: Donor-Stratified TME Immune Signatures", fontsize=10.5, fontweight="bold", pad=10)
        cbar_b = fig.colorbar(im_b, ax=ax_b, fraction=0.04, pad=0.04)
        cbar_b.set_label("Donor-Level Mean Signature", fontsize=8.5, fontweight="bold")

    fig_title = title or "Normal Tissue On-Target/Off-Tumor Safety (Measured RNA & Protein Only) & TME Context"
    fig.suptitle(fig_title, fontsize=13, fontweight="bold", y=0.985)
    fig.text(
        0.5,
        0.01,
        "Caveat: Only measured tissues are plotted (unmeasured compartments are omitted rather than imputed or drawn as placeholders); RNA absence never implies protein absence or safety.",
        ha="center",
        va="bottom",
        fontsize=8.2,
        style="italic",
        color="#555555",
    )

    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {out_path}")
    return out_path


def plot_phase8_disease_profiles(
    *,
    lbcl_det_df: pd.DataFrame,
    mcl_ebayes_df: pd.DataFrame,
    ball_deseq2_df: pd.DataFrame,
    output_path: Path | str | None = None,
) -> Path:
    """
    Phase 8 Multi-Platform Figure 5 (strictly CD19, MS4A1 [CD20], CD22):
      Panel A — LBCL (GSE182434, scRNA-seq, ABC n=3 / GCB n=1, raw_counts>0, FACS-biased)
      Panel B — MCL (GSE32018, Agilent bulk microarray, log2 ratio contrast MCL n=24 vs Controls n=13 + LN/Tonsil sensitivity)
      Panel C — R/R B-ALL (GSE130116, scRNA-seq paired pseudobulk DESeq2, n=7 paired patients, Relapse vs Diagnosis)
    Platform metrics and scales are strictly separated onto independent panels and axes.
    """
    set_publication_style()
    out_path = Path(output_path) if output_path is not None else FIGURES_DIR / "phase8_05_disease_target_profiles.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    targets = ["CD19", "MS4A1", "CD22"]
    target_disp = {"CD19": "CD19", "MS4A1": "MS4A1 (CD20)", "CD22": "CD22"}
    x = np.arange(len(targets))

    fig, (ax_a, ax_b, ax_c) = plt.subplots(1, 3, figsize=(17.5, 5.6), gridspec_kw={"wspace": 0.30})

    # Panel A: LBCL RNA detection fraction (threshold=0.0, raw_counts, CD19+CD20+ enriched fraction)
    lbcl_mask = (lbcl_det_df["detection_threshold"] == 0.0) & lbcl_det_df["sorting_fraction"].isin(
        ["CD19+CD20+", "CD19+CD20+_enriched_B_fraction"]
    )
    if "disease" in lbcl_det_df.columns:
        lbcl_mask = lbcl_mask & (lbcl_det_df["disease"] == "LBCL")
    if "detection_basis" in lbcl_det_df.columns:
        lbcl_mask = lbcl_mask & (lbcl_det_df["detection_basis"] == "raw_counts")
    lbcl_sub = lbcl_det_df[lbcl_mask].copy()
    if lbcl_sub.empty:
        raise ValueError("Missing LBCL CD19+CD20+ raw_counts rows in lbcl_det_df.")
    w = 0.34
    abc_vals = [
        float(lbcl_sub[(lbcl_sub["subtype"] == "ABC") & (lbcl_sub["gene_symbol"] == g)]["donor_level_detection_fraction_mean"].iloc[0]) * 100.0
        for g in targets
    ]
    gcb_vals = [
        float(lbcl_sub[(lbcl_sub["subtype"] == "GCB") & (lbcl_sub["gene_symbol"] == g)]["donor_level_detection_fraction_mean"].iloc[0]) * 100.0
        for g in targets
    ]
    r1 = ax_a.bar(x - w / 2, abc_vals, w, color="#2B5C8F", edgecolor="black", linewidth=0.7, label="ABC (n=3 donors, 2,498 cells)")
    r2 = ax_a.bar(x + w / 2, gcb_vals, w, color="#4EA8DE", edgecolor="black", linewidth=0.7, label="GCB (n=1 donor, 825 cells; descriptive)")
    ax_a.bar_label(r1, fmt="%.1f%%", padding=2, fontsize=8.0, fontweight="bold")
    ax_a.bar_label(r2, fmt="%.1f%%", padding=2, fontsize=8.0, fontweight="bold")
    ax_a.set_xticks(x)
    ax_a.set_xticklabels([target_disp[g] for g in targets])
    ax_a.set_ylim(0, 128)
    ax_a.set_ylabel("Donor-Level RNA Detection (% cells, counts > 0)")
    ax_a.set_title("Panel A: LBCL (GSE182434, scRNA-seq)\n[FACS CD19+/CD20+ Selection Bias]", fontsize=10.5, fontweight="bold")
    ax_a.grid(axis="y", linestyle="--", alpha=0.4)
    ax_a.set_axisbelow(True)
    ax_a.legend(loc="upper left", fontsize=7.6, frameon=True)

    # Panel B: MCL Agilent microarray log2 ratio contrast (main + LN/tonsil sensitivity)
    contrasts = [
        ("mcl_vs_all_normal_controls", "MCL (n=24) vs All Ctrl (n=13)", "#2A9D8F", -0.22),
        ("mcl_vs_normal_lymph_node", "MCL (n=24) vs LN Ctrl (n=7)", "#E9C46A", 0.0),
        ("mcl_vs_reactive_tonsil", "MCL (n=24) vs Tonsil Ctrl (n=6)", "#E76F51", 0.22),
    ]
    for fam, lbl, col, offset in contrasts:
        sub_m = mcl_ebayes_df[mcl_ebayes_df["testing_family"] == fam].set_index("gene_symbol").reindex(targets)
        if sub_m.empty or sub_m["log2_fold_change"].isna().all():
            raise ValueError(f"Missing MCL contrast rows for testing_family={fam!r} in mcl_ebayes_df.")
        means = sub_m["log2_fold_change"].to_numpy(dtype=float)
        lo = means - sub_m["ci_95_lower"].to_numpy(dtype=float)
        hi = sub_m["ci_95_upper"].to_numpy(dtype=float) - means
        ax_b.errorbar(
            x + offset,
            means,
            yerr=[np.maximum(0.0, lo), np.maximum(0.0, hi)],
            fmt="o",
            color=col,
            ecolor=col,
            elinewidth=1.4,
            capsize=4,
            markersize=7,
            label=lbl,
        )
    ax_b.axhline(0.0, color="#444444", linestyle="--", linewidth=1.0)
    ax_b.set_xticks(x)
    ax_b.set_xticklabels([target_disp[g] for g in targets])
    ax_b.set_ylabel("Agilent log2 Ratio Difference (Smyth eBayes, 95% CI)")
    ax_b.set_title("Panel B: MCL (GSE32018, Bulk Microarray)\n[Control-Stratified log2 Ratio Contrasts]", fontsize=10.5, fontweight="bold")
    ax_b.grid(axis="y", linestyle="--", alpha=0.4)
    ax_b.set_axisbelow(True)
    ax_b.legend(loc="best", fontsize=7.6, frameon=True)

    # Panel C: R/R B-ALL paired pseudobulk DESeq2 (n=7 paired patients)
    sub_ball = ball_deseq2_df.set_index("gene_symbol").reindex(targets)
    b_lfc = sub_ball["log2_fold_change"].to_numpy(dtype=float)
    b_lo = b_lfc - sub_ball["ci_95_lower"].to_numpy(dtype=float)
    b_hi = sub_ball["ci_95_upper"].to_numpy(dtype=float) - b_lfc
    b_fdr = sub_ball["fdr_bh"].to_numpy(dtype=float)
    bar_cols = ["#C44E52" if v < 0 else "#4EA8DE" for v in b_lfc]
    ax_c.bar(x, b_lfc, width=0.52, color=bar_cols, edgecolor="black", linewidth=0.7, alpha=0.85, zorder=2)
    ax_c.errorbar(
        x,
        b_lfc,
        yerr=[np.maximum(0.0, b_lo), np.maximum(0.0, b_hi)],
        fmt="none",
        ecolor="#111111",
        elinewidth=1.4,
        capsize=4,
        zorder=3,
    )
    for idx, (val, fdr_v) in enumerate(zip(b_lfc, b_fdr)):
        y_pos = val + (b_hi[idx] + 0.08 if val >= 0 else -(b_lo[idx] + 0.14))
        ax_c.text(idx, y_pos, f"LFC={val:+.2f}\nFDR={fdr_v:.2f}", ha="center", va="center", fontsize=8.0, fontweight="bold")
    ax_c.axhline(0.0, color="#444444", linestyle="--", linewidth=1.0)
    ax_c.set_xticks(x)
    ax_c.set_xticklabels([target_disp[g] for g in targets])
    ax_c.set_ylim(-1.45, 1.45)
    ax_c.set_ylabel("Paired DESeq2 log2FC (Relapse vs. Diagnosis)")
    ax_c.set_title("Panel C: R/R B-ALL (GSE130116, Primary Paired PyDESeq2)\n[~patient_id + timepoint, n=7 Patients, 18,881 Cells]", fontsize=10.2, fontweight="bold")
    ax_c.grid(axis="y", linestyle="--", alpha=0.4)
    ax_c.set_axisbelow(True)

    fig.suptitle(
        "Disease-Stratified Multi-Platform Target Profiles (CD19, MS4A1 [CD20], CD22 Only)",
        fontsize=13,
        fontweight="bold",
        y=1.02,
    )
    fig.text(
        0.5,
        -0.04,
        "Caveat: RNA detection/expression does not prove surface protein density; cross-platform scales (scRNA, microarray log2 ratios) are strictly non-comparable.",
        ha="center",
        va="top",
        fontsize=8.3,
        style="italic",
        color="#555555",
    )
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {out_path}")
    return out_path


def generate_phase8_figures(
    *,
    processed_dir: Path | str = Path("data/processed"),
    tables_dir: Path | str = Path("results/tables"),
    output_dir: Path | str = Path("results/figures"),
) -> dict[str, Path]:
    """Regenerate the complete Phase 8 validated 3-target figure suite from Phases 1-7 outputs."""
    p_dir = Path(processed_dir)
    t_dir = Path(tables_dir)
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    set_publication_style()

    # Figures 01-03: Reference Sequence QC (3 approved targets only)
    seq_df = pd.read_csv(p_dir / "genoqc_sequence_metrics.csv")
    validate_metrics_dataframe(seq_df)
    labels, mrna_df, cds_df = prepare_paired_data(seq_df)
    fig01 = plot_length_comparison(labels, mrna_df, cds_df, output_path=out_dir / "phase8_01_sequence_length_comparison.png")
    fig02 = plot_gc_comparison(labels, mrna_df, cds_df, output_path=out_dir / "phase8_02_gc_percentage_comparison.png")
    fig03 = plot_nucleotide_composition(seq_df, output_path=out_dir / "phase8_03_nucleotide_composition_qc.png")

    # Figure 04: Normal B-Cell Development (RNA & ADT strictly separated; sorting_fraction preserved)
    dev_df = pd.read_csv(t_dir / "phase6_bcell_development_rna_summary.csv")
    if (t_dir / "phase6_bcell_development_protein_summary.csv").exists():
        prot_df = pd.read_csv(t_dir / "phase6_bcell_development_protein_summary.csv")
        merge_cols = [
            c
            for c in [
                "source_dataset",
                "tissue_origin",
                "anatomical_compartment",
                "age_group",
                "sorting_fraction",
                "stage",
                "sampling_status",
                "gene_symbol",
            ]
            if c in dev_df.columns and c in prot_df.columns
        ]
        dev_df = dev_df.merge(
            prot_df[merge_cols + ["surface_protein_abundance", "surface_protein_source"]],
            on=merge_cols,
            how="left",
        )
    fig04 = plot_bcell_development_atlas(
        dev_df,
        output_path=out_dir / "phase8_04_bcell_development_atlas.png",
        title="Normal B-Cell Development Expression & Measured ADT (Fetal BM vs. Pediatric/Adult Tonsil)",
    )

    # Figure 05: Multi-platform disease profiles (LBCL, MCL, R/R B-ALL separated)
    lbcl_det_df = pd.read_csv(t_dir / "phase5_rna_detection_summary.csv")
    mcl_ebayes_df = pd.read_csv(t_dir / "phase4_mcl_microarray_ebayes.csv")
    ball_deseq2_df = pd.read_csv(t_dir / "phase4_rr_ball_paired_pseudobulk_stats.csv")
    fig05 = plot_phase8_disease_profiles(
        lbcl_det_df=lbcl_det_df,
        mcl_ebayes_df=mcl_ebayes_df,
        ball_deseq2_df=ball_deseq2_df,
        output_path=out_dir / "phase8_05_disease_target_profiles.png",
    )

    # Figure 07: Single-cell RNA co-detection (primary threshold 0.0)
    coexp_df = pd.read_csv(t_dir / "phase5_coexpression_summary.csv")
    coexp_primary = coexp_df[coexp_df["detection_threshold"] == 0.0].copy()
    fig07 = plot_target_coexpression(
        coexp_primary,
        output_path=out_dir / "phase8_07_target_coexpression_combinations.png",
        title="Single-Cell RNA Co-Detection Across CD19, MS4A1 (CD20), CD22 (Raw Counts > 0)",
    )

    # Figure 08: Transcript Integrity & R/R B-ALL Treatment Shifts
    tx_df = pd.read_csv(t_dir / "phase7_transcript_integrity_qc.csv").rename(
        columns={"cds_length_bp": "sequence_length_bp", "transcript_accession": "transcript_id"}
    )
    tx_df["evidence_classification"] = "canonical_reference"
    tx_df["frameshift_detected"] = False
    tx_df["premature_stop_codon_detected"] = False
    tx_df["delta_aa"] = 0
    sh_df = pd.read_csv(t_dir / "phase4_antigen_escape_treatment_shifts.csv")
    fig08 = plot_antigen_escape_profiles(
        transcript_qc_df=tx_df,
        treatment_shifts_df=sh_df,
        output_path=out_dir / "phase8_08_transcript_integrity_and_relapse_shifts.png",
        title="Target Transcript MANE Select Integrity & R/R B-ALL Relapse Shifts (CD19, MS4A1, CD22)",
    )

    # Figure 09: Normal Tissue Safety (GTEx v10 RNA & HPA v26.0 IHC separated)
    safety_df = pd.read_csv(t_dir / "phase6_safety_normal_tissue_profile.csv")
    fig09 = plot_safety_and_tme_context(
        safety_df=safety_df,
        output_path=out_dir / "phase8_09_normal_tissue_safety.png",
        title="Normal Tissue Off-Tumor Profile: GTEx v10 RNA vs. Live HPA v26.0 IHC (CD19, MS4A1, CD22)",
    )

    return {
        "phase8_01": fig01,
        "phase8_02": fig02,
        "phase8_03": fig03,
        "phase8_04": fig04,
        "phase8_05": fig05,
        "phase8_07": fig07,
        "phase8_08": fig08,
        "phase8_09": fig09,
    }


def generate_stage4_complementary_figures(
    *,
    tables_dir: Path | str = Path("results/tables"),
    output_dir: Path | str = Path("results/figures"),
) -> dict[str, Path]:
    """Render Stage 4 complementary cohort figures and isolated conditional secondary-target layer."""
    t_dir = Path(tables_dir)
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    set_publication_style()

    df_153 = pd.read_csv(t_dir / "stage4_gse153358_ball_rna_adt_summary.csv")
    df_303 = pd.read_csv(t_dir / "stage4_gse303064_mcl_primary_targets_summary.csv")
    df_roi = pd.read_csv(t_dir / "stage4_roider2020_dlbcl_rln_summary.csv")
    df_153697 = pd.read_csv(t_dir / "stage4_gse153697_post_cart_case_summary.csv")
    df_sec = pd.read_csv(t_dir / "stage4_secondary_targets_eligible_summary.csv")

    targets = ["CD19", "MS4A1", "CD22"]
    disp = {"CD19": "CD19", "MS4A1": "MS4A1 (CD20)", "CD22": "CD22"}
    x = np.arange(len(targets))

    # --- Figure Stage4_01: Complementary Primary-Target Cohorts (2x2; RNA vs ADT kept strictly separate) ---
    fig, ((ax_a, ax_b), (ax_c, ax_d)) = plt.subplots(2, 2, figsize=(15.0, 10.6))
    plt.subplots_adjust(hspace=0.38, wspace=0.25)

    # Panel A: GSE153358 B-cell RNA detection (counts > 0) across Diagnosis / Relapse
    b153 = df_153[df_153["published_celltype"] == "B"].copy()
    w = 0.34
    for idx_tp, (tp, col, lbl, offset) in enumerate(
        [("diagnosis", "#2B5C8F", "Diagnosis (n=4 donors)", -w / 2), ("relapse", "#C44E52", "Relapse (n=4 donors)", w / 2)]
    ):
        vals = [
            float(b153[(b153["timepoint"] == tp) & (b153["gene_symbol"] == g)]["rna_detection_fraction"].mean()) * 100.0
            for g in targets
        ]
        bars = ax_a.bar(x + offset, vals, w, color=col, edgecolor="black", linewidth=0.7, label=lbl)
        ax_a.bar_label(bars, fmt="%.1f%%", padding=2, fontsize=8.0, fontweight="bold")
    ax_a.set_xticks(x)
    ax_a.set_xticklabels([disp[g] for g in targets])
    ax_a.set_ylim(0, 118)
    ax_a.set_ylabel("Donor Mean RNA Detection (% B cells)")
    ax_a.set_title("Panel A: GSE153358 B-ALL CITE-seq RNA Detection\n[Non-Independent GSE134759; 1:5 Sort]", fontsize=10.2, fontweight="bold")
    ax_a.grid(axis="y", linestyle="--", alpha=0.4)
    ax_a.legend(loc="upper left", fontsize=8.0, frameon=True)

    # Panel B: GSE153358 B-cell Measured Surface Protein (Normalized ADT ONLY)
    adt_max = 0.0
    for tp, col, lbl, offset in [
        ("diagnosis", "#2A9D8F", "Diagnosis ADT (n=4)", -w / 2),
        ("relapse", "#E76F51", "Relapse ADT (n=4)", w / 2),
    ]:
        vals = [
            float(b153[(b153["timepoint"] == tp) & (b153["gene_symbol"] == g)]["adt_normalized_mean"].mean())
            for g in targets
        ]
        adt_max = max(adt_max, max(vals) if vals else 0.0)
        bars = ax_b.bar(x + offset, vals, w, color=col, edgecolor="black", linewidth=0.7, label=lbl)
        ax_b.bar_label(bars, fmt="%.2f", padding=2, fontsize=8.0, fontweight="bold")
    ax_b.set_xticks(x)
    ax_b.set_xticklabels([disp[g] for g in targets])
    ax_b.set_ylim(0, max(2.75, adt_max * 1.34))
    ax_b.set_ylabel("Donor Mean Normalized ADT Signal (norm ADT)")
    ax_b.set_title("Panel B: GSE153358 Paired Surface CITE-seq ADT\n[Measured Protein Only; Never Pooled with RNA]", fontsize=10.2, fontweight="bold")
    ax_b.grid(axis="y", linestyle="--", alpha=0.4)
    ax_b.legend(loc="upper right", fontsize=8.0, frameon=True)

    # Panel C: GSE303064 MCL whole-sample scRNA-seq (Primary n=8 patients vs Relapse n=7 patients; unsorted)
    pat303 = df_303.groupby(["patient_id", "timepoint", "gene_symbol"], as_index=False)["rna_detection_fraction"].mean()
    for tp, col, lbl, offset in [
        ("primary", "#3D5A80", "Primary MCL (n=8 patients)", -w / 2),
        ("relapse", "#E07A5F", "Relapse MCL (n=7 patients)", w / 2),
    ]:
        vals = [
            float(pat303[(pat303["timepoint"] == tp) & (pat303["gene_symbol"] == g)]["rna_detection_fraction"].mean()) * 100.0
            for g in targets
        ]
        bars = ax_c.bar(x + offset, vals, w, color=col, edgecolor="black", linewidth=0.7, label=lbl)
        ax_c.bar_label(bars, fmt="%.1f%%", padding=2, fontsize=8.0, fontweight="bold")
    ax_c.set_xticks(x)
    ax_c.set_xticklabels([disp[g] for g in targets])
    ax_c.set_ylim(0, 118)
    ax_c.set_ylabel("Patient Mean RNA Detection (% All Sample Cells)")
    ax_c.set_title(
        "Panel C: GSE303064 MCL Whole-Sample scRNA (11 Patients / 20 Samples)\n[Unsorted; Equal-Weight Mean of Sample Fractions per Patient, Then Patient Mean]",
        fontsize=9.3,
        fontweight="bold",
    )
    ax_c.grid(axis="y", linestyle="--", alpha=0.4)
    ax_c.legend(loc="upper right", fontsize=8.0, frameon=True)

    # Panel D: ROIDER_2020 Unsorted Nodal DLBCL vs rLN + GSE153697 n=1 Post-CAR-T Annotation
    dlbcl_m = df_roi[(df_roi["condition"] == "DLBCL") & (df_roi["published_population"] == "MalignantB")]
    rln_h = df_roi[(df_roi["condition"] == "reactive_lymph_node") & (df_roi["published_population"] == "HealthyB")]
    v_dlbcl = [float(dlbcl_m[dlbcl_m["gene_symbol"] == g]["rna_detection_fraction"].mean()) * 100.0 for g in targets]
    v_rln = [float(rln_h[rln_h["gene_symbol"] == g]["rna_detection_fraction"].mean()) * 100.0 for g in targets]
    b1 = ax_d.bar(x - w / 2, v_dlbcl, w, color="#6A4C93", edgecolor="black", linewidth=0.7, label="ROIDER MalignantB (DLBCL1-3, n=3)")
    b2 = ax_d.bar(x + w / 2, v_rln, w, color="#8AC926", edgecolor="black", linewidth=0.7, label="ROIDER HealthyB (rLN1-3, n=3)")
    ax_d.bar_label(b1, fmt="%.1f%%", padding=2, fontsize=8.0, fontweight="bold")
    ax_d.bar_label(b2, fmt="%.1f%%", padding=2, fontsize=8.0, fontweight="bold")
    ax_d.set_xticks(x)
    ax_d.set_xticklabels([disp[g] for g in targets])
    ax_d.set_ylim(0, 122)
    ax_d.set_ylabel("Donor Mean RNA Detection (% B cells)")
    ax_d.set_title("Panel D: ROIDER_2020 Unsorted Nodal DLBCL vs. rLN\n[Cross-Check vs. GSE182434 FACS Sorting Bias]", fontsize=10.2, fontweight="bold")
    ax_d.grid(axis="y", linestyle="--", alpha=0.4)
    ax_d.legend(loc="upper left", fontsize=7.8, frameon=True)

    pt1_cd19_t2neg = float(
        df_153697[(df_153697["hash_id"] == "T2-CD19neg") & (df_153697["gene_symbol"] == "CD19")]["rna_detection_fraction"].iloc[0]
    ) * 100.0
    fig.suptitle(
        "Stage 4 Complementary Primary-Target Cohorts (Platforms & Modalities Strictly Separated)",
        fontsize=13,
        fontweight="bold",
        y=0.98,
    )
    fig.text(
        0.5,
        0.01,
        f"Note: Descriptive complementary evidence. Separate n=1 post-CAR-T B-ALL case study (GSE153697 T2-CD19neg CD19 RNA={pt1_cd19_t2neg:.1f}%) excluded from population inference.\n"
        f"GSE303064 Panel C uses equal-weight sample-fraction mean per patient, then patient mean (cell-pooled patient means: Primary 25.4/50.1/27.4%, Relapse 38.5/58.7/32.0%).",
        ha="center",
        va="bottom",
        fontsize=8.3,
        style="italic",
        color="#555555",
    )
    s4_fig1_png = out_dir / "stage4_01_complementary_primary_cohorts.png"
    plt.savefig(s4_fig1_png, dpi=300, bbox_inches="tight")
    plt.close(fig)

    # --- Figure Stage4_02: Conditional Secondary Expression Layer (Gated by Stage 3 Eligibility) ---
    fig2, (sax_a, sax_b, sax_c) = plt.subplots(1, 3, figsize=(16.0, 5.6))
    plt.subplots_adjust(wspace=0.28)

    # Panel A: LBCL eligible secondary targets (TNFRSF13C, CD79B, ROR1, CD37)
    lbcl_genes = ["TNFRSF13C", "CD79B", "ROR1", "CD37"]
    lx = np.arange(len(lbcl_genes))
    s_lbcl = df_sec[df_sec["disease"] == "LBCL"]
    v182 = [float(s_lbcl[(s_lbcl["dataset_accession"] == "GSE182434") & (s_lbcl["gene_symbol"] == g)]["metric_value"].iloc[0]) * 100.0 for g in lbcl_genes]
    vroi = [float(s_lbcl[(s_lbcl["dataset_accession"] == "ROIDER_2020_HEIDATA") & (s_lbcl["gene_symbol"] == g)]["metric_value"].iloc[0]) * 100.0 for g in lbcl_genes]
    sb1 = sax_a.bar(lx - w / 2, v182, w, color="#2B5C8F", edgecolor="black", linewidth=0.7, label="GSE182434 MalignantB (sorted, n=4)")
    sb2 = sax_a.bar(lx + w / 2, vroi, w, color="#6A4C93", edgecolor="black", linewidth=0.7, label="ROIDER MalignantB (unsorted, n=3)")
    sax_a.bar_label(sb1, fmt="%.1f%%", padding=2, fontsize=7.6, fontweight="bold")
    sax_a.bar_label(sb2, fmt="%.1f%%", padding=2, fontsize=7.6, fontweight="bold")
    sax_a.set_xticks(lx)
    sax_a.set_xticklabels(lbcl_genes)
    sax_a.set_ylim(0, 122)
    sax_a.set_ylabel("Donor Mean RNA Detection (%)")
    sax_a.set_title("LBCL Eligible Secondary Targets\n(TNFRSF13C, CD79B, ROR1, CD37)", fontsize=10.2, fontweight="bold")
    sax_a.grid(axis="y", linestyle="--", alpha=0.4)
    sax_a.legend(loc="upper left", fontsize=7.6, frameon=True)

    # Panel B: MCL eligible secondary targets (TNFRSF13C, CD79B, ROR1; CD37 PENDING_VERIFICATION excluded)
    mcl_genes = ["TNFRSF13C", "CD79B", "ROR1"]
    mx = np.arange(len(mcl_genes))
    s_mcl_sc = df_sec[(df_sec["disease"] == "MCL") & (df_sec["dataset_accession"] == "GSE303064")]
    s_mcl_bk = df_sec[(df_sec["disease"] == "MCL") & (df_sec["dataset_accession"] == "GSE32018")]
    vmcl_sc = [float(s_mcl_sc[s_mcl_sc["gene_symbol"] == g]["metric_value"].iloc[0]) * 100.0 for g in mcl_genes]
    vmcl_bk = [float(s_mcl_bk[s_mcl_bk["gene_symbol"] == g]["metric_value"].iloc[0]) for g in mcl_genes]
    smb = sax_b.bar(mx, vmcl_sc, 0.5, color="#3D5A80", edgecolor="black", linewidth=0.7, label="GSE303064 scRNA (%, n=11 patients)")
    sax_b.bar_label(smb, fmt="%.1f%%", padding=2, fontsize=8.0, fontweight="bold")
    for idx_g, (g_val, bk_diff) in enumerate(zip(vmcl_sc, vmcl_bk)):
        sax_b.text(idx_g, g_val + 10.5, f"GSE32018\nlog2Δ={bk_diff:+.2f}", ha="center", va="bottom", fontsize=7.4, color="#8B1E3F", fontweight="bold")
    sax_b.set_xticks(mx)
    sax_b.set_xticklabels(mcl_genes)
    sax_b.set_ylim(0, 122)
    sax_b.set_ylabel("GSE303064 scRNA Detection (% raw > 0)")
    sax_b.set_title("MCL Eligible Secondary Targets\n(CD37 Excluded: Pending Verification)", fontsize=10.2, fontweight="bold")
    sax_b.grid(axis="y", linestyle="--", alpha=0.4)
    sax_b.legend(loc="upper right", fontsize=7.4, frameon=True)

    # Panel C: R/R B-ALL eligible secondary target (TNFRSF13C ONLY)
    s_ball = df_sec[df_sec["disease"] == "R/R B-ALL"]
    v130 = float(s_ball[(s_ball["dataset_accession"] == "GSE130116") & (s_ball["gene_symbol"] == "TNFRSF13C")]["metric_value"].iloc[0]) * 100.0
    v132 = float(s_ball[(s_ball["dataset_accession"] == "GSE132509") & (s_ball["gene_symbol"] == "TNFRSF13C")]["metric_value"].iloc[0]) * 100.0
    bx = np.arange(2)
    sbb = sax_c.bar(bx, [v130, v132], 0.48, color=["#2A9D8F", "#E9C46A"], edgecolor="black", linewidth=0.7)
    sax_c.bar_label(sbb, fmt="%.1f%%", padding=2, fontsize=8.5, fontweight="bold")
    sax_c.set_xticks(bx)
    sax_c.set_xticklabels(["GSE130116\n(R/R B-ALL, n=7)", "GSE132509\n(Dx B-ALL, n=6)"])
    sax_c.set_ylim(0, 65)
    sax_c.set_ylabel("TNFRSF13C Donor Mean RNA (%)")
    sax_c.set_title("R/R B-ALL Eligible Secondary Target\n(TNFRSF13C Only; CD79B/ROR1/CD37 Excluded)", fontsize=10.2, fontweight="bold")
    sax_c.grid(axis="y", linestyle="--", alpha=0.4)

    fig2.suptitle(
        "Conditional Secondary Expression Layer (Gated by Stage 3 Clinical & Expression Eligibility)",
        fontsize=12.8,
        fontweight="bold",
        y=1.02,
    )
    fig2.text(
        0.5,
        -0.05,
        "Strict Separation: Conditional candidates are NOT primary targets (CD19, MS4A1, CD22); ineligible pairs (MCL CD37; B-ALL CD79B/ROR1/CD37) withheld.",
        ha="center",
        va="top",
        fontsize=8.3,
        style="italic",
        color="#555555",
    )
    s4_fig2_png = out_dir / "stage4_02_secondary_targets_eligible_layer.png"
    plt.savefig(s4_fig2_png, dpi=300, bbox_inches="tight")
    plt.close(fig2)
    print(f"[OK] Stage 4 complementary figures generated: {s4_fig1_png}, {s4_fig2_png}")
    return {"stage4_01": s4_fig1_png, "stage4_02": s4_fig2_png}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate CARTAtlas sequence QC plots (strictly 3-target panel: CD19, MS4A1/CD20, CD22)."
    )
    parser.add_argument(
        "--metrics-csv",
        default=None,
        help="Optional sequence metrics CSV path (defaults to primary 3-target metrics).",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None):
    args = parse_args(argv)
    if args.metrics_csv:
        metrics_path = Path(args.metrics_csv)
    else:
        metrics_path = PROCESSED_METRICS_PATH

    if not metrics_path.exists():
        raise FileNotFoundError(f"Metrics file not found: {metrics_path}")

    df = pd.read_csv(metrics_path)
    validate_metrics_dataframe(df)

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    set_publication_style()

    labels, mrna_df, cds_df = prepare_paired_data(df)

    print(f"=== Generating CARTAtlas Scientific Figures (300 DPI) from {metrics_path} ===")
    plot_length_comparison(labels, mrna_df, cds_df)
    plot_gc_comparison(labels, mrna_df, cds_df)
    plot_nucleotide_composition(df)
    print("=== All figures saved successfully! ===")


if __name__ == "__main__":
    main()
