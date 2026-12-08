"""Publication-grade 300 DPI Matplotlib visualizers for CARTAtlas sequence QC (01_-03_) and Phases 2-7 (04_-09_)."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


PROCESSED_METRICS_PATH = Path("data/processed/genoqc_sequence_metrics.csv")
ALL_SURFACE_METRICS_PATH = Path("data/processed/genoqc_all_surface_sequence_metrics.csv")
FIGURES_DIR = Path("results/figures")
EXPECTED_ANTIGENS = ["CD19", "CD20", "CD22"]
PRIMARY_SURFACE_ANTIGENS = ["CD19", "CD20", "CD22"]
ALTERNATIVE_SURFACE_ANTIGENS = ["CD79B", "CD37", "BAFF-R", "CD72", "ROR1", "CD40", "CD38", "CD24"]
ALL_SURFACE_ANTIGENS = PRIMARY_SURFACE_ANTIGENS + ALTERNATIVE_SURFACE_ANTIGENS

_ANTIGEN_SYMBOL_LABELS = {
    "CD20": "CD20\n(MS4A1)",
    "BAFF-R": "BAFF-R\n(TNFRSF13C)",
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


def plot_length_comparison(labels: list[str], mrna_df: pd.DataFrame, cds_df: pd.DataFrame):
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

    output_path = FIGURES_DIR / "01_sequence_length_comparison.png"
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {output_path}")


def plot_gc_comparison(labels: list[str], mrna_df: pd.DataFrame, cds_df: pd.DataFrame):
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

    output_path = FIGURES_DIR / "02_gc_percentage_comparison.png"
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {output_path}")


def plot_nucleotide_composition(df: pd.DataFrame):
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

    output_path = FIGURES_DIR / "03_nucleotide_composition_qc.png"
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {output_path}")


def plot_bcell_development_atlas(
    summary_df: pd.DataFrame,
    output_path: Path | str | None = None,
    genes: list[str] | None = None,
    title: str | None = None,
) -> Path:
    """
    Figure 4: Publication-grade branched B-cell development dotplot showing donor-level
    mean RNA expression (color) and percentage of expressing cells (dot size), stratified
    by anatomical compartment and target tier.
    """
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

    set_publication_style()
    out_path = Path(output_path) if output_path is not None else FIGURES_DIR / "04_bcell_development_atlas.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    compartment_priority = {
        "bone_marrow": 0,
        "peripheral_blood": 1,
        "peripheral_blood_and_spleen": 1,
        "peripheral_blood_and_secondary_lymphoid": 1,
        "secondary_lymphoid": 2,
        "secondary_lymphoid_organ": 2,
        "mucosa": 3,
        "bone_marrow_and_mucosa": 3,
    }
    tier_priority = {
        "primary_reference": 0,
        "alternative_surface_candidate": 1,
        "canonical_developmental_marker": 2,
        "custom_marker": 3,
    }
    tier_labels = {
        "primary_reference": "Primary Reference",
        "alternative_surface_candidate": "Alt. Surface Candidates",
        "canonical_developmental_marker": "Canonical Dev. Markers",
        "custom_marker": "Custom Markers",
    }

    # Build ordered column definitions: (anatomical_compartment, tissue_origin, stage, stage_order, sampling_status)
    col_df = (
        summary_df[
            ["anatomical_compartment", "tissue_origin", "stage", "stage_order", "sampling_status"]
        ]
        .drop_duplicates()
        .copy()
    )
    col_df["comp_rank"] = col_df["anatomical_compartment"].map(
        lambda c: compartment_priority.get(str(c), 99)
    )
    col_df = col_df.sort_values(
        ["comp_rank", "anatomical_compartment", "stage_order", "tissue_origin"],
        kind="mergesort",
    ).reset_index(drop=True)

    # Build ordered gene rows grouped by target tier
    gene_meta_df = summary_df[["gene_symbol", "target_tier"]].drop_duplicates().copy()
    if genes is not None:
        gene_rank = {g: i for i, g in enumerate(genes)}
        gene_meta_df = gene_meta_df[gene_meta_df["gene_symbol"].isin(gene_rank)].copy()
        gene_meta_df["gene_rank"] = gene_meta_df["gene_symbol"].map(gene_rank)
        gene_meta_df["tier_rank"] = gene_meta_df["target_tier"].map(
            lambda t: tier_priority.get(str(t), 99)
        )
        gene_meta_df = gene_meta_df.sort_values(
            ["tier_rank", "gene_rank"], kind="mergesort"
        ).reset_index(drop=True)
    else:
        gene_meta_df["tier_rank"] = gene_meta_df["target_tier"].map(
            lambda t: tier_priority.get(str(t), 99)
        )
        gene_meta_df = gene_meta_df.sort_values(
            ["tier_rank", "gene_symbol"], kind="mergesort"
        ).reset_index(drop=True)

    if gene_meta_df.empty:
        raise ValueError("Cannot plot B-cell development atlas: no matching genes to display.")

    n_cols = len(col_df)
    n_rows = len(gene_meta_df)
    fig_w = max(10.5, 0.72 * n_cols + 4.2)
    fig_h = max(6.0, 0.36 * n_rows + 2.8)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    # Map lookup from (tissue_origin, stage, gene_symbol) -> row
    lookup = {
        (row["tissue_origin"], row["stage"], row["gene_symbol"]): row
        for _, row in summary_df.iterrows()
    }

    measured_means = pd.to_numeric(summary_df["rna_mean_expression"], errors="coerce").dropna()
    vmin = float(measured_means.min()) if not measured_means.empty else 0.0
    vmax = float(measured_means.max()) if not measured_means.empty else 1.0
    if vmax <= vmin:
        vmax = vmin + 1.0

    xs, ys, sizes, colors = [], [], [], []
    unsampled_col_indices = []
    for c_idx, c_row in col_df.iterrows():
        if c_row["sampling_status"] == "not_sampled_in_dataset":
            unsampled_col_indices.append(c_idx)
            continue
        for r_idx, g_row in gene_meta_df.iterrows():
            rec = lookup.get((c_row["tissue_origin"], c_row["stage"], g_row["gene_symbol"]))
            if rec is None:
                continue
            mean_val = rec["rna_mean_expression"]
            pct_val = rec["rna_pct_expressing"]
            if pd.isna(mean_val) or pd.isna(pct_val):
                continue
            xs.append(c_idx)
            ys.append(r_idx)
            sizes.append(max(18.0, (float(pct_val) / 100.0) * 240.0))
            colors.append(float(mean_val))

    for c_idx in unsampled_col_indices:
        ax.axvspan(c_idx - 0.45, c_idx + 0.45, color="#EFEFEF", zorder=0)
        ax.text(
            c_idx,
            (n_rows - 1) / 2.0,
            "N/S",
            ha="center",
            va="center",
            fontsize=8.5,
            color="#777777",
            fontweight="bold",
            rotation=90,
            zorder=1,
        )

    scatter = ax.scatter(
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

    # X-axis labels & compartment group headers
    multi_tissue_stages = col_df.groupby("stage")["tissue_origin"].nunique()
    x_labels = []
    for _, c_row in col_df.iterrows():
        stage_label = str(c_row["stage"])
        if c_row["sampling_status"] == "not_sampled_in_dataset":
            x_labels.append(f"{stage_label}\n[Not sampled]")
        elif multi_tissue_stages.get(stage_label, 1) > 1:
            x_labels.append(f"{stage_label}\n({c_row['tissue_origin']})")
        else:
            x_labels.append(stage_label)

    ax.set_xticks(range(n_cols))
    ax.set_xticklabels(x_labels, rotation=40, ha="right", fontsize=9)
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels(gene_meta_df["gene_symbol"].tolist(), fontsize=9.5)
    ax.set_xlim(-0.6, n_cols - 0.4)
    ax.set_ylim(-0.6, n_rows - 0.4)
    ax.invert_yaxis()
    ax.grid(True, linestyle=":", alpha=0.35, zorder=1)

    # Compartment dividers and top labels
    comp_spans = []
    start_idx = 0
    comps = col_df["anatomical_compartment"].tolist()
    for idx in range(1, len(comps) + 1):
        if idx == len(comps) or comps[idx] != comps[start_idx]:
            comp_spans.append((comps[start_idx], start_idx, idx - 1))
            if idx < len(comps):
                ax.axvline(idx - 0.5, color="#888888", linestyle="--", linewidth=0.9, zorder=2)
            start_idx = idx

    comp_label_map = {
        "bone_marrow": "Bone Marrow",
        "peripheral_blood": "Peripheral\nBlood",
        "peripheral_blood_and_spleen": "PB &\nSpleen",
        "peripheral_blood_and_secondary_lymphoid": "PB & Sec.\nLymphoid",
        "secondary_lymphoid": "Secondary\nLymphoid",
        "secondary_lymphoid_organ": "Secondary\nLymphoid",
        "mucosa": "Mucosa",
        "bone_marrow_and_mucosa": "BM &\nMucosa",
    }
    for comp_name, s_idx, e_idx in comp_spans:
        mid = (s_idx + e_idx) / 2.0
        comp_label = comp_label_map.get(
            str(comp_name), str(comp_name).replace("_", " ").title()
        )
        ax.text(
            mid,
            -0.78,
            comp_label,
            ha="center",
            va="bottom",
            fontsize=8.6,
            fontweight="bold",
            color="#2B5C8F",
        )

    # Target tier dividers and right-side annotations
    tiers = gene_meta_df["target_tier"].tolist()
    t_start = 0
    for idx in range(1, len(tiers) + 1):
        if idx == len(tiers) or tiers[idx] != tiers[t_start]:
            mid_y = (t_start + idx - 1) / 2.0
            ax.text(
                n_cols - 0.25,
                mid_y,
                tier_labels.get(tiers[t_start], tiers[t_start]),
                ha="left",
                va="center",
                fontsize=8.5,
                fontweight="bold",
                color="#444444",
            )
            if idx < len(tiers):
                ax.axhline(idx - 0.5, color="#888888", linestyle="-", linewidth=0.8, zorder=2)
            t_start = idx

    cbar = fig.colorbar(
        scatter,
        ax=ax,
        pad=0.22,
        fraction=0.025,
        shrink=0.68,
        anchor=(0.0, 0.08),
    )
    cbar.set_label("Donor-Level Mean RNA Expression", fontsize=9.5, fontweight="bold")

    # Dot size legend for % expressing placed cleanly above colorbar, right of tier labels
    legend_pcts = [25, 50, 75, 100]
    legend_handles = [
        ax.scatter(
            [],
            [],
            s=max(18.0, (pct / 100.0) * 240.0),
            color="#4EA8DE",
            edgecolors="#222222",
            linewidths=0.6,
            label=f"{pct}%",
        )
        for pct in legend_pcts
    ]
    ax.legend(
        handles=legend_handles,
        title="% Expressing",
        loc="upper left",
        bbox_to_anchor=(1.22, 1.0),
        frameon=True,
        fontsize=8.5,
        title_fontsize=9,
    )

    plot_title = title or "Normal Human B-Cell Development Reference Atlas (Donor-Level RNA Expression)"
    ax.set_title(plot_title, pad=40)
    ax.set_xlabel("Developmental Stage (Grouped by Anatomical Compartment)", labelpad=8)
    ax.set_ylabel("Target / Marker Gene")

    fig.subplots_adjust(bottom=0.22, top=0.88)
    fig.text(
        0.5,
        0.015,
        "Note: Donor-level RNA summary only; RNA expression does not prove surface protein density or CAR recognition.",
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
    co-expression combinations (A+B+ / All+, single-positive / partial-positive,
    and A-B- / All- escape reservoir) across disease/treatment/subtype strata.
    """
    required_cols = {
        "disease",
        "stratum_label",
        "combination_label",
        "combo_size",
        "all_positive_pct_mean",
        "target_a_only_pct_mean",
        "target_b_only_pct_mean",
        "all_negative_pct_mean",
        "union_coverage_pct_mean",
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
    if "expr_threshold" in plot_df.columns:
        sort_cols.insert(2, "expr_threshold")
    plot_df = plot_df.sort_values(sort_cols, kind="mergesort").reset_index(drop=True)

    y_labels = []
    for _, row in plot_df.iterrows():
        thresh_suffix = (
            f" [>{row['expr_threshold']:.1f}]"
            if "expr_threshold" in plot_df.columns and plot_df["expr_threshold"].nunique() > 1
            else ""
        )
        y_labels.append(
            f"{row['disease']} | {_format_stratum_display(row['stratum_label'])}\n{row['combination_label']}{thresh_suffix} (n={int(row['donor_count'])})"
        )

    all_pos = pd.to_numeric(plot_df["all_positive_pct_mean"], errors="coerce").fillna(0.0).to_numpy()
    a_only = np.where(
        plot_df["combo_size"] == 2,
        pd.to_numeric(plot_df["target_a_only_pct_mean"], errors="coerce").fillna(0.0),
        0.0,
    )
    b_only = np.where(
        plot_df["combo_size"] == 2,
        pd.to_numeric(plot_df["target_b_only_pct_mean"], errors="coerce").fillna(0.0),
        0.0,
    )
    if "partial_multi_positive_pct_mean" in plot_df.columns:
        partial_vals = pd.to_numeric(
            plot_df["partial_multi_positive_pct_mean"], errors="coerce"
        ).fillna(0.0)
    else:
        partial_vals = pd.Series(0.0, index=plot_df.index)
    partial_multi = np.where(plot_df["combo_size"] >= 3, partial_vals, 0.0)
    all_neg = pd.to_numeric(plot_df["all_negative_pct_mean"], errors="coerce").fillna(0.0).to_numpy()
    union_cov = pd.to_numeric(plot_df["union_coverage_pct_mean"], errors="coerce").fillna(0.0).to_numpy()

    y = np.arange(len(plot_df))
    fig_h = max(5.5, 0.56 * len(plot_df) + 2.4)
    fig, ax = plt.subplots(figsize=(11.5, fig_h))

    bar_h = 0.68
    ax.barh(y, all_pos, height=bar_h, color="#2B5C8F", edgecolor="white", label="A+B+ / All+")
    left_1 = all_pos
    ax.barh(y, a_only, left=left_1, height=bar_h, color="#4EA8DE", edgecolor="white", label="A+B- (Target A only)")
    left_2 = left_1 + a_only
    ax.barh(y, b_only, left=left_2, height=bar_h, color="#2A9D8F", edgecolor="white", label="A-B+ (Target B only)")
    left_3 = left_2 + b_only
    if (partial_multi > 0).any():
        ax.barh(
            y,
            partial_multi,
            left=left_3,
            height=bar_h,
            color="#E9C46A",
            edgecolor="white",
            label="Partial+ (3+ targets)",
        )
    left_4 = left_3 + partial_multi
    ax.barh(
        y,
        all_neg,
        left=left_4,
        height=bar_h,
        color="#D95F59",
        edgecolor="white",
        label="A-B- / All- (Escape Reservoir)",
    )

    for idx, u_pct in enumerate(union_cov):
        ax.text(
            101.2,
            idx,
            f"Union: {u_pct:.1f}%",
            va="center",
            ha="left",
            fontsize=8.5,
            fontweight="bold",
            color="#222222",
        )

    ax.set_yticks(y)
    ax.set_yticklabels(y_labels, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 117)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("Donor-Level Mean Single-Cell Fraction (%)")
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)
    fig.subplots_adjust(bottom=0.25, top=0.88)
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.45, -0.10),
        ncol=3,
        frameon=True,
        fontsize=8.5,
    )

    plot_title = title or "Single-Cell Target Co-Expression & Escape Reservoir Breakdown (Donor-Aware)"
    ax.set_title(plot_title, pad=22)
    pending_dis = [d for d in ("LBCL", "MCL", "R/R B-ALL") if d not in set(plot_df["disease"])]
    if pending_dis:
        ax.text(
            0.5,
            1.01,
            f"Cohort Pending Download (Phase 5 Pilot Step 3): {', '.join(pending_dis)}",
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=9.2,
            color="#555555",
        )
    ax.text(
        0.45,
        -0.27,
        "Caveat: Single-cell RNA co-expression does not prove surface protein co-expression or dual-target CAR superiority.",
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
    Figure 8: Two-panel antigen escape & transcript integrity figure.
    Panel A: Canonical vs. alternative transcript CDS length, ORF integrity, and evidence classification.
    Panel B: Donor-stratified pre_treatment vs. relapse expression across surface targets and
             B-cell identity regulators (PAX5, EBF1, TCF3, IKZF1).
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
            "predicted_structural_or_orf_impact": "#E9C46A",
            "transcript_isoform_observed_unverified": "#8D99AE",
        }
        class_labels = {
            "canonical_reference": "Canonical Reference",
            "experimentally_demonstrated_escape": "Exp. Demonstrated Escape",
            "predicted_structural_or_orf_impact": "Predicted ORF/Structural Impact",
            "transcript_isoform_observed_unverified": "Observed Isoform (Unverified)",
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
        ax_b.set_yticks(y)
        ax_b.set_yticklabels(y_labels, fontsize=8.5)
        ax_b.invert_yaxis()
        ax_b.set_xlabel("Donor-Level Mean RNA Expression")
        ax_b.set_title("Panel B: Pre-Treatment vs. Relapse Expression Shifts", fontsize=11, fontweight="bold")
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


def plot_safety_and_tme_context(
    safety_df: pd.DataFrame | None = None,
    tme_summary_df: pd.DataFrame | None = None,
    output_path: Path | str | None = None,
    title: str | None = None,
) -> Path:
    """
    Figure 9: Two-panel safety & TME context visualization.
    Panel A: Normal tissue & non-B-cell immune-lineage expression heatmap across targets
             (explicitly masking unsampled tissues and missing protein data).
    Panel B: Donor-stratified TME T-cell state signatures across disease/treatment strata.
    """
    has_safety = safety_df is not None and not safety_df.empty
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

    if not has_safety and not has_tme:
        raise ValueError(
            "Cannot plot safety and TME context: both safety_df and tme_summary_df are empty."
        )

    set_publication_style()
    out_path = (
        Path(output_path)
        if output_path is not None
        else FIGURES_DIR / "09_safety_and_tme_context.png"
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)

    n_panels = int(has_safety) + int(has_tme)
    fig_w = 20.5 if n_panels == 2 else 11.5
    fig_h = 8.2
    fig, axes = plt.subplots(
        nrows=1,
        ncols=n_panels,
        figsize=(fig_w, fig_h),
        gridspec_kw={"width_ratios": [1.65, 1.0], "wspace": 0.72} if n_panels == 2 else None,
        squeeze=False,
    )
    ax_idx = 0

    if has_safety:
        req_safety = {
            "target_symbol",
            "tissue",
            "gtex_rna_status",
            "gtex_rna_tpm",
            "hpa_protein_status",
            "non_bcell_liability_flag",
        }
        missing_s = sorted(req_safety - set(safety_df.columns))
        if missing_s:
            raise ValueError(f"safety_df missing required columns: {missing_s}.")

        ax_a = axes[0, ax_idx]
        ax_idx += 1

        targets_ordered = safety_df["target_symbol"].drop_duplicates().tolist()
        tissues_ordered = safety_df["tissue"].drop_duplicates().tolist()
        n_rows = len(targets_ordered)
        n_cols = len(tissues_ordered)

        mat = np.full((n_rows, n_cols), np.nan, dtype=float)
        lookup = {
            (row["target_symbol"], row["tissue"]): row
            for _, row in safety_df.iterrows()
        }
        liab_map = (
            safety_df.drop_duplicates("target_symbol")
            .set_index("target_symbol")["non_bcell_liability_flag"]
            .to_dict()
        )

        for r_idx, sym in enumerate(targets_ordered):
            for c_idx, tissue in enumerate(tissues_ordered):
                rec = lookup.get((sym, tissue))
                if (
                    rec is not None
                    and rec["gtex_rna_status"] == "measured"
                    and pd.notna(rec["gtex_rna_tpm"])
                ):
                    mat[r_idx, c_idx] = float(rec["gtex_rna_tpm"])

        log_mat = np.where(np.isfinite(mat), np.log10(np.maximum(mat, 0.0) + 1.0), np.nan)
        finite_log = log_mat[np.isfinite(log_mat)]
        vmin = 0.0
        vmax = float(finite_log.max()) if finite_log.size and finite_log.max() > 0 else 1.0

        cmap = plt.get_cmap("YlOrRd").with_extremes(bad="#EEEEEE")
        im_a = ax_a.imshow(log_mat, aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax)

        mid_val = (vmin + vmax) / 2.0
        for r_idx, sym in enumerate(targets_ordered):
            for c_idx, tissue in enumerate(tissues_ordered):
                rec = lookup.get((sym, tissue))
                prot_missing = (
                    rec is None or rec["hpa_protein_status"] == "missing_protein_evidence"
                )
                prot_tag = "P?" if prot_missing else "P+"
                val = mat[r_idx, c_idx]
                log_val = log_mat[r_idx, c_idx]
                if np.isnan(val):
                    ax_a.text(
                        c_idx,
                        r_idx,
                        f"N/S\n{prot_tag}",
                        ha="center",
                        va="center",
                        fontsize=6.5,
                        color="#777777",
                    )
                else:
                    txt_col = "white" if log_val > mid_val else "#111111"
                    ax_a.text(
                        c_idx,
                        r_idx,
                        f"{val:.1f}\n{prot_tag}",
                        ha="center",
                        va="center",
                        fontsize=6.5,
                        color=txt_col,
                    )

        y_labels = [
            f"{sym} [!]" if liab_map.get(sym, False) else sym
            for sym in targets_ordered
        ]
        ax_a.set_yticks(range(n_rows))
        ax_a.set_yticklabels(y_labels, fontsize=8.5)
        ax_a.set_xticks(range(n_cols))
        ax_a.set_xticklabels(
            [t.replace("_", " ") for t in tissues_ordered],
            rotation=40,
            ha="right",
            fontsize=7.8,
        )
        ax_a.set_title(
            "Panel A: Normal Tissue RNA & Protein Availability ([!] non-B liability; P+/P?: HPA protein)",
            fontsize=10.2,
            fontweight="bold",
            pad=10,
        )
        cbar_a = fig.colorbar(im_a, ax=ax_a, fraction=0.035, pad=0.03)
        cbar_a.set_label("Normal Tissue RNA: log10(TPM / nTPM / nCPM + 1)", fontsize=8.5, fontweight="bold")

    if has_tme:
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

        ax_b = axes[0, ax_idx]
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

        cmap_b = plt.get_cmap("YlGnBu").with_extremes(bad="#EEEEEE")
        im_b = ax_b.imshow(mat_b, aspect="auto", cmap=cmap_b, vmin=vmin_b, vmax=vmax_b)

        mid_b = (vmin_b + vmax_b) / 2.0
        for r_idx in range(len(strata_df)):
            for c_idx in range(len(sigs_present)):
                val = mat_b[r_idx, c_idx]
                if np.isnan(val):
                    ax_b.text(c_idx, r_idx, "N/M", ha="center", va="center", fontsize=8, color="#777777")
                else:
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
        ax_b.set_xticklabels(
            [sig_labels_map.get(s, s) for s in sigs_present],
            fontsize=8.3,
        )
        ax_b.set_title(
            "Panel B: Donor-Stratified TME Immune Signatures",
            fontsize=10.5,
            fontweight="bold",
            pad=10,
        )
        cbar_b = fig.colorbar(im_b, ax=ax_b, fraction=0.04, pad=0.04)
        cbar_b.set_label("Donor-Level Mean Signature", fontsize=8.5, fontweight="bold")

    fig_title = title or "Normal Tissue On-Target/Off-Tumor Safety & TME Immune Context"
    fig.suptitle(fig_title, fontsize=13, fontweight="bold", y=0.96)
    fig.subplots_adjust(bottom=0.25, top=0.86)
    fig.text(
        0.5,
        0.015,
        "Caveat: Low/absent RNA does not prove protein absence or clinical safety; research and educational use only (not for clinical decision support).",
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


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate CARTAtlas sequence QC plots (primary 3-target or all_surface 11-target panel)."
    )
    parser.add_argument(
        "--metrics-csv",
        default=None,
        help="Optional sequence metrics CSV path (defaults to all-surface metrics if present, else primary 3-target metrics).",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None):
    args = parse_args(argv)
    if args.metrics_csv:
        metrics_path = Path(args.metrics_csv)
    elif ALL_SURFACE_METRICS_PATH.exists():
        metrics_path = ALL_SURFACE_METRICS_PATH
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
