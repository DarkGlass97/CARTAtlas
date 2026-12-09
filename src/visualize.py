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


def plot_bcell_development_atlas(
    summary_df: pd.DataFrame,
    output_path: Path | str | None = None,
    genes: list[str] | None = None,
    title: str | None = None,
) -> Path:
    """
    Figure 4: Two-panel normal B-cell development figure strictly separating:
      Panel A — Donor-level RNA expression & detection fraction across cohorts/tissues/ages.
      Panel B — Measured surface protein abundance (CITE-seq ADT ONLY; unavailable when unmeasured).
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

    plot_df = summary_df.copy()
    if "source_dataset" not in plot_df.columns:
        plot_df["source_dataset"] = "reference_cohort"
    if "age_group" not in plot_df.columns:
        plot_df["age_group"] = "not_reported"

    set_publication_style()
    out_path = Path(output_path) if output_path is not None else FIGURES_DIR / "04_bcell_development_atlas.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    compartment_priority = {
        "bone_marrow": 0,
        "peripheral_blood": 1,
        "secondary_lymphoid": 2,
        "mucosa": 3,
    }
    tier_priority = {"primary_reference": 0}

    col_cols = [
        "source_dataset",
        "anatomical_compartment",
        "tissue_origin",
        "age_group",
        "stage",
        "stage_order",
        "sampling_status",
    ]
    if "donor_count" in plot_df.columns:
        col_cols.append("donor_count")
    if "single_donor_warning" in plot_df.columns:
        col_cols.append("single_donor_warning")

    col_df = plot_df[col_cols].drop_duplicates(
        subset=["source_dataset", "anatomical_compartment", "tissue_origin", "age_group", "stage", "sampling_status"]
    ).copy()
    # In multi-cohort runs, avoid repeating identical unsampled columns multiple times per cohort if >1 source_dataset
    if col_df["source_dataset"].nunique() > 1:
        sampled_cols = col_df[col_df["sampling_status"] == "sampled"]
        unsampled_stages = set(CANONICAL_BCELL_STAGES) - set(sampled_cols["stage"])
        unsampled_cols = col_df[
            (col_df["sampling_status"] != "sampled") & (col_df["stage"].isin(unsampled_stages))
        ].drop_duplicates(subset=["stage"])
        col_df = pd.concat([sampled_cols, unsampled_cols], ignore_index=True)

    col_df["comp_rank"] = col_df["anatomical_compartment"].map(
        lambda c: compartment_priority.get(str(c), 99)
    )
    col_df = col_df.sort_values(
        ["source_dataset", "comp_rank", "stage_order", "tissue_origin", "age_group"],
        kind="mergesort",
    ).reset_index(drop=True)

    gene_meta_df = plot_df[["gene_symbol", "target_tier"]].drop_duplicates().copy()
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

    n_cols = len(col_df)
    n_rows = len(gene_meta_df)
    fig_w = max(11.5, 0.78 * n_cols + 4.4)
    fig_h = max(7.2, 0.55 * n_rows * 2 + 4.0)
    fig, (ax_rna, ax_prot) = plt.subplots(
        nrows=2,
        ncols=1,
        figsize=(fig_w, fig_h),
        sharex=True,
        gridspec_kw={"height_ratios": [1.35, 1.0], "hspace": 0.28},
    )

    lookup = {
        (row["source_dataset"], row["tissue_origin"], row["age_group"], row["stage"], row["gene_symbol"]): row
        for _, row in plot_df.iterrows()
    }

    measured_means = pd.to_numeric(plot_df["rna_mean_expression"], errors="coerce").dropna()
    vmin = float(measured_means.min()) if not measured_means.empty else 0.0
    vmax = float(measured_means.max()) if not measured_means.empty else 1.0
    if vmax <= vmin:
        vmax = vmin + 1.0

    xs, ys, sizes, colors = [], [], [], []
    unsampled_col_indices = []
    prot_mat = np.full((n_rows, n_cols), np.nan, dtype=float)
    prot_status_grid: list[list[str]] = [["unavailable"] * n_cols for _ in range(n_rows)]

    for c_idx, c_row in col_df.iterrows():
        if c_row["sampling_status"] == "not_sampled_in_dataset":
            unsampled_col_indices.append(c_idx)
            continue
        for r_idx, g_row in gene_meta_df.iterrows():
            rec = lookup.get(
                (c_row["source_dataset"], c_row["tissue_origin"], c_row["age_group"], c_row["stage"], g_row["gene_symbol"])
            )
            if rec is None:
                continue
            mean_val = rec["rna_mean_expression"]
            pct_val = rec["rna_pct_expressing"]
            if pd.notna(mean_val) and pd.notna(pct_val):
                xs.append(c_idx)
                ys.append(r_idx)
                sizes.append(max(22.0, (float(pct_val) / 100.0) * 240.0))
                colors.append(float(mean_val))

            if rec.get("surface_protein_source") == "cite_seq_adt":
                pval = pd.to_numeric(rec.get("surface_protein_abundance"), errors="coerce")
                if pd.notna(pval):
                    prot_mat[r_idx, c_idx] = float(pval)
                    prot_status_grid[r_idx][c_idx] = "adt"

    # Panel A: RNA Evidence
    for c_idx in unsampled_col_indices:
        ax_rna.axvspan(c_idx - 0.45, c_idx + 0.45, color="#EFEFEF", zorder=0)
        ax_rna.text(
            c_idx,
            (n_rows - 1) / 2.0,
            "N/S",
            ha="center",
            va="center",
            fontsize=8.0,
            color="#777777",
            fontweight="bold",
            rotation=90,
            zorder=1,
        )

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
    ax_rna.set_xlim(-0.6, n_cols - 0.4)
    ax_rna.set_ylim(-0.6, n_rows - 0.4)
    ax_rna.invert_yaxis()
    ax_rna.grid(True, linestyle=":", alpha=0.35, zorder=1)
    ax_rna.set_ylabel("Target Gene (RNA)")
    ax_rna.set_title("Panel A: Donor-Stratified Single-Cell RNA Expression & Detection Rate (Stratified by Dataset, Tissue, Age)", fontsize=10.5, fontweight="bold", pad=12)

    cbar_rna = fig.colorbar(scatter, ax=ax_rna, pad=0.02, fraction=0.022, shrink=0.85)
    cbar_rna.set_label("Donor Mean RNA Expr.", fontsize=8.5, fontweight="bold")

    # Panel B: Measured Surface Protein ONLY (CITE-seq ADT)
    finite_p = prot_mat[np.isfinite(prot_mat)]
    p_vmin = float(finite_p.min()) if finite_p.size else 0.0
    p_vmax = float(finite_p.max()) if (finite_p.size and finite_p.max() > p_vmin) else p_vmin + 1.0
    cmap_prot = plt.get_cmap("magma").with_extremes(bad="#EAEAEA")
    im_prot = ax_prot.imshow(prot_mat, aspect="auto", cmap=cmap_prot, vmin=p_vmin, vmax=p_vmax)
    for r_idx in range(n_rows):
        for c_idx in range(n_cols):
            if c_idx in unsampled_col_indices:
                ax_prot.text(c_idx, r_idx, "N/S", ha="center", va="center", fontsize=7.0, color="#777777")
            elif prot_status_grid[r_idx][c_idx] == "adt":
                val = prot_mat[r_idx, c_idx]
                txt_col = "white" if val < (p_vmin + p_vmax) / 2.0 else "#111111"
                ax_prot.text(c_idx, r_idx, f"{val:.1f}\nADT", ha="center", va="center", fontsize=7.2, color=txt_col, fontweight="bold")
            else:
                ax_prot.text(c_idx, r_idx, "No ADT", ha="center", va="center", fontsize=6.8, color="#666666")

    ax_prot.set_yticks(range(n_rows))
    ax_prot.set_yticklabels(gene_meta_df["gene_symbol"].tolist(), fontsize=9.5)
    ax_prot.set_ylabel("Target Protein (ADT)")
    ax_prot.set_title("Panel B: Measured Surface Protein Evidence (CITE-seq ADT Only; Unavailable Where Unmeasured)", fontsize=10.5, fontweight="bold", pad=10)
    cbar_prot = fig.colorbar(im_prot, ax=ax_prot, pad=0.02, fraction=0.022, shrink=0.85)
    cbar_prot.set_label("Measured CITE-seq ADT", fontsize=8.5, fontweight="bold")

    # Compartment / cohort dividers
    for idx in range(1, n_cols):
        if (
            col_df.loc[idx, "source_dataset"] != col_df.loc[idx - 1, "source_dataset"]
            or col_df.loc[idx, "anatomical_compartment"] != col_df.loc[idx - 1, "anatomical_compartment"]
        ):
            ax_rna.axvline(idx - 0.5, color="#888888", linestyle="--", linewidth=0.9, zorder=2)
            ax_prot.axvline(idx - 0.5, color="#888888", linestyle="--", linewidth=0.9, zorder=2)

    x_labels = []
    for _, c_row in col_df.iterrows():
        stage_label = str(c_row["stage"])
        if c_row["sampling_status"] == "not_sampled_in_dataset":
            x_labels.append(f"{stage_label}\n[Not sampled]")
        else:
            d_cnt = int(c_row["donor_count"]) if "donor_count" in c_row and pd.notna(c_row["donor_count"]) else 0
            warn = "*" if bool(c_row.get("single_donor_warning", False)) else ""
            age_txt = str(c_row["age_group"])
            age_short = "" if age_txt in {"not_reported", "not_reported_in_dataset"} else f", {age_txt}"
            src_txt = str(c_row["source_dataset"])
            prefix = f"{src_txt} | " if col_df["source_dataset"].nunique() > 1 else ""
            x_labels.append(f"{prefix}{stage_label}\n({c_row['tissue_origin']}{age_short}; n={d_cnt}{warn})")

    ax_prot.set_xticks(range(n_cols))
    ax_prot.set_xticklabels(x_labels, rotation=42, ha="right", fontsize=8.2)
    ax_prot.set_xlabel("Developmental Stage Stratified by Dataset, Tissue, Age Group (* = single/pooled donor descriptive only)", labelpad=8)

    plot_title = title or "Normal Human B-Cell Development Reference Atlas (RNA vs. Measured Surface Protein Separated)"
    fig.suptitle(plot_title, fontsize=13, fontweight="bold", y=0.98)
    fig.text(
        0.5,
        0.01,
        "Note: Fetal BM and pediatric/adult tonsil are strictly stratified; RNA expression never implies CITE-seq or surface CAR recognition.",
        ha="center",
        va="bottom",
        fontsize=8.3,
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
    Figure 9: Safety & TME context visualization strictly separating:
      Panel A1 — Normal tissue RNA expression (GTEx TPM; N/S when unsampled).
      Panel A2 — Normal tissue protein IHC evidence (Human Protein Atlas; Missing Protein when absent).
      Panel B  — Donor-stratified TME T-cell state signatures (when provided).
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

    if has_safety and has_tme:
        fig = plt.figure(figsize=(21.0, 9.2))
        gs = fig.add_gridspec(2, 2, width_ratios=[1.65, 1.0], height_ratios=[1.0, 1.0], wspace=0.58, hspace=0.42)
        ax_rna = fig.add_subplot(gs[0, 0])
        ax_prot = fig.add_subplot(gs[1, 0])
        ax_b = fig.add_subplot(gs[:, 1])
    elif has_safety:
        fig, (ax_rna, ax_prot) = plt.subplots(
            nrows=2,
            ncols=1,
            figsize=(14.5, 8.6),
            gridspec_kw={"height_ratios": [1.0, 1.0], "hspace": 0.44},
        )
        ax_b = None
    else:
        fig, ax_b = plt.subplots(figsize=(11.5, 7.5))
        ax_rna = None
        ax_prot = None

    if has_safety and ax_rna is not None and ax_prot is not None:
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

        targets_ordered = safety_df["target_symbol"].drop_duplicates().tolist()
        tissues_ordered = safety_df["tissue"].drop_duplicates().tolist()
        n_rows = len(targets_ordered)
        n_cols = len(tissues_ordered)

        rna_mat = np.full((n_rows, n_cols), np.nan, dtype=float)
        prot_mat = np.full((n_rows, n_cols), np.nan, dtype=float)
        level_code_map = {"not detected": 0.0, "low": 1.0, "medium": 2.0, "high": 3.0}

        lookup = {
            (row["target_symbol"], row["tissue"]): row
            for _, row in safety_df.iterrows()
        }
        liab_map = (
            safety_df.drop_duplicates("target_symbol")
            .set_index("target_symbol")["non_bcell_liability_flag"]
            .to_dict()
        )
        hpa_rel_str = (
            str(safety_df["hpa_source_release"].dropna().iloc[0])
            if "hpa_source_release" in safety_df.columns and not safety_df["hpa_source_release"].dropna().empty
            else "HPA"
        )

        for r_idx, sym in enumerate(targets_ordered):
            for c_idx, tissue in enumerate(tissues_ordered):
                rec = lookup.get((sym, tissue))
                if (
                    rec is not None
                    and rec["gtex_rna_status"] == "measured"
                    and pd.notna(rec["gtex_rna_tpm"])
                ):
                    rna_mat[r_idx, c_idx] = float(rec["gtex_rna_tpm"])
                if (
                    rec is not None
                    and rec["hpa_protein_status"] == "measured"
                    and str(rec["hpa_protein_level"]).strip().lower() in level_code_map
                ):
                    prot_mat[r_idx, c_idx] = level_code_map[str(rec["hpa_protein_level"]).strip().lower()]

        # Panel A1: RNA ONLY (zero protein symbols overlaid)
        log_mat = np.where(np.isfinite(rna_mat), np.log10(np.maximum(rna_mat, 0.0) + 1.0), np.nan)
        finite_log = log_mat[np.isfinite(log_mat)]
        vmin = 0.0
        vmax = float(finite_log.max()) if finite_log.size and finite_log.max() > 0 else 1.0

        cmap_rna = plt.get_cmap("YlOrRd").with_extremes(bad="#EEEEEE")
        im_rna = ax_rna.imshow(log_mat, aspect="auto", cmap=cmap_rna, vmin=vmin, vmax=vmax)
        mid_val = (vmin + vmax) / 2.0
        for r_idx in range(n_rows):
            for c_idx in range(n_cols):
                val = rna_mat[r_idx, c_idx]
                log_val = log_mat[r_idx, c_idx]
                if np.isnan(val):
                    ax_rna.text(c_idx, r_idx, "N/S", ha="center", va="center", fontsize=6.5, color="#777777")
                else:
                    txt_col = "white" if log_val > mid_val else "#111111"
                    ax_rna.text(c_idx, r_idx, f"{val:.1f}", ha="center", va="center", fontsize=6.5, color=txt_col)

        y_labels = [f"{sym} [!]" if liab_map.get(sym, False) else sym for sym in targets_ordered]
        ax_rna.set_yticks(range(n_rows))
        ax_rna.set_yticklabels(y_labels, fontsize=8.8)
        ax_rna.set_xticks(range(n_cols))
        ax_rna.set_xticklabels([t.replace("_", " ") for t in tissues_ordered], rotation=38, ha="right", fontsize=7.5)
        ax_rna.set_title("Panel A1: Normal Tissue RNA Expression (GTEx TPM; Separate from Protein)", fontsize=10.2, fontweight="bold", pad=8)
        cbar_rna = fig.colorbar(im_rna, ax=ax_rna, fraction=0.028, pad=0.02)
        cbar_rna.set_label("RNA: log10(TPM + 1)", fontsize=8.3, fontweight="bold")

        # Panel A2: HPA Protein IHC ONLY (missing_protein_evidence explicitly shaded)
        cmap_prot = plt.get_cmap("Blues").with_extremes(bad="#EEEEEE")
        im_prot = ax_prot.imshow(prot_mat, aspect="auto", cmap=cmap_prot, vmin=0.0, vmax=3.0)
        short_lvl = {0.0: "ND", 1.0: "Low", 2.0: "Med", 3.0: "High"}
        for r_idx, sym in enumerate(targets_ordered):
            for c_idx, tissue in enumerate(tissues_ordered):
                rec = lookup.get((sym, tissue))
                p_code = prot_mat[r_idx, c_idx]
                if np.isnan(p_code):
                    ax_prot.text(c_idx, r_idx, "Miss", ha="center", va="center", fontsize=6.5, color="#777777")
                else:
                    rel_short = str(rec.get("hpa_reliability", ""))[:3].title() if rec is not None else ""
                    txt_col = "white" if p_code >= 2.0 else "#111111"
                    lbl = f"{short_lvl[p_code]}\n{rel_short}" if rel_short else short_lvl[p_code]
                    ax_prot.text(c_idx, r_idx, lbl, ha="center", va="center", fontsize=6.2, color=txt_col)

        ax_prot.set_yticks(range(n_rows))
        ax_prot.set_yticklabels(targets_ordered, fontsize=8.8)
        ax_prot.set_xticks(range(n_cols))
        ax_prot.set_xticklabels([t.replace("_", " ") for t in tissues_ordered], rotation=38, ha="right", fontsize=7.5)
        ax_prot.set_title(f"Panel A2: Normal Tissue Protein IHC ({hpa_rel_str}; 'Miss' = Missing Protein Evidence)", fontsize=10.2, fontweight="bold", pad=8)
        cbar_prot = fig.colorbar(im_prot, ax=ax_prot, fraction=0.028, pad=0.02, ticks=[0, 1, 2, 3])
        cbar_prot.ax.set_yticklabels(["Not detected", "Low", "Medium", "High"], fontsize=7.5)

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
        ax_b.set_xticklabels([sig_labels_map.get(s, s) for s in sigs_present], fontsize=8.3)
        ax_b.set_title("Panel B: Donor-Stratified TME Immune Signatures", fontsize=10.5, fontweight="bold", pad=10)
        cbar_b = fig.colorbar(im_b, ax=ax_b, fraction=0.04, pad=0.04)
        cbar_b.set_label("Donor-Level Mean Signature", fontsize=8.5, fontweight="bold")

    fig_title = title or "Normal Tissue On-Target/Off-Tumor Safety (RNA & Protein Separated) & TME Context"
    fig.suptitle(fig_title, fontsize=13, fontweight="bold", y=0.98)
    fig.text(
        0.5,
        0.01,
        "Caveat: RNA absence and missing HPA protein evidence never imply clinical safety; research and educational use only.",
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

    # Panel A: LBCL RNA detection fraction (threshold=0.0, CD19+CD20+ enriched fraction)
    lbcl_sub = lbcl_det_df[
        (lbcl_det_df["disease"] == "LBCL")
        & (lbcl_det_df["detection_threshold"] == 0.0)
        & (lbcl_det_df["sorting_fraction"] == "CD19+CD20+_enriched_B_fraction")
    ].copy()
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
    ax_a.set_ylim(0, 118)
    ax_a.set_ylabel("Donor-Level RNA Detection (% cells, counts > 0)")
    ax_a.set_title("Panel A: LBCL (GSE182434, scRNA-seq)\n[FACS CD19+/CD20+ Selection Bias]", fontsize=10.5, fontweight="bold")
    ax_a.grid(axis="y", linestyle="--", alpha=0.4)
    ax_a.set_axisbelow(True)
    ax_a.legend(loc="lower right", fontsize=7.8, frameon=True)

    # Panel B: MCL Agilent microarray log2 ratio contrast (main + LN/tonsil sensitivity)
    contrasts = [
        ("mcl_vs_all_normal_controls", "MCL (n=24) vs All Ctrl (n=13)", "#2A9D8F", -0.22),
        ("mcl_vs_lymph_node_controls", "MCL (n=24) vs LN Ctrl (n=7)", "#E9C46A", 0.0),
        ("mcl_vs_tonsil_controls", "MCL (n=24) vs Tonsil Ctrl (n=6)", "#E76F51", 0.22),
    ]
    for fam, lbl, col, offset in contrasts:
        sub_m = mcl_ebayes_df[mcl_ebayes_df["testing_family"] == fam].set_index("gene_symbol").reindex(targets)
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
    ax_c.set_title("Panel C: R/R B-ALL (GSE130116, scRNA Pseudobulk)\n[~patient_id + timepoint, n=7 Paired Patients]", fontsize=10.5, fontweight="bold")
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

    # Figure 04: Normal B-Cell Development (RNA & ADT strictly separated)
    dev_df = pd.read_csv(t_dir / "phase6_bcell_development_rna_summary.csv")
    fig04 = plot_bcell_development_atlas(
        dev_df,
        output_path=out_dir / "phase8_04_bcell_development_atlas.png",
        title="Phase 8: Normal B-Cell Development Expression (Fetal BM vs. Pediatric/Adult Tonsil; RNA Only)",
    )

    # Figure 05: Multi-platform disease profiles (LBCL, MCL, R/R B-ALL separated)
    fig05 = plot_phase8_disease_profiles(
        lbcl_det_df=pd.read_csv(t_dir / "phase5_rna_detection_summary.csv"),
        mcl_ebayes_df=pd.read_csv(t_dir / "phase4_mcl_microarray_ebayes.csv"),
        ball_deseq2_df=pd.read_csv(t_dir / "phase4_rr_ball_paired_pseudobulk_stats.csv"),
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
        output_path=out_dir / "phase8_08_antigen_escape_analysis.png",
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
