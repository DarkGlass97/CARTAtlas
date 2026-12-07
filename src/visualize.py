from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


PROCESSED_METRICS_PATH = Path("data/processed/genoqc_sequence_metrics.csv")
FIGURES_DIR = Path("results/figures")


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


def prepare_paired_data(df: pd.DataFrame) -> tuple[list[str], pd.DataFrame, pd.DataFrame]:
    """Align mRNA and CDS records in a fixed target order (CD19, CD20/MS4A1, CD22)."""
    target_order = ["CD19", "CD20", "CD22"]
    labels = ["CD19\n(CD19)", "CD20\n(MS4A1)", "CD22\n(CD22)"]

    mrna_df = (
        df[df["sequence_type"] == "mRNA"]
        .set_index("target_antigen")
        .reindex(target_order)
    )
    cds_df = (
        df[df["sequence_type"] == "CDS"]
        .set_index("target_antigen")
        .reindex(target_order)
    )
    return labels, mrna_df, cds_df


def plot_length_comparison(labels: list[str], mrna_df: pd.DataFrame, cds_df: pd.DataFrame):
    """Figure 1: Grouped bar chart comparing mRNA and CDS sequence lengths across targets."""
    x = np.arange(len(labels))
    width = 0.36

    fig, ax = plt.subplots(figsize=(9, 5.5))
    rects1 = ax.bar(
        x - width / 2,
        mrna_df["sequence_length_bp"],
        width,
        label="mRNA (Full Transcript)",
        color="#2B5C8F",
        edgecolor="black",
        linewidth=0.7,
    )
    rects2 = ax.bar(
        x + width / 2,
        cds_df["sequence_length_bp"],
        width,
        label="CDS (Coding Sequence)",
        color="#4EA8DE",
        edgecolor="black",
        linewidth=0.7,
    )

    ax.set_title("Sequence Length Comparison: Human CAR-T Targets (mRNA vs. CDS)", pad=14)
    ax.set_ylabel("Sequence Length (bp)")
    ax.set_xlabel("Target Antigen (Official Gene Symbol)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, max(mrna_df["sequence_length_bp"]) * 1.18)
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)
    ax.legend(frameon=True)

    ax.bar_label(rects1, padding=4, fontsize=9.5, fontweight="bold")
    ax.bar_label(rects2, padding=4, fontsize=9.5, fontweight="bold")

    output_path = FIGURES_DIR / "01_sequence_length_comparison.png"
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {output_path}")


def plot_gc_comparison(labels: list[str], mrna_df: pd.DataFrame, cds_df: pd.DataFrame):
    """Figure 2: Grouped bar chart comparing mRNA and CDS GC percentages across targets."""
    x = np.arange(len(labels))
    width = 0.36

    fig, ax = plt.subplots(figsize=(9, 5.5))
    rects1 = ax.bar(
        x - width / 2,
        mrna_df["GC_percentage"],
        width,
        label="mRNA GC%",
        color="#2A9D8F",
        edgecolor="black",
        linewidth=0.7,
    )
    rects2 = ax.bar(
        x + width / 2,
        cds_df["GC_percentage"],
        width,
        label="CDS GC%",
        color="#E9C46A",
        edgecolor="black",
        linewidth=0.7,
    )

    # 50% GC reference line
    ax.axhline(50.0, color="#6C757D", linestyle=":", linewidth=1.2, label="50% GC Reference")

    ax.set_title("GC Content (%) Comparison Across Human CAR-T Targets", pad=14)
    ax.set_ylabel("GC Percentage (%)")
    ax.set_xlabel("Target Antigen (Official Gene Symbol)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 75)
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)
    ax.legend(frameon=True)

    ax.bar_label(rects1, fmt="%.2f%%", padding=4, fontsize=9.5, fontweight="bold")
    ax.bar_label(rects2, fmt="%.2f%%", padding=4, fontsize=9.5, fontweight="bold")

    output_path = FIGURES_DIR / "02_gc_percentage_comparison.png"
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {output_path}")


def plot_nucleotide_composition(df: pd.DataFrame):
    """Figure 3: Stacked bar chart showing A, T, G, C, and N percentage composition for all sequences."""
    # Establish fixed display order
    order_map = {"CD19": 0, "CD20": 1, "CD22": 2}
    type_map = {"mRNA": 0, "CDS": 1}
    df_sorted = df.copy()
    df_sorted["t_order"] = df_sorted["target_antigen"].map(order_map)
    df_sorted["s_order"] = df_sorted["sequence_type"].map(type_map)
    df_sorted = df_sorted.sort_values(["t_order", "s_order"])

    x_labels = [
        f"{row['target_antigen']} ({row['gene_symbol']})\n[{row['sequence_type']}]"
        for _, row in df_sorted.iterrows()
    ]

    total = df_sorted["sequence_length_bp"]
    a_pct = df_sorted["A_count"] / total * 100
    t_pct = df_sorted["T_count"] / total * 100
    g_pct = df_sorted["G_count"] / total * 100
    c_pct = df_sorted["C_count"] / total * 100
    n_pct = df_sorted["N_percentage"]

    fig, ax = plt.subplots(figsize=(10.5, 5.8))
    x = np.arange(len(x_labels))
    width = 0.55

    ax.bar(x, a_pct, width, label="A (%)", color="#4C72B0", edgecolor="white")
    ax.bar(x, t_pct, width, bottom=a_pct, label="T (%)", color="#DD8452", edgecolor="white")
    ax.bar(x, g_pct, width, bottom=a_pct + t_pct, label="G (%)", color="#55A868", edgecolor="white")
    ax.bar(x, c_pct, width, bottom=a_pct + t_pct + g_pct, label="C (%)", color="#C44E52", edgecolor="white")
    ax.bar(x, n_pct, width, bottom=a_pct + t_pct + g_pct + c_pct, label="N / Ambiguous (%)", color="#333333")

    ax.set_title("Nucleotide Base Composition & Sequence Quality (Valid Bases vs. N%)", pad=14)
    ax.set_ylabel("Nucleotide Composition (%)")
    ax.set_xlabel("Target Sequence & Type")
    ax.set_xticks(x)
    ax.set_xticklabels(x_labels, fontsize=9.5)
    ax.set_ylim(0, 108)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=5, frameon=True)

    output_path = FIGURES_DIR / "03_nucleotide_composition_qc.png"
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] Figure generated: {output_path}")


def main():
    if not PROCESSED_METRICS_PATH.exists():
        raise FileNotFoundError(f"Metrics file not found: {PROCESSED_METRICS_PATH}")

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    set_publication_style()

    df = pd.read_csv(PROCESSED_METRICS_PATH)
    labels, mrna_df, cds_df = prepare_paired_data(df)

    print("=== Generating GenoQC Scientific Figures (300 DPI) ===")
    plot_length_comparison(labels, mrna_df, cds_df)
    plot_gc_comparison(labels, mrna_df, cds_df)
    plot_nucleotide_composition(df)
    print("=== All figures saved successfully! ===")


if __name__ == "__main__":
    main()
