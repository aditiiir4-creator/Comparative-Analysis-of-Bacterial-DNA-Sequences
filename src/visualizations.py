"""Publication-quality bioinformatics visualizations for 16S rRNA analysis."""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "mplconfig_16s_rrna"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import seaborn as sns
from Bio import Phylo

from src.config import FIGURES_DIR, TARGET_SPECIES, ensure_project_dirs
from src.msa_analysis import HYPERVARIABLE_REGIONS

sns.set_theme(style="whitegrid", context="notebook")

GRAM_PALETTE = {
    "Gram-negative": "#1f77b4",
    "Gram-positive": "#d62728",
}

SPECIES_GRAM_MAP = {t.short_name: t.gram_stain for t in TARGET_SPECIES}
SPECIES_CLEAN_ID_MAP = {t.short_name.replace(". ", "_"): t.gram_stain for t in TARGET_SPECIES}
SPECIES_DISPLAY_MAP = {t.short_name.replace(". ", "_"): t.short_name for t in TARGET_SPECIES}


def plot_nucleotide_composition_and_gc(comp_df: pd.DataFrame) -> Path:
    """Create a 2-panel chart showing A/T/G/C composition and GC% across all five bacteria."""
    ensure_project_dirs()
    ordered = comp_df.sort_values("gc_content_pct", ascending=False).reset_index(drop=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6), gridspec_kw={"width_ratios": [1.15, 1.0]})
    fig.suptitle(
        "16S rRNA Nucleotide Composition & GC Content Across Five Bacterial Species",
        fontsize=15,
        fontweight="bold",
        y=0.98,
    )

    # Panel A: Grouped bar chart of A, T, G, C (%)
    x = np.arange(len(ordered))
    width = 0.19
    bases = [("pct_A", "A (%)", "#4c72b0"), ("pct_T", "T (%)", "#dd8452"), ("pct_G", "G (%)", "#55a868"), ("pct_C", "C (%)", "#c44e52")]

    for idx, (col, label, color) in enumerate(bases):
        bars = ax1.bar(x + (idx - 1.5) * width, ordered[col], width=width, label=label, color=color, edgecolor="white", linewidth=0.6)
        for bar in bars:
            val = bar.get_height()
            ax1.text(
                bar.get_x() + bar.get_width() / 2,
                val + 0.35,
                f"{val:.1f}",
                ha="center",
                va="bottom",
                fontsize=7.5,
                rotation=90,
            )

    ax1.set_xticks(x)
    ax1.set_xticklabels(ordered["short_name"], fontsize=10, fontweight="bold")
    ax1.set_ylabel("Nucleotide Proportion (%)", fontsize=11)
    ax1.set_ylim(0, 42)
    ax1.set_title("A. Base Composition (A, T, G, C)", fontsize=12, fontweight="bold", pad=10)
    ax1.legend(frameon=True, ncol=4, loc="upper right", fontsize=9)
    ax1.grid(axis="x", visible=False)

    # Panel B: Horizontal bar chart of GC Content (%) colored by Gram stain
    y_pos = np.arange(len(ordered))
    colors = [GRAM_PALETTE[g] for g in ordered["gram_stain"]]
    bars2 = ax2.barh(y_pos, ordered["gc_content_pct"], color=colors, height=0.55, edgecolor="#222222", linewidth=0.6)
    ax2.invert_yaxis()

    for idx, bar in enumerate(bars2):
        gc_val = ordered.loc[idx, "gc_content_pct"]
        seq_len = ordered.loc[idx, "length_bp"]
        ax2.text(
            gc_val + 0.4,
            bar.get_y() + bar.get_height() / 2,
            f"{gc_val:.2f}%  ({seq_len:,} bp)",
            va="center",
            ha="left",
            fontsize=9.5,
            fontweight="bold",
        )

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([f"{row['short_name']}\n({row['accession']})" for _, row in ordered.iterrows()], fontsize=9.5)
    ax2.set_xlabel("GC Content (%)", fontsize=11)
    ax2.set_xlim(0, 68)
    ax2.axvline(50.0, color="#666666", linestyle="--", linewidth=1.0, alpha=0.8, label="50% GC reference")
    ax2.set_title("B. GC Content (%) & Sequence Length", fontsize=12, fontweight="bold", pad=10)
    ax2.grid(axis="y", visible=False)

    legend_handles = [
        mpatches.Patch(color=GRAM_PALETTE["Gram-negative"], label="Gram-negative (Pseudomonadota)"),
        mpatches.Patch(color=GRAM_PALETTE["Gram-positive"], label="Gram-positive (Bacillota)"),
    ]
    ax2.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.13),
        ncol=2,
        frameon=True,
        fontsize=8.8,
    )

    plt.tight_layout(rect=[0, 0.05, 1, 0.93])
    out_path = FIGURES_DIR / "fig1_nucleotide_composition_and_gc.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def plot_similarity_and_distance_heatmaps(
    msa_identity_df: pd.DataFrame,
    jc69_distance_df: pd.DataFrame,
) -> Path:
    """Plot side-by-side heatmaps of MSA pairwise identity (%) and Jukes-Cantor evolutionary distance."""
    ensure_project_dirs()
    id_df = msa_identity_df.copy()
    dist_df = jc69_distance_df.copy()
    id_df.index = [SPECIES_DISPLAY_MAP.get(i, i) for i in id_df.index]
    id_df.columns = [SPECIES_DISPLAY_MAP.get(c, c) for c in id_df.columns]
    dist_df.index = [SPECIES_DISPLAY_MAP.get(i, i) for i in dist_df.index]
    dist_df.columns = [SPECIES_DISPLAY_MAP.get(c, c) for c in dist_df.columns]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6.2))
    fig.suptitle(
        "Pairwise 16S rRNA Sequence Similarity & Evolutionary Distance Matrices",
        fontsize=15,
        fontweight="bold",
        y=0.98,
    )

    sns.heatmap(
        id_df,
        annot=True,
        fmt=".2f",
        cmap="YlGnBu",
        vmin=70,
        vmax=100,
        linewidths=0.8,
        linecolor="white",
        cbar_kws={"label": "Sequence Identity (%)"},
        ax=ax1,
        annot_kws={"fontsize": 10, "fontweight": "bold"},
    )
    ax1.set_title("A. MSA Pairwise Sequence Identity (%)", fontsize=12, fontweight="bold", pad=10)
    ax1.tick_params(axis="x", rotation=28)
    ax1.tick_params(axis="y", rotation=0)

    sns.heatmap(
        dist_df,
        annot=True,
        fmt=".4f",
        cmap="OrRd",
        vmin=0.0,
        linewidths=0.8,
        linecolor="white",
        cbar_kws={"label": "Jukes-Cantor Distance (substitutions/site)"},
        ax=ax2,
        annot_kws={"fontsize": 10, "fontweight": "bold"},
    )
    ax2.set_title("B. Jukes-Cantor (JC69) Evolutionary Distance", fontsize=12, fontweight="bold", pad=10)
    ax2.tick_params(axis="x", rotation=28)
    ax2.tick_params(axis="y", rotation=0)

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    out_path = FIGURES_DIR / "fig2_sequence_similarity_heatmaps.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def _style_phylo_axes(ax: plt.Axes, tree, title: str) -> None:
    """Render a Biopython tree onto a matplotlib Axes with Gram-stain colors and clean formatting."""
    # Use clean display names for leaf labels during drawing
    label_func = lambda clade: SPECIES_DISPLAY_MAP.get(clade.name, clade.name) if clade.is_terminal() else None
    Phylo.draw(tree, axes=ax, do_show=False, label_func=label_func)
    ax.set_title(title, fontsize=12, fontweight="bold", pad=10)
    ax.set_xlabel("Evolutionary Distance (JC69 substitutions/site)", fontsize=10.5)
    ax.set_ylabel("")
    ax.set_yticks([])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)

    # Color leaf text labels by Gram stain and add small x padding so text never clips
    x_min, x_max = ax.get_xlim()
    ax.set_xlim(x_min, x_max + (x_max - x_min) * 0.25)
    for text_obj in ax.texts:
        raw_txt = text_obj.get_text().strip()
        gram = SPECIES_GRAM_MAP.get(raw_txt)
        if gram:
            text_obj.set_color(GRAM_PALETTE[gram])
            text_obj.set_fontweight("bold")
            text_obj.set_fontsize(10.5)


def plot_phylogenetic_trees(nj_tree, upgma_tree) -> Path:
    """Plot Neighbor-Joining and UPGMA 16S rRNA phylogenetic trees side-by-side."""
    ensure_project_dirs()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6.2))
    fig.suptitle(
        "Phylogenetic Relationships Inferred from Aligned 16S rRNA Gene Sequences (JC69)",
        fontsize=15,
        fontweight="bold",
        y=0.98,
    )

    _style_phylo_axes(ax1, nj_tree, "A. Neighbor-Joining (NJ) Tree")
    _style_phylo_axes(ax2, upgma_tree, "B. UPGMA Hierarchical Tree")

    legend_handles = [
        mpatches.Patch(color=GRAM_PALETTE["Gram-negative"], label="Gram-negative (Pseudomonadota)"),
        mpatches.Patch(color=GRAM_PALETTE["Gram-positive"], label="Gram-positive (Bacillota)"),
    ]
    fig.legend(handles=legend_handles, loc="lower center", ncol=2, frameon=True, fontsize=10, bbox_to_anchor=(0.5, 0.01))

    plt.tight_layout(rect=[0, 0.06, 1, 0.93])
    out_path = FIGURES_DIR / "fig3_phylogenetic_trees.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def plot_conservation_profile(profile_df: pd.DataFrame) -> Path:
    """Plot sliding-window 16S rRNA sequence conservation and Shannon entropy with V1-V9 regions."""
    ensure_project_dirs()
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 7.5), sharex=True)
    fig.suptitle(
        "16S rRNA Conserved vs. Hypervariable Regions (50 bp Sliding Window)",
        fontsize=15,
        fontweight="bold",
        y=0.98,
    )

    x = profile_df["midpoint_bp"]
    ax1.plot(x, profile_df["mean_conservation_pct"], color="#1f77b4", linewidth=2.0, label="Mean Sequence Conservation (%)")
    ax1.fill_between(x, profile_df["mean_conservation_pct"], 40, color="#1f77b4", alpha=0.14)
    ax1.set_ylabel("Conservation (%)", fontsize=11)
    ax1.set_ylim(40, 108)
    ax1.set_title("A. Sequence Conservation Across Aligned 16S rRNA Gene", fontsize=11.5, fontweight="bold")

    ax2.plot(x, profile_df["mean_shannon_entropy"], color="#d62728", linewidth=2.0, label="Mean Shannon Entropy (bits)")
    ax2.fill_between(x, profile_df["mean_shannon_entropy"], 0, color="#d62728", alpha=0.14)
    ax2.set_ylabel("Shannon Entropy (bits)", fontsize=11)
    ax2.set_xlabel("Alignment Position (bp)", fontsize=11)
    ax2.set_ylim(0, max(1.1, float(profile_df["mean_shannon_entropy"].max()) * 1.24))
    ax2.set_title("B. Nucleotide Variability (Shannon Entropy) Highlighting V1–V9 Regions", fontsize=11.5, fontweight="bold")

    max_pos = int(profile_df["window_end"].max())
    for name, start, end in HYPERVARIABLE_REGIONS:
        if start > max_pos:
            continue
        ax1.axvspan(start, min(end, max_pos), color="#ffbf00", alpha=0.18)
        ax2.axvspan(start, min(end, max_pos), color="#ffbf00", alpha=0.18)
        ax1.text((start + min(end, max_pos)) / 2, 102.5, name, ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#7a5900")

    ax1.legend(loc="lower left", frameon=True)
    ax2.legend(loc="upper left", frameon=True)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out_path = FIGURES_DIR / "fig4_conserved_vs_variable_regions.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path


def plot_local_vs_global_identity(pairwise_df: pd.DataFrame) -> Path:
    """Compare local BLAST-style identity vs global full-length identity across all 10 species pairs."""
    ensure_project_dirs()
    df = pairwise_df.copy()
    df["pair_label"] = df["short_a"] + " vs " + df["short_b"]
    df = df.sort_values("local_identity_pct", ascending=True).reset_index(drop=True)

    y = np.arange(len(df))
    height = 0.36

    fig, ax = plt.subplots(figsize=(12.5, 6.5))
    bars1 = ax.barh(y + height / 2, df["local_identity_pct"], height=height, color="#2b8cbe", label="Local Alignment Identity (BLASTn-style)")
    bars2 = ax.barh(y - height / 2, df["global_full_identity_pct"], height=height, color="#e6550d", label="Global Full-Length Identity (with gaps)")

    for bar in bars1:
        val = bar.get_width()
        ax.text(val + 0.3, bar.get_y() + bar.get_height() / 2, f"{val:.2f}%", va="center", fontsize=8.5, fontweight="bold", color="#1b5e85")
    for bar in bars2:
        val = bar.get_width()
        ax.text(val + 0.3, bar.get_y() + bar.get_height() / 2, f"{val:.2f}%", va="center", fontsize=8.5, fontweight="bold", color="#a63603")

    ax.set_yticks(y)
    ax.set_yticklabels(df["pair_label"], fontsize=9.8, fontweight="bold")
    ax.set_xlabel("Sequence Identity (%)", fontsize=11)
    ax.set_xlim(65, 103)
    ax.set_title(
        "Local (BLASTn-Style) vs. Global Full-Length 16S rRNA Sequence Identity Across Pairwise Comparisons",
        fontsize=13,
        fontweight="bold",
        pad=12,
    )
    ax.legend(loc="lower right", frameon=True, fontsize=9.5)
    ax.grid(axis="y", visible=False)

    plt.tight_layout()
    out_path = FIGURES_DIR / "fig5_local_vs_global_identity.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return out_path
