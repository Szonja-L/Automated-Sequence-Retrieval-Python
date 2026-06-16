#!/usr/bin/env python3
"""
analyze_sequences.py
====================
Sequence Analysis & Visualisation — Post-retrieval analytics pipeline.

Loads the CSV metadata produced by fetch_sequences.py and generates:
    • Summary statistics (length, GC%, organism diversity)
    • 4-panel summary dashboard (publication-quality PNG)
    • Length distribution histogram
    • GC content distribution
    • Length × GC scatter with Pearson correlation
    • Top-organisms horizontal bar chart
    • Nucleotide composition bar chart

Usage
-----
    # Default paths (TP53, data/ and results/ folders):
    python analyze_sequences.py

    # Custom gene / paths:
    python analyze_sequences.py --gene BRCA1 \\
        --meta data/processed/BRCA1_metadata.csv \\
        --fasta data/raw/BRCA1_sequences.fasta \\
        --outdir results/figures

Author : Szonja Weigl
Date   : 2025
"""

# ─────────────────────────────────────────────────────────────────────────────
# Imports
# ─────────────────────────────────────────────────────────────────────────────
import argparse
import sys
import warnings
from collections import Counter
from pathlib import Path

warnings.filterwarnings("ignore")

try:
    import pandas as pd
    import numpy as np
    import matplotlib.pyplot as plt
    import matplotlib.gridspec as gridspec
    import matplotlib.patches as mpatches
except ImportError:
    sys.exit("❌  Install analytics stack:  pip install pandas numpy matplotlib")

try:
    from Bio import SeqIO
    _BIO = True
except ImportError:
    _BIO = False

# ─────────────────────────────────────────────────────────────────────────────
# Plot aesthetics
# ─────────────────────────────────────────────────────────────────────────────
plt.rcParams.update({
    "figure.dpi"        : 150,
    "font.family"       : "DejaVu Sans",
    "axes.spines.top"   : False,
    "axes.spines.right" : False,
    "axes.labelsize"    : 11,
    "axes.titlesize"    : 12,
    "xtick.labelsize"   : 9,
    "ytick.labelsize"   : 9,
    "legend.fontsize"   : 9,
    "legend.frameon"    : False,
})

# Consistent colour palette used across all panels
BLUE   = "#2196F3"
GREEN  = "#4CAF50"
ORANGE = "#FF9800"
RED    = "#F44336"
PURPLE = "#9C27B0"
TEAL   = "#009688"
PALETTE = [BLUE, GREEN, ORANGE, RED, PURPLE, TEAL,
           "#795548", "#607D8B", "#E91E63", "#00BCD4"]


# ─────────────────────────────────────────────────────────────────────────────
# Data Loading & Summary Stats
# ─────────────────────────────────────────────────────────────────────────────

def load_metadata(path: str) -> pd.DataFrame:
    """Load the sequence metadata CSV produced by fetch_sequences.py."""
    df = pd.read_csv(path)
    required = {"accession", "organism", "length_bp", "gc_content"}
    missing  = required - set(df.columns)
    if missing:
        raise ValueError(f"Metadata CSV is missing columns: {missing}")
    return df


def print_stats_table(df: pd.DataFrame, gene: str) -> None:
    """Print a descriptive statistics table to stdout."""
    banner = "═" * 60
    print(f"\n  {banner}")
    print(f"  ║  SEQUENCE STATISTICS  ·  {gene}  ·  n = {len(df)}")
    print(f"  {banner}")
    for col, label, fmt in [
        ("length_bp",  "Length (bp)",    ",.0f"),
        ("gc_content", "GC Content (%)", ".2f"),
    ]:
        s = df[col]
        print(f"\n  {label}:")
        print(f"    Mean   :  {s.mean():{fmt}}")
        print(f"    Median :  {s.median():{fmt}}")
        print(f"    Std    :  {s.std():{fmt}}")
        print(f"    Min    :  {s.min():{fmt}}")
        print(f"    Max    :  {s.max():{fmt}}")
    print(f"\n  Unique organisms  :  {df['organism'].nunique()}")
    print(f"\n  Top organisms:")
    for org, cnt in df["organism"].value_counts().head(6).items():
        bar = "▓" * min(cnt, 30)
        print(f"    {cnt:4d}  {bar}  {org}")
    print(f"\n  {banner}\n")


# ─────────────────────────────────────────────────────────────────────────────
# Individual Plots
# ─────────────────────────────────────────────────────────────────────────────

def _save(fig: plt.Figure, path: Path) -> None:
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  ✓  {path.name}")


def plot_length_distribution(df: pd.DataFrame, gene: str, outdir: Path) -> Path:
    """Histogram of sequence lengths with mean/median guide lines."""
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.hist(df["length_bp"], bins=30, color=BLUE, edgecolor="white", alpha=0.85)
    ax.axvline(df["length_bp"].mean(),   color=RED,    ls="--", lw=1.8,
               label=f"Mean   {df['length_bp'].mean():,.0f} bp")
    ax.axvline(df["length_bp"].median(), color=ORANGE, ls=":",  lw=1.8,
               label=f"Median {df['length_bp'].median():,.0f} bp")
    ax.set_xlabel("Sequence Length (bp)")
    ax.set_ylabel("Number of Sequences")
    ax.set_title(f"{gene} mRNA — Sequence Length Distribution  (n = {len(df)})")
    ax.legend()
    fig.tight_layout()
    out = outdir / f"{gene}_length_distribution.png"
    _save(fig, out)
    return out


def plot_gc_distribution(df: pd.DataFrame, gene: str, outdir: Path) -> Path:
    """Histogram of GC content with mean guide line."""
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.hist(df["gc_content"], bins=25, color=GREEN, edgecolor="white", alpha=0.85)
    ax.axvline(df["gc_content"].mean(), color=RED, ls="--", lw=1.8,
               label=f"Mean  {df['gc_content'].mean():.1f}%")
    ax.set_xlabel("GC Content (%)")
    ax.set_ylabel("Number of Sequences")
    ax.set_title(f"{gene} mRNA — GC Content Distribution  (n = {len(df)})")
    ax.legend()
    fig.tight_layout()
    out = outdir / f"{gene}_gc_distribution.png"
    _save(fig, out)
    return out


def plot_length_vs_gc(df: pd.DataFrame, gene: str, outdir: Path) -> Path:
    """Scatter plot of sequence length vs GC content with Pearson r."""
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.scatter(df["length_bp"], df["gc_content"],
               alpha=0.55, s=35, color=BLUE, edgecolors="white", lw=0.4)
    r = df["length_bp"].corr(df["gc_content"])
    ax.set_xlabel("Sequence Length (bp)")
    ax.set_ylabel("GC Content (%)")
    ax.set_title(f"{gene} — Sequence Length vs GC Content")
    ax.text(0.05, 0.93, f"Pearson  r = {r:.3f}", transform=ax.transAxes,
            fontsize=10, color="#444444")
    fig.tight_layout()
    out = outdir / f"{gene}_length_vs_gc.png"
    _save(fig, out)
    return out


def plot_top_organisms(df: pd.DataFrame, gene: str, outdir: Path, top_n: int = 15) -> Path:
    """Horizontal bar chart of sequence counts per organism."""
    top = df["organism"].value_counts().head(top_n)
    colors = (PALETTE * 3)[: len(top)]

    fig, ax = plt.subplots(figsize=(10, max(4, len(top) * 0.45)))
    bars = ax.barh(range(len(top)), top.values, color=colors, alpha=0.85, height=0.65)
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels(top.index, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Number of Sequences")
    ax.set_title(f"{gene} — Sequences per Organism  (top {top_n})")
    for i, val in enumerate(top.values):
        ax.text(val + 0.15, i, str(val), va="center", fontsize=9)
    fig.tight_layout()
    out = outdir / f"{gene}_top_organisms.png"
    _save(fig, out)
    return out


def plot_nucleotide_composition(df: pd.DataFrame, gene: str, outdir: Path,
                                 fasta_path: str) -> Path:
    """
    Mean nucleotide composition (A / T / G / C) as a horizontal stacked bar.

    Requires the FASTA file to compute per-base counts (not stored in the CSV).
    Falls back to GC-only bars if FASTA is unavailable.
    """
    nt_colors = {"A": "#4CAF50", "T": "#F44336", "G": "#2196F3", "C": "#FF9800"}

    if _BIO and Path(fasta_path).exists():
        counts = Counter()
        total  = 0
        for rec in SeqIO.parse(fasta_path, "fasta"):
            seq = str(rec.seq).upper()
            for b in "ATGC":
                counts[b] += seq.count(b)
            total += len(seq)

        fracs = {b: counts[b] / total * 100 for b in "ATGC"}
        labels = list(fracs.keys())
        values = list(fracs.values())
        colors = [nt_colors[b] for b in labels]

        fig, ax = plt.subplots(figsize=(8, 2.5))
        left = 0
        for base, val, col in zip(labels, values, colors):
            ax.barh(0, val, left=left, color=col, height=0.5, label=f"{base}  {val:.1f}%")
            ax.text(left + val / 2, 0, f"{base}\n{val:.1f}%",
                    ha="center", va="center", fontsize=11, color="white", fontweight="bold")
            left += val

        ax.set_xlim(0, 100)
        ax.set_xlabel("Nucleotide Composition (%)")
        ax.set_title(f"{gene} — Mean Nucleotide Composition  (n = {len(df)} sequences)")
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(False)
        fig.tight_layout()
    else:
        # Fallback: show GC vs AT from the metadata CSV
        mean_gc = df["gc_content"].mean()
        mean_at = 100 - mean_gc
        fig, ax = plt.subplots(figsize=(8, 2.5))
        ax.barh(0, mean_gc, color=BLUE, height=0.5, label=f"GC  {mean_gc:.1f}%")
        ax.barh(0, mean_at, left=mean_gc, color=ORANGE, height=0.5, label=f"AT  {mean_at:.1f}%")
        ax.text(mean_gc / 2, 0, f"GC\n{mean_gc:.1f}%", ha="center", va="center",
                fontsize=11, color="white", fontweight="bold")
        ax.text(mean_gc + mean_at / 2, 0, f"AT\n{mean_at:.1f}%", ha="center", va="center",
                fontsize=11, color="white", fontweight="bold")
        ax.set_xlim(0, 100)
        ax.set_xlabel("Base Composition (%)")
        ax.set_title(f"{gene} — GC / AT Composition  (n = {len(df)} sequences)")
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(False)
        fig.tight_layout()

    out = outdir / f"{gene}_nucleotide_composition.png"
    _save(fig, out)
    return out


# ─────────────────────────────────────────────────────────────────────────────
# 4-Panel Summary Dashboard
# ─────────────────────────────────────────────────────────────────────────────

def plot_summary_dashboard(df: pd.DataFrame, gene: str, outdir: Path) -> Path:
    """
    Generate a publication-quality 4-panel summary dashboard.

    Layout:
        A (top-left)  : Length distribution histogram
        B (top-right) : GC content distribution histogram
        C (btm-left)  : Length × GC content scatter plot
        D (btm-right) : Top-10 organisms horizontal bar chart
    """
    fig = plt.figure(figsize=(14, 9))
    fig.patch.set_facecolor("white")
    fig.suptitle(
        f"{gene} mRNA Sequences  ·  NCBI Retrieval Analysis  ·  n = {len(df)}",
        fontsize=14, fontweight="bold", y=0.99, color="#1A1A2E",
    )

    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.42, wspace=0.32,
                            top=0.93, bottom=0.07, left=0.07, right=0.97)

    # ── Panel A: Length histogram ────────────────────────────────────────────
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.hist(df["length_bp"], bins=25, color=BLUE, edgecolor="white", alpha=0.85)
    ax1.axvline(df["length_bp"].mean(),   color=RED,    ls="--", lw=1.6,
                label=f"μ = {df['length_bp'].mean():,.0f} bp")
    ax1.axvline(df["length_bp"].median(), color=ORANGE, ls=":",  lw=1.6,
                label=f"Med = {df['length_bp'].median():,.0f} bp")
    ax1.set_xlabel("Sequence Length (bp)")
    ax1.set_ylabel("Count")
    ax1.set_title("A  ·  Length Distribution", loc="left", fontweight="bold")
    ax1.legend()

    # ── Panel B: GC histogram ────────────────────────────────────────────────
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.hist(df["gc_content"], bins=25, color=GREEN, edgecolor="white", alpha=0.85)
    ax2.axvline(df["gc_content"].mean(), color=RED, ls="--", lw=1.6,
                label=f"μ = {df['gc_content'].mean():.1f}%")
    ax2.set_xlabel("GC Content (%)")
    ax2.set_ylabel("Count")
    ax2.set_title("B  ·  GC Content Distribution", loc="left", fontweight="bold")
    ax2.legend()

    # ── Panel C: Scatter ─────────────────────────────────────────────────────
    ax3 = fig.add_subplot(gs[1, 0])
    ax3.scatter(df["length_bp"], df["gc_content"],
                alpha=0.55, s=30, color=BLUE, edgecolors="white", lw=0.4)
    r = df["length_bp"].corr(df["gc_content"])
    # Add linear trend line
    m, b = np.polyfit(df["length_bp"], df["gc_content"], 1)
    x_range = np.linspace(df["length_bp"].min(), df["length_bp"].max(), 200)
    ax3.plot(x_range, m * x_range + b, color=RED, lw=1.5, ls="--", alpha=0.7)
    ax3.set_xlabel("Sequence Length (bp)")
    ax3.set_ylabel("GC Content (%)")
    ax3.set_title("C  ·  Length vs GC Content", loc="left", fontweight="bold")
    ax3.text(0.05, 0.93, f"Pearson  r = {r:.3f}", transform=ax3.transAxes,
             fontsize=10, color="#444444")

    # ── Panel D: Top organisms bar chart ────────────────────────────────────
    ax4 = fig.add_subplot(gs[1, 1])
    top     = df["organism"].value_counts().head(10)
    colors  = (PALETTE * 2)[: len(top)]
    bars    = ax4.barh(range(len(top)), top.values, color=colors, alpha=0.85, height=0.7)
    ax4.set_yticks(range(len(top)))
    ax4.set_yticklabels(top.index, fontsize=8.5)
    ax4.invert_yaxis()
    ax4.set_xlabel("Number of Sequences")
    ax4.set_title("D  ·  Top Organisms", loc="left", fontweight="bold")
    for i, val in enumerate(top.values):
        ax4.text(val + 0.12, i, str(val), va="center", fontsize=9)

    out = outdir / f"{gene}_summary_dashboard.png"
    _save(fig, out)
    return out


# ─────────────────────────────────────────────────────────────────────────────
# CLI
# ─────────────────────────────────────────────────────────────────────────────

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Analyse and visualise NCBI sequence retrieval results."
    )
    p.add_argument("--gene",   default="TP53",
                   help="Gene symbol (used in plot titles & filenames)")
    p.add_argument("--meta",   default="data/processed/TP53_metadata.csv",
                   help="Path to metadata CSV from fetch_sequences.py")
    p.add_argument("--fasta",  default="data/raw/TP53_sequences.fasta",
                   help="Path to FASTA file (used for nucleotide composition)")
    p.add_argument("--outdir", default="results/figures",
                   help="Directory to save figures (default: results/figures)")
    p.add_argument("--no-dashboard", action="store_true",
                   help="Skip the 4-panel summary dashboard")
    return p.parse_args()


def main() -> None:
    args   = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print(f"\n  Loading metadata: {args.meta}")
    df = load_metadata(args.meta)

    print_stats_table(df, args.gene)

    print("  Generating figures …")
    if not args.no_dashboard:
        plot_summary_dashboard(df, args.gene, outdir)
    plot_length_distribution(df,   args.gene, outdir)
    plot_gc_distribution(df,       args.gene, outdir)
    plot_length_vs_gc(df,          args.gene, outdir)
    plot_top_organisms(df,         args.gene, outdir)
    plot_nucleotide_composition(df, args.gene, outdir, args.fasta)

    print(f"\n  All figures saved to: {outdir}/\n")


if __name__ == "__main__":
    main()
