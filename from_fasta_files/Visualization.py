#!/usr/bin/env python3
"""
Orthogroup and Pangenome Visualization
=====================================

Generate three visualizations from OrthoFinder orthogroup counts:

1. Orthogroup expansion vs. frequency (bubble plot)
2. Orthogroup presence/absence heatmap
3. Pangenome growth using Heaps' law

Input:
    Orthogroups.GeneCount.tsv

Output:
    bubble_orthogroup_expansion.png
    orthogroup_presence_absence_heatmap.png
    heaps_law_pangenome.png

Dependencies:
    pandas, numpy, matplotlib, seaborn, scipy

Usage:
    python orthogroup_visualization.py \
        --input Orthogroups.GeneCount.tsv \
        --output plots/
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from scipy.optimize import curve_fit

# CONFIGURATION

sns.set_theme(
    style="whitegrid",
    context="notebook"
)

RANDOM_SEED = 42
N_PERMUTATIONS = 100


def parse_arguments():
    """Parse command-line arguments."""

    parser = argparse.ArgumentParser(
        description="Visualize OrthoFinder orthogroup distributions."
    )

    parser.add_argument(
        "--input",
        required=True,
        type=Path,
        help="Path to Orthogroups.GeneCount.tsv"
    )

    parser.add_argument(
        "--output",
        default=Path("plots"),
        type=Path,
        help="Directory for output plots"
    )

    return parser.parse_args()


# LOAD ORTHOGROUP DATA

def load_orthogroups(filepath):
    """
    Load OrthoFinder gene-count data.

    Excludes the 'Total' column because it represents
    summed gene counts rather than an individual genome.
    """

    df = pd.read_csv(filepath, sep="\t")

    if "Orthogroup" not in df.columns:
        raise ValueError(
            "Input must contain an 'Orthogroup' column."
        )

    genome_columns = [
        col for col in df.columns
        if col not in ("Orthogroup", "Total")
    ]

    if not genome_columns:
        raise ValueError("No genome columns were found.")

    if df["Orthogroup"].isna().any():
        raise ValueError("Missing orthogroup identifiers.")

    if df["Orthogroup"].duplicated().any():
        raise ValueError("Duplicate orthogroup identifiers.")

    counts = df[genome_columns].apply(
        pd.to_numeric,
        errors="raise"
    )

    if counts.isna().any().any():
        raise ValueError("Missing gene counts detected.")

    if (counts < 0).any().any():
        raise ValueError("Negative gene counts detected.")

    if not np.all(counts.to_numpy() % 1 == 0):
        raise ValueError("Gene counts must be integers.")

    counts = counts.astype(int)

    return df["Orthogroup"], counts


# PLOT 1: ORTHOGROUP EXPANSION BUBBLE PLOT

def plot_orthogroup_expansion(counts, output_dir):
    """
    Compare orthogroup frequency with total gene-copy count.

    Frequency:
        Number of genomes containing an orthogroup.

    Expansion:
        Total gene copies across all genomes.
    """

    frequency = (counts > 0).sum(axis=1)
    gene_copies = counts.sum(axis=1)

    fig, ax = plt.subplots(figsize=(10, 6))

    scatter = ax.scatter(
        frequency,
        gene_copies,
        s=np.clip(gene_copies * 2, 10, 400),
        c=gene_copies,
        cmap="viridis",
        alpha=0.7,
        edgecolors="none"
    )

    ax.set(
        xlabel="Number of genomes containing orthogroup",
        ylabel="Total gene copies across genomes",
        title="Orthogroup Expansion vs. Frequency"
    )

    ax.set_xticks(
        np.arange(1, counts.shape[1] + 1)
    )

    fig.colorbar(
        scatter,
        ax=ax,
        label="Total gene copies"
    )

    fig.tight_layout()

    fig.savefig(
        output_dir / "bubble_orthogroup_expansion.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

# PLOT 2: ORTHOGROUP PRESENCE/ABSENCE HEATMAP


def plot_orthogroup_heatmap(
    orthogroups,
    counts,
    output_dir
):
    """
    Visualize orthogroup presence (1) and absence (0).

    Rows represent orthogroups.
    Columns represent genomes.

    Orthogroups are ordered by prevalence, with
    broadly shared orthogroups displayed first.
    """

    presence = (counts > 0).astype(int)

    presence.index = orthogroups.to_numpy()

    prevalence = presence.sum(axis=1)

    order = prevalence.sort_values(
        ascending=False,
        kind="stable"
    ).index

    presence = presence.loc[order]

    fig, ax = plt.subplots(figsize=(12, 8))

    sns.heatmap(
        presence,
        cmap=sns.color_palette(
            ["#F0F0F0", "#0072B2"]
        ),
        vmin=0,
        vmax=1,
        yticklabels=False,
        xticklabels=True,
        cbar_kws={
            "label": "Orthogroup presence",
            "ticks": [0, 1]
        },
        ax=ax
    )

    ax.set(
        xlabel="Genome",
        ylabel="Orthogroups",
        title="Orthogroup Presence/Absence Across Genomes"
    )

    ax.tick_params(
        axis="x",
        rotation=45
    )

    fig.tight_layout()

    fig.savefig(
        output_dir / "orthogroup_presence_absence_heatmap.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

# PLOT 3: HEAPS' LAW PANGENOME GROWTH

def heaps_law(n, k, alpha):
    """Power-law model: P(n) = k * n^alpha."""

    return k * np.power(n, alpha)


def calculate_pangenome_growth(
    counts,
    n_permutations=N_PERMUTATIONS,
    seed=RANDOM_SEED
):
    """
    Calculate cumulative orthogroup discovery across
    randomized genome orders.

    Multiple permutations reduce sensitivity to the
    arbitrary order of genomes in the input table.
    """

    rng = np.random.default_rng(seed)

    presence = (counts.to_numpy() > 0)

    n_genomes = presence.shape[1]

    growth = np.zeros(
        (n_permutations, n_genomes),
        dtype=float
    )

    for iteration in range(n_permutations):

        genome_order = rng.permutation(n_genomes)

        observed = np.zeros(
            presence.shape[0],
            dtype=bool
        )

        for i, genome_idx in enumerate(genome_order):

            observed |= presence[:, genome_idx]

            growth[iteration, i] = observed.sum()

    mean_growth = growth.mean(axis=0)

    lower = np.percentile(growth, 2.5, axis=0)
    upper = np.percentile(growth, 97.5, axis=0)

    return mean_growth, lower, upper


def plot_heaps_law(counts, output_dir):
    """
    Fit a power-law curve to cumulative pangenome size.

    The fitted exponent describes the observed growth
    pattern but should not alone establish whether
    a pangenome is open or closed.
    """

    n_genomes = counts.shape[1]

    if n_genomes < 3:
        raise ValueError(
            "At least three genomes are required "
            "for this Heaps' law analysis."
        )

    n = np.arange(1, n_genomes + 1)

    mean_growth, lower, upper = (
        calculate_pangenome_growth(counts)
    )

    params, _ = curve_fit(
        heaps_law,
        n,
        mean_growth,
        p0=(float(mean_growth[0]), 0.5),
        bounds=([0, 0], [np.inf, np.inf]),
        maxfev=10000
    )

    k, alpha = params

    fig, ax = plt.subplots(figsize=(9, 6))

    ax.plot(
        n,
        mean_growth,
        "o-",
        color="#0072B2",
        linewidth=2,
        label="Mean observed pangenome"
    )

    ax.fill_between(
        n,
        lower,
        upper,
        color="#0072B2",
        alpha=0.15,
        label="95% permutation interval"
    )

    ax.plot(
        n,
        heaps_law(n, k, alpha),
        "--",
        color="#D55E00",
        linewidth=2,
        label=f"Power-law fit (α = {alpha:.3f})"
    )

    ax.set(
        xlabel="Number of genomes",
        ylabel="Cumulative orthogroups",
        title="Pangenome Growth: Heaps' Law"
    )

    ax.set_xticks(n)

    ax.legend()

    fig.tight_layout()

    fig.savefig(
        output_dir / "heaps_law_pangenome.png",
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    return k, alpha

# MAIN

def main():

    args = parse_arguments()

    if not args.input.is_file():
        raise FileNotFoundError(
            f"Input file not found: {args.input}"
        )

    args.output.mkdir(
        parents=True,
        exist_ok=True
    )

    orthogroups, counts = load_orthogroups(
        args.input
    )

    print(f"Genomes analyzed: {counts.shape[1]}")
    print(f"Orthogroups analyzed: {counts.shape[0]}")

    plot_orthogroup_expansion(
        counts,
        args.output
    )

    plot_orthogroup_heatmap(
        orthogroups,
        counts,
        args.output
    )

    k, alpha = plot_heaps_law(
        counts,
        args.output
    )

    print("\nAnalysis completed successfully.")
    print(f"Heaps' law: P(n) = {k:.2f} × n^{alpha:.3f}")
    print(f"Plots saved to: {args.output.resolve()}")


if __name__ == "__main__":
    main()
