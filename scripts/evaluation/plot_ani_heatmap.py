#!/usr/bin/env python3

"""
Create a clustered ANI heatmap from pairwise ANI results.

Builds a symmetric ANI matrix, performs hierarchical
clustering and saves the reordered matrix, genome order
and heatmap.
"""

import argparse
import csv
import math

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform


class ANIHeatmap:
    """Create a clustered heatmap from pairwise ANI results."""

    def __init__(self, input_file, output_dir, species, label=None):

        self.input_file = Path(input_file)
        self.output_dir = Path(output_dir)
        self.species = species
        self.label = label or species

        self.genomes = []
        self.ani_matrix = None

    def load_data(self):
        """Load pairwise ANI values and build a symmetric matrix."""

        pairs = {}
        genome_set = set()

        if not self.input_file.is_file():
            raise FileNotFoundError(
                f"Input file not found: {self.input_file}"
            )

        required_fields = {
            "genome_1",
            "genome_2",
            "mean_ANI"
        }

        with self.input_file.open(
            "r",
            encoding="utf-8",
            newline=""
        ) as file:

            reader = csv.DictReader(file, delimiter="\t")

            if not reader.fieldnames:
                raise ValueError("Input file has no header.")

            missing_fields = required_fields - set(reader.fieldnames)

            if missing_fields:
                raise ValueError(
                    f"Missing required columns: {missing_fields}"
                )

            for line_number, row in enumerate(reader, start=2):

                genome_1 = row["genome_1"].strip()
                genome_2 = row["genome_2"].strip()

                if not genome_1 or not genome_2:
                    raise ValueError(
                        f"Missing genome accession in row {line_number}"
                    )

                if genome_1 == genome_2:
                    raise ValueError(
                        f"Self-comparison found in row {line_number}"
                    )

                try:
                    ani = float(row["mean_ANI"])

                except (ValueError, TypeError):
                    raise ValueError(
                        f"Missing or invalid mean ANI in row {line_number}"
                    )

                if not math.isfinite(ani) or not 0 <= ani <= 100:
                    raise ValueError(
                        f"Invalid ANI value in row {line_number}: {ani}"
                    )

                genome_set.update([genome_1, genome_2])

                pair = tuple(sorted([genome_1, genome_2]))

                if pair in pairs:
                    raise ValueError(
                        f"Duplicate genome pair in row {line_number}: "
                        f"{pair}"
                    )

                pairs[pair] = ani

        self.genomes = sorted(genome_set)

        n = len(self.genomes)

        if n < 2:
            raise ValueError("At least two genomes are required.")

        expected_pairs = n * (n - 1) // 2

        if len(pairs) != expected_pairs:
            raise ValueError(
                f"Incomplete pairwise ANI data: "
                f"expected {expected_pairs} pairs, "
                f"found {len(pairs)}."
            )

        index = {
            genome: i
            for i, genome in enumerate(self.genomes)
        }

        matrix = np.full((n, n), np.nan)

        np.fill_diagonal(matrix, 100.0)

        for (genome_1, genome_2), ani in pairs.items():

            i = index[genome_1]
            j = index[genome_2]

            matrix[i, j] = ani
            matrix[j, i] = ani

        if np.isnan(matrix).any():
            raise ValueError(
                "The ANI matrix contains missing pairwise values."
            )

        self.ani_matrix = matrix

        print(f"Species: {self.label}")
        print(f"Genomes loaded: {n}")
        print(f"Unique pairs: {len(pairs)}")
        print(f"Matrix dimensions: {n} x {n}")
        print(f"Minimum ANI: {np.min(matrix):.4f}%")
        print(f"Maximum ANI: {np.max(matrix):.4f}%")

    def cluster_genomes(self):
        """Perform hierarchical clustering using ANI distance."""

        distance_matrix = 100.0 - self.ani_matrix

        distance_matrix = np.clip(
            distance_matrix,
            0.0,
            None
        )

        condensed = squareform(
            distance_matrix,
            checks=True
        )

        tree = linkage(
            condensed,
            method="average"
        )

        return tree

    def save_matrix(self, ordered_matrix, ordered_genomes):
        """Save the reordered ANI matrix and genome order."""

        self.output_dir.mkdir(
            parents=True,
            exist_ok=True
        )

        matrix_file = (
            self.output_dir /
            f"{self.species}_ani_matrix.tsv"
        )

        with matrix_file.open(
            "w",
            newline="",
            encoding="utf-8"
        ) as file:

            writer = csv.writer(file, delimiter="\t")

            writer.writerow(
                ["Genome"] + ordered_genomes
            )

            for genome, values in zip(
                ordered_genomes,
                ordered_matrix
            ):

                writer.writerow([
                    genome,
                    *[f"{value:.4f}" for value in values]
                ])

        order_file = (
            self.output_dir /
            f"{self.species}_ani_cluster_order.tsv"
        )

        with order_file.open(
            "w",
            newline="",
            encoding="utf-8"
        ) as file:

            writer = csv.writer(file, delimiter="\t")

            writer.writerow([
                "Cluster_order",
                "Assembly_accession"
            ])

            for i, genome in enumerate(ordered_genomes, 1):
                writer.writerow([i, genome])

        print(f"Matrix saved: {matrix_file}")
        print(f"Genome order saved: {order_file}")

    def plot(self, tree):
        """Generate clustered ANI heatmap with dendrogram."""

        dendro = dendrogram(
            tree,
            no_plot=True
        )

        order = dendro["leaves"]

        ordered_matrix = self.ani_matrix[
            np.ix_(order, order)
        ]

        ordered_genomes = [
            self.genomes[i] for i in order
        ]

        self.save_matrix(
            ordered_matrix,
            ordered_genomes
        )

        fig = plt.figure(figsize=(14, 12))

        grid = fig.add_gridspec(
            2,
            1,
            height_ratios=[1, 5],
            hspace=0.05
        )

        ax_tree = fig.add_subplot(grid[0])
        ax_heatmap = fig.add_subplot(grid[1])

        dendrogram(
            tree,
            ax=ax_tree,
            no_labels=True
        )

        ax_tree.set_ylabel("Distance")
        ax_tree.set_xticks([])

        image = ax_heatmap.imshow(
            ordered_matrix,
            interpolation="nearest",
            aspect="auto",
            cmap="viridis",
            vmin=np.min(ordered_matrix),
            vmax=100
        )

        ax_heatmap.set_title(
            f"{self.label} genome similarity based on ANI",
            fontsize=15,
            pad=12
        )

        ax_heatmap.set_xlabel(
            "Genomes (hierarchical clustering order)"
        )

        ax_heatmap.set_ylabel(
            "Genomes (hierarchical clustering order)"
        )

        colorbar = fig.colorbar(
            image,
            ax=ax_heatmap,
            fraction=0.025,
            pad=0.02
        )

        colorbar.set_label(
            "Average Nucleotide Identity (%)"
        )

        heatmap_file = (
            self.output_dir /
            f"{self.species}_ani_heatmap.png"
        )

        fig.savefig(
            heatmap_file,
            dpi=300,
            bbox_inches="tight"
        )

        plt.close(fig)

        print(f"Heatmap saved: {heatmap_file}")

    def run(self):

        self.load_data()

        tree = self.cluster_genomes()

        self.plot(tree)

        print("\nANI heatmap analysis completed successfully!")


def main():

    parser = argparse.ArgumentParser(
        description="Create a clustered ANI heatmap."
    )

    parser.add_argument(
        "--input",
        required=True,
        help="Input pairwise ANI summary TSV."
    )

    parser.add_argument(
        "--output-dir",
        default="results/figures",
        help="Output directory."
    )

    parser.add_argument(
        "--species",
        required=True,
        help="Species identifier, e.g. ecoli or efaecium."
    )

    parser.add_argument(
        "--label",
        default=None,
        help="Display name of the species."
    )

    args = parser.parse_args()

    analysis = ANIHeatmap(
        input_file=args.input,
        output_dir=args.output_dir,
        species=args.species,
        label=args.label
    )

    analysis.run()


if __name__ == "__main__":
    main()
