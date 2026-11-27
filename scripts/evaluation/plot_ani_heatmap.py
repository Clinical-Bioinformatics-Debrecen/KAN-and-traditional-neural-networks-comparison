
import csv
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import squareform


class ANIHeatmap:
    """Create a clustered heatmap from pairwise ANI results."""

    def __init__(self, input_file, output_dir):
        self.input_file = Path(input_file)
        self.output_dir = Path(output_dir)

        self.genomes = []
        self.ani_matrix = None

    def load_data(self):
        """Load pairwise ANI values and build a symmetric matrix."""

        pairs = []
        genome_set = set()

        with self.input_file.open(
            "r", encoding="utf-8", newline=""
        ) as file:

            reader = csv.DictReader(file, delimiter="\t")

            for row in reader:
                genome_1 = row["genome_1"]
                genome_2 = row["genome_2"]

                genome_set.add(genome_1)
                genome_set.add(genome_2)

                pairs.append((
                    genome_1,
                    genome_2,
                    float(row["mean_ANI"])
                ))

        self.genomes = sorted(genome_set)
        n = len(self.genomes)

        index = {
            genome: i
            for i, genome in enumerate(self.genomes)
        }

        matrix = np.full((n, n), np.nan)

        np.fill_diagonal(matrix, 100.0)

        for genome_1, genome_2, ani in pairs:
            i = index[genome_1]
            j = index[genome_2]

            matrix[i, j] = ani
            matrix[j, i] = ani

        if np.isnan(matrix).any():
            raise ValueError(
                "The ANI matrix contains missing pairwise values."
            )

        self.ani_matrix = matrix

        print(f"Genomes loaded: {n}")
        print(f"Unique pairs: {len(pairs)}")
        print(f"Minimum ANI: {np.min(matrix):.4f}%")
        print(f"Maximum ANI: {np.max(matrix):.4f}%")

    def cluster_genomes(self):
        """Perform hierarchical clustering using ANI distance."""

        distance_matrix = 100.0 - self.ani_matrix

        distance_matrix = np.clip(
            distance_matrix, 0.0, None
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

        matrix_file = self.output_dir / "ecoli_ani_matrix.tsv"

        with matrix_file.open("w", newline="") as file:
            writer = csv.writer(file, delimiter="\t")

            writer.writerow(["Genome"] + ordered_genomes)

            for genome, values in zip(
                ordered_genomes, ordered_matrix
            ):
                writer.writerow([
                    genome,
                    *[f"{value:.4f}" for value in values]
                ])

        order_file = self.output_dir / "ecoli_ani_cluster_order.tsv"

        with order_file.open("w", newline="") as file:
            writer = csv.writer(file, delimiter="\t")

            writer.writerow(["Cluster_order", "Assembly_accession"])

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
            2, 1,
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
            "E. coli genome similarity based on ANI",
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

        colorbar.set_label("Average Nucleotide Identity (%)")

        fig.savefig(
            self.output_dir / "ecoli_ani_heatmap.png",
            dpi=300,
            bbox_inches="tight"
        )

        plt.close(fig)

        print(
            f"Heatmap saved: "
            f"{self.output_dir / 'ecoli_ani_heatmap.png'}"
        )


if __name__ == "__main__":

    analysis = ANIHeatmap(
        input_file=(
            "results/metrics/ecoli_pairwise_summary.tsv"
        ),
        output_dir="results/figures"
    )

    analysis.load_data()

    tree = analysis.cluster_genomes()

    analysis.plot(tree)

    print("\nANI heatmap analysis completed successfully!")
