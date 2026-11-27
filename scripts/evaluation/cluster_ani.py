
import csv
from pathlib import Path
from collections import Counter

import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform


class ANIClusterAnalyzer:

    def __init__(self, matrix_file, output_dir):
        self.matrix_file = Path(matrix_file)
        self.output_dir = Path(output_dir)

        self.genomes = []
        self.matrix = None

    def load_matrix(self):

        with self.matrix_file.open() as file:
            reader = csv.reader(file, delimiter="\t")

            header = next(reader)
            self.genomes = header[1:]

            rows = []

            for row in reader:
                rows.append([float(x) for x in row[1:]])

        self.matrix = np.array(rows)

        if self.matrix.shape != (
            len(self.genomes),
            len(self.genomes)
        ):
            raise ValueError("Invalid ANI matrix dimensions.")

        if not np.allclose(self.matrix, self.matrix.T):
            raise ValueError("ANI matrix is not symmetric.")

        print(f"Loaded genomes: {len(self.genomes)}")

    def cluster(self):

        distance = 100.0 - self.matrix
        distance = np.maximum(distance, 0)

        condensed = squareform(distance)

        tree = linkage(
            condensed,
            method="average"
        )

        return tree

    def analyze_thresholds(self, tree):

        thresholds = [99.9, 99.5, 99.0, 98.0]

        results = {}

        print("\nCluster analysis")
        print("-" * 50)

        for ani_threshold in thresholds:

            distance_threshold = 100 - ani_threshold

            labels = fcluster(
                tree,
                t=distance_threshold,
                criterion="distance"
            )

            sizes = Counter(labels)

            results[ani_threshold] = labels

            print(f"\nANI threshold: {ani_threshold}%")
            print(f"Number of clusters: {len(sizes)}")
            print(f"Cluster sizes: {sorted(sizes.values(), reverse=True)}")

        return results

    def save_clusters(self, results):

        self.output_dir.mkdir(
            parents=True,
            exist_ok=True
        )

        output = self.output_dir / "ecoli_cluster_assignments.tsv"

        with output.open("w", newline="") as file:

            writer = csv.writer(file, delimiter="\t")

            writer.writerow([
                "Assembly_accession",
                "ANI_99_9_cluster",
                "ANI_99_5_cluster",
                "ANI_99_0_cluster",
                "ANI_98_0_cluster"
            ])

            for i, genome in enumerate(self.genomes):

                writer.writerow([
                    genome,
                    results[99.9][i],
                    results[99.5][i],
                    results[99.0][i],
                    results[98.0][i]
                ])

        print(f"\nCluster assignments saved to: {output}")

    def run(self):

        self.load_matrix()

        tree = self.cluster()

        results = self.analyze_thresholds(tree)

        self.save_clusters(results)


if __name__ == "__main__":

    analyzer = ANIClusterAnalyzer(
        matrix_file="results/figures/ecoli_ani_matrix.tsv",
        output_dir="results/metrics"
    )

    analyzer.run()

