#!/usr/bin/env python3

"""
Perform hierarchical clustering of genomes using ANI distances.

Input: full symmetric ANI matrix.
Method: average linkage.
Output: species-specific cluster assignments.
"""

import argparse
import csv
import re

from collections import Counter
from pathlib import Path

import numpy as np

from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform


class ANIClusterAnalyzer:

    def __init__(
        self,
        matrix_file,
        output_dir,
        species,
        thresholds=None
    ):

        self.matrix_file = Path(matrix_file)
        self.output_dir = Path(output_dir)
        self.species = species

        self.thresholds = (
            thresholds
            if thresholds is not None
            else [99.9, 99.5, 99.0, 98.0]
        )

        self.genomes = []
        self.matrix = None

    def load_matrix(self):
        """Load and validate the full symmetric ANI matrix."""

        if not self.matrix_file.is_file():
            raise FileNotFoundError(
                f"Matrix file not found: {self.matrix_file}"
            )

        with self.matrix_file.open(
            "r",
            encoding="utf-8",
            newline=""
        ) as file:

            reader = csv.reader(file, delimiter="\t")

            rows = list(reader)

        if len(rows) < 3:
            raise ValueError(
                "ANI matrix is empty or contains too few rows."
            )

        header = rows[0]

        self.genomes = header[1:]

        if len(set(self.genomes)) != len(self.genomes):
            raise ValueError(
                "Duplicate genome names in matrix header."
            )

        if len(self.genomes) < 2:
            raise ValueError(
                "At least two genomes are required."
            )

        data_rows = rows[1:]

        if len(data_rows) != len(self.genomes):
            raise ValueError(
                f"Expected {len(self.genomes)} rows, "
                f"found {len(data_rows)}."
            )

        matrix_rows = []

        for i, row in enumerate(data_rows):

            if len(row) != len(self.genomes) + 1:
                raise ValueError(
                    f"Invalid row {i + 2}: "
                    f"expected {len(self.genomes) + 1} fields, "
                    f"found {len(row)}."
                )

            row_genome = row[0]

            if row_genome != self.genomes[i]:
                raise ValueError(
                    f"Genome order mismatch in row {i + 2}: "
                    f"{row_genome} != {self.genomes[i]}"
                )

            try:
                values = [float(x) for x in row[1:]]

            except ValueError as error:
                raise ValueError(
                    f"Invalid numeric value in matrix row {i + 2}."
                ) from error

            matrix_rows.append(values)

        self.matrix = np.array(
            matrix_rows,
            dtype=float
        )

        if not np.isfinite(self.matrix).all():
            raise ValueError(
                "ANI matrix contains non-finite values."
            )

        if np.any(self.matrix < 0) or np.any(self.matrix > 100):
            raise ValueError(
                "ANI values must be between 0 and 100."
            )

        if not np.allclose(
            self.matrix,
            self.matrix.T,
            atol=1e-6
        ):
            raise ValueError(
                "ANI matrix is not symmetric."
            )

        if not np.allclose(
            np.diag(self.matrix),
            100.0,
            atol=1e-6
        ):
            raise ValueError(
                "ANI matrix diagonal must contain 100."
            )

        print(f"Species: {self.species}")
        print(f"Loaded genomes: {len(self.genomes)}")
        print(
            f"Matrix dimensions: "
            f"{self.matrix.shape[0]} x {self.matrix.shape[1]}"
        )

        print(
            f"Minimum ANI: "
            f"{np.min(self.matrix):.4f}%"
        )

        print(
            f"Maximum ANI: "
            f"{np.max(self.matrix):.4f}%"
        )

    def cluster(self):
        """Perform hierarchical clustering using ANI distance."""

        distance = 100.0 - self.matrix

        distance = np.clip(
            distance,
            0.0,
            None
        )

        condensed = squareform(
            distance,
            checks=True
        )

        tree = linkage(
            condensed,
            method="average"
        )

        return tree

    def analyze_thresholds(self, tree):
        """Assign genome clusters at predefined ANI thresholds."""

        results = {}

        print("\nCLUSTER ANALYSIS")
        print("=" * 55)

        for ani_threshold in self.thresholds:

            distance_threshold = 100.0 - ani_threshold

            labels = fcluster(
                tree,
                t=distance_threshold,
                criterion="distance"
            )

            sizes = Counter(labels)

            results[ani_threshold] = labels

            print(
                f"\nANI threshold: {ani_threshold}%"
            )

            print(
                f"Number of clusters: {len(sizes)}"
            )

            print(
                "Cluster sizes:",
                sorted(
                    sizes.values(),
                    reverse=True
                )
            )

            print("Non-singleton clusters:")

            for cluster_id, size in sorted(
                sizes.items(),
                key=lambda item: (-item[1], item[0])
            ):

                if size > 1:
                    print(
                        f"  Cluster {cluster_id}: "
                        f"{size} genomes"
                    )

        return results

    def save_clusters(self, results):
        """Save species-specific cluster assignments."""

        self.output_dir.mkdir(
            parents=True,
            exist_ok=True
        )

        output = (
            self.output_dir /
            f"{self.species}_cluster_assignments.tsv"
        )

        fields = ["Assembly_accession"]

        for threshold in self.thresholds:

            threshold_name = (
                str(threshold).replace(".", "_")
            )

            fields.append(
                f"ANI_{threshold_name}_cluster"
            )

        with output.open(
            "w",
            newline="",
            encoding="utf-8"
        ) as file:

            writer = csv.writer(
                file,
                delimiter="\t",
                lineterminator="\n"
            )

            writer.writerow(fields)

            for i, genome in enumerate(self.genomes):

                writer.writerow([
                    genome,
                    *[
                        results[threshold][i]
                        for threshold in self.thresholds
                    ]
                ])

        print(
            f"\nCluster assignments saved to: {output}"
        )

    def run(self):

        self.load_matrix()

        tree = self.cluster()

        results = self.analyze_thresholds(tree)

        self.save_clusters(results)

        print("\nClustering completed successfully!")


def main():

    parser = argparse.ArgumentParser(
        description="Perform hierarchical ANI clustering."
    )

    parser.add_argument(
        "--matrix",
        required=True,
        help="Input full symmetric ANI matrix."
    )

    parser.add_argument(
        "--output-dir",
        default="results/metrics",
        help="Output directory."
    )

    parser.add_argument(
        "--species",
        required=True,
        help="Species identifier."
    )

    parser.add_argument(
        "--thresholds",
        nargs="+",
        type=float,
        default=[99.9, 99.5, 99.0, 98.0],
        help="ANI thresholds (default: 99.9 99.5 99.0 98.0)."
    )

    args = parser.parse_args()

    if not re.fullmatch(
        r"[a-z0-9][a-z0-9_-]*",
        args.species
    ):
        parser.error(
            "Species identifier must contain lowercase letters, "
            "numbers, underscores or hyphens."
        )

    if len(set(args.thresholds)) != len(args.thresholds):
        parser.error("ANI thresholds must be unique.")

    if any(
        not 0 < threshold <= 100
        for threshold in args.thresholds
    ):
        parser.error(
            "ANI thresholds must be greater than 0 and at most 100."
        )

    analyzer = ANIClusterAnalyzer(
        matrix_file=args.matrix,
        output_dir=args.output_dir,
        species=args.species,
        thresholds=args.thresholds
    )

    analyzer.run()


if __name__ == "__main__":
    main()
