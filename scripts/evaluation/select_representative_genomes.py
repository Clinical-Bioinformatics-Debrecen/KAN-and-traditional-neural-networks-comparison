
import argparse
import csv
from pathlib import Path

import numpy as np


class RepresentativeGenomeSelector:
    """Select diverse, high-quality genome representatives."""

    def __init__(self, quality_file, pairwise_file, output_dir, species='ecoli'):
        self.quality_file = Path(quality_file)
        self.pairwise_file = Path(pairwise_file)
        self.output_dir = Path(output_dir)
        self.species = species

        self.genomes = []
        self.ani = None
        self.coverage = None

    def load_quality_data(self):
        with self.quality_file.open(
            encoding="utf-8-sig", newline=""
        ) as file:
            self.genomes = list(
                csv.DictReader(file, delimiter="\t")
            )

        self.genomes.sort(key=lambda x: x["Assembly"])

        if len(self.genomes) < 10:
            raise ValueError("Fewer than 10 eligible genomes.")

        print(f"Eligible genomes: {len(self.genomes)}")

    def quality_rank(self, index):
        """Rank genomes by completeness, contamination and contigs."""

        genome = self.genomes[index]

        return (
            -float(genome["Completeness"]),
            float(genome["Contamination"]),
            int(genome["Number_of_contigs"]),
            genome["Assembly"]
        )

    def load_pairwise_data(self):
        """Build symmetric ANI and reciprocal coverage matrices."""

        n = len(self.genomes)

        index = {
            genome["Assembly"]: i
            for i, genome in enumerate(self.genomes)
        }

        self.ani = np.full((n, n), np.nan)
        self.coverage = np.full((n, n), np.nan)

        np.fill_diagonal(self.ani, 100.0)
        np.fill_diagonal(self.coverage, 100.0)

        with self.pairwise_file.open(
            encoding="utf-8-sig", newline=""
        ) as file:

            reader = csv.DictReader(file, delimiter="\t")

            for row in reader:
                g1 = row["genome_1"]
                g2 = row["genome_2"]

                if g1 not in index or g2 not in index:
                    continue

                i = index[g1]
                j = index[g2]

                ani = float(row["mean_ANI"])
                coverage = float(row["min_coverage"])

                self.ani[i, j] = ani
                self.ani[j, i] = ani

                self.coverage[i, j] = coverage
                self.coverage[j, i] = coverage

        if np.isnan(self.ani).any():
            raise ValueError("Missing ANI comparisons.")

        if np.isnan(self.coverage).any():
            raise ValueError("Missing coverage comparisons.")

        print(
            "Available pairwise comparisons:",
            n * (n - 1) // 2
        )

    def select(self, number=10):
        """Greedy farthest-first selection."""

        # Initial seed: highest-quality genome.
        first = min(
            range(len(self.genomes)),
            key=self.quality_rank
        )

        selected = [first]
        remaining = set(range(len(self.genomes))) - {first}

        history = [{
            "index": first,
            "closest_genome": "",
            "closest_ani": "",
            "closest_coverage": "",
            "reason": "Highest-quality initial seed"
        }]

        while len(selected) < number:

            candidates = []

            for i in remaining:

                similarities = self.ani[i, selected]

                nearest_position = int(
                    np.argmax(similarities)
                )

                nearest_ani = float(
                    similarities[nearest_position]
                )

                nearest_index = selected[nearest_position]

                # Lower maximum ANI means greater distance
                # from the already selected genomes.
                candidates.append((
                    nearest_ani,
                    self.quality_rank(i),
                    i,
                    nearest_index
                ))

            best = min(
                candidates,
                key=lambda x: (x[0], x[1])
            )

            nearest_ani, _, new_index, nearest_index = best

            nearest_coverage = float(
                self.coverage[new_index, nearest_index]
            )

            selected.append(new_index)
            remaining.remove(new_index)

            history.append({
                "index": new_index,
                "closest_genome": self.genomes[
                    nearest_index
                ]["Assembly"],
                "closest_ani": nearest_ani,
                "closest_coverage": nearest_coverage,
                "reason": "Farthest-first selection"
            })

        return selected, history

    def save_results(self, history):

        self.output_dir.mkdir(
            parents=True, exist_ok=True
        )

        output_file = (
            self.output_dir /
            f"{self.species}_representative_10_provisional.tsv"
        )

        fields = [
            "Selection_order",
            "Assembly",
            "Strain",
            "BioSample",
            "BioProject",
            "Cluster_99_5",
            "Completeness",
            "Contamination",
            "Number_of_contigs",
            "Genome_length",
            "Closest_selected_genome",
            "ANI_to_closest_selected",
            "Reciprocal_fragment_coverage",
            "Selection_reason"
        ]

        with output_file.open(
            "w", newline="", encoding="utf-8"
        ) as file:

            writer = csv.DictWriter(
                file,
                fieldnames=fields,
                delimiter="\t"
            )

            writer.writeheader()

            for rank, item in enumerate(history, 1):

                genome = self.genomes[item["index"]]

                writer.writerow({
                    "Selection_order": rank,
                    "Assembly": genome["Assembly"],
                    "Strain": genome["Strain"],
                    "BioSample": genome["BioSample"],
                    "BioProject": genome["BioProject"],
                    "Cluster_99_5": genome["Cluster_99_5"],
                    "Completeness": genome["Completeness"],
                    "Contamination": genome["Contamination"],
                    "Number_of_contigs": genome["Number_of_contigs"],
                    "Genome_length": genome["Genome_length"],
                    "Closest_selected_genome": item["closest_genome"],
                    "ANI_to_closest_selected": item["closest_ani"],
                    "Reciprocal_fragment_coverage": item["closest_coverage"],
                    "Selection_reason": item["reason"]
                })

        accessions_file = (
            self.output_dir / f"{self.species}_selected_10.txt"
        )

        with accessions_file.open("w") as file:
            for item in history:
                file.write(
                    self.genomes[item["index"]]["Assembly"] + "\n"
                )

        print("\nResults saved:")
        print(output_file)
        print(accessions_file)

    def run(self):

        self.load_quality_data()
        self.load_pairwise_data()

        selected, history = self.select(number=10)

        self.save_results(history)

        selected_ani = self.ani[
            np.ix_(selected, selected)
        ]

        selected_coverage = self.coverage[
            np.ix_(selected, selected)
        ]

        pair_ani = selected_ani[
            np.triu_indices(10, k=1)
        ]

        pair_coverage = selected_coverage[
            np.triu_indices(10, k=1)
        ]

        print("\nPROVISIONAL REPRESENTATIVE SELECTION")
        print("-------------------------------------")
        print("Selected genomes:", len(selected))
        print(f"Minimum pairwise ANI: {pair_ani.min():.4f}%")
        print(f"Maximum pairwise ANI: {pair_ani.max():.4f}%")
        print(f"Mean pairwise ANI: {pair_ani.mean():.4f}%")
        print(f"Minimum reciprocal coverage: {pair_coverage.min():.2f}%")

        print("\nSelected genomes:")

        for rank, item in enumerate(history, 1):
            genome = self.genomes[item["index"]]

            print(
                f"{rank}. {genome['Assembly']} "
                f"| {genome['Strain']} "
                f"| Completeness: {genome['Completeness']}% "
                f"| Contamination: {genome['Contamination']}%"
            )


if __name__ == "__main__":

    parser = argparse.ArgumentParser(
        description="Select diverse, high-quality representative genomes."
    )

    parser.add_argument(
        "--species",
        default="ecoli",
        help="Species filename prefix (default: ecoli)."
    )

    args = parser.parse_args()
    species = args.species.strip().lower()

    if not species or not species.replace("_", "").replace("-", "").isalnum():
        parser.error("Invalid species name. Use letters, numbers, _ or -.")

    selector = RepresentativeGenomeSelector(
        quality_file=f"results/metrics/{species}_quality_pass.tsv",
        pairwise_file=f"results/metrics/{species}_pairwise_summary.tsv",
        output_dir="results/metrics",
        species=species
    )

    selector.run()

