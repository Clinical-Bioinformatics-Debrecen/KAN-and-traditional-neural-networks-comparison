
import csv
from pathlib import Path
from statistics import mean, median


class AniMatrixAnalyzer:
    """Analyze a lower-triangular FastANI matrix."""

    def __init__(self, matrix_file, output_file):
        self.matrix_file = Path(matrix_file)
        self.output_file = Path(output_file)
        self.pairs = []
        self.genomes = []

    @staticmethod
    def clean_name(path):
        name = Path(path).name
        return name.removesuffix("_chromosomes.fna")

    def load_matrix(self):
        """Read ANI values and reconstruct unique genome pairs."""

        lines = [
            line.strip()
            for line in self.matrix_file.read_text().splitlines()
            if line.strip()
        ]

        genome_count = int(lines[0])
        rows = lines[1:]

        if len(rows) != genome_count:
            raise ValueError(
                f"Expected {genome_count} rows, found {len(rows)}."
            )

        for i, line in enumerate(rows):
            fields = line.split()

            if len(fields) != i + 1:
                raise ValueError(
                    f"Invalid matrix row {i + 1}: "
                    f"expected {i + 1} fields, found {len(fields)}."
                )

            current_genome = self.clean_name(fields[0])

            for j, value in enumerate(fields[1:]):

                if value.upper() in {"NA", "N/A", "NAN", "-"}:
                    continue

                ani = float(value)

                self.pairs.append({
                    "genome_1": self.genomes[j],
                    "genome_2": current_genome,
                    "ANI": ani
                })

            self.genomes.append(current_genome)

        expected_pairs = genome_count * (genome_count - 1) // 2

        print(f"Genomes analyzed: {genome_count}")
        print(f"Expected unique pairs: {expected_pairs}")
        print(f"ANI values available: {len(self.pairs)}")
        print(f"Missing ANI values: {expected_pairs - len(self.pairs)}")

    def calculate_statistics(self):
        """Calculate descriptive statistics of ANI values."""

        values = [pair["ANI"] for pair in self.pairs]

        if not values:
            raise ValueError("No ANI values available.")

        print("\nANI statistics")
        print("--------------------------")
        print(f"Minimum: {min(values):.4f}%")
        print(f"Maximum: {max(values):.4f}%")
        print(f"Mean:    {mean(values):.4f}%")
        print(f"Median:  {median(values):.4f}%")

        print("\nSimilarity distribution")
        print("--------------------------")

        for threshold in [99.9, 99.5, 99.0, 98.0, 95.0]:
            count = sum(value >= threshold for value in values)

            print(
                f"ANI >= {threshold}%: "
                f"{count} pairs"
            )

    def show_similar_pairs(self, number=15):
        """Display the most similar genome pairs."""

        ordered = sorted(
            self.pairs,
            key=lambda pair: pair["ANI"],
            reverse=True
        )

        print(f"\nTop {number} most similar genome pairs")
        print("-" * 75)

        for pair in ordered[:number]:
            print(
                f'{pair["ANI"]:9.4f}%  '
                f'{pair["genome_1"]}  vs  '
                f'{pair["genome_2"]}'
            )

    def show_different_pairs(self, number=15):
        """Display the least similar genome pairs with reported ANI."""

        ordered = sorted(
            self.pairs,
            key=lambda pair: pair["ANI"]
        )

        print(f"\nTop {number} least similar genome pairs")
        print("-" * 75)

        for pair in ordered[:number]:
            print(
                f'{pair["ANI"]:9.4f}%  '
                f'{pair["genome_1"]}  vs  '
                f'{pair["genome_2"]}'
            )

    def save_results(self):
        """Save all unique pairwise ANI values to CSV."""

        self.output_file.parent.mkdir(
            parents=True,
            exist_ok=True
        )

        with self.output_file.open(
            "w",
            newline="",
            encoding="utf-8"
        ) as file:

            writer = csv.DictWriter(
                file,
                fieldnames=["genome_1", "genome_2", "ANI"]
            )

            writer.writeheader()
            writer.writerows(self.pairs)

        print(f"\nResults saved to: {self.output_file}")

    def run(self):
        self.load_matrix()
        self.calculate_statistics()
        self.show_similar_pairs()
        self.show_different_pairs()
        self.save_results()


if __name__ == "__main__":

    analyzer = AniMatrixAnalyzer(
        matrix_file="results/metrics/ecoli_all_vs_all.tsv.matrix",
        output_file="results/metrics/ecoli_ani_pairs.csv"
    )

    analyzer.run()
