
import csv
from pathlib import Path
from statistics import mean


class PairwiseANIAnalyzer:
    """Summarize bidirectional FastANI comparisons."""

    def __init__(
        self,
        input_file,
        output_file,
        candidate_file,
        ani_threshold=99.9,
        coverage_threshold=95.0
    ):
        self.input_file = Path(input_file)
        self.output_file = Path(output_file)
        self.candidate_file = Path(candidate_file)

        self.ani_threshold = ani_threshold
        self.coverage_threshold = coverage_threshold

        self.comparisons = {}
        self.self_comparisons = 0

    @staticmethod
    def get_accession(path):
        name = Path(path).name
        return name.removesuffix("_chromosomes.fna")

    def load_results(self):
        """Read directional FastANI results."""

        with self.input_file.open() as file:
            reader = csv.reader(file, delimiter="\t")

            for row in reader:
                if len(row) < 5:
                    continue

                query = self.get_accession(row[0])
                reference = self.get_accession(row[1])

                ani = float(row[2])
                mapped = int(row[3])
                total = int(row[4])

                if query == reference:
                    self.self_comparisons += 1
                    continue

                pair = tuple(sorted([query, reference]))

                coverage = (
                    100 * mapped / total if total else 0
                )

                self.comparisons.setdefault(
                    pair, {}
                )[(query, reference)] = {
                    "ANI": ani,
                    "mapped": mapped,
                    "total": total,
                    "coverage": coverage
                }

    def build_pair_table(self):
        """Create one record for every unique genome pair."""

        results = []

        for (genome_1, genome_2), directions in self.comparisons.items():

            forward = directions.get((genome_1, genome_2))
            reverse = directions.get((genome_2, genome_1))

            values = [
                item["ANI"]
                for item in (forward, reverse)
                if item is not None
            ]

            mean_ani = mean(values) if values else None

            if forward and reverse:
                min_ani = min(
                    forward["ANI"],
                    reverse["ANI"]
                )

                min_coverage = min(
                    forward["coverage"],
                    reverse["coverage"]
                )
            else:
                min_ani = None
                min_coverage = None

            candidate = (
                forward is not None
                and reverse is not None
                and min_ani >= self.ani_threshold
                and min_coverage >= self.coverage_threshold
            )

            results.append({
                "genome_1": genome_1,
                "genome_2": genome_2,

                "ANI_1_to_2": (
                    forward["ANI"] if forward else ""
                ),
                "coverage_1_to_2": (
                    forward["coverage"] if forward else ""
                ),

                "ANI_2_to_1": (
                    reverse["ANI"] if reverse else ""
                ),
                "coverage_2_to_1": (
                    reverse["coverage"] if reverse else ""
                ),

                "mean_ANI": (
                    mean_ani if mean_ani is not None else ""
                ),
                "min_ANI": (
                    min_ani if min_ani is not None else ""
                ),
                "min_coverage": (
                    min_coverage
                    if min_coverage is not None else ""
                ),

                "high_similarity_candidate": candidate
            })

        return sorted(
            results,
            key=lambda x: (
                x["mean_ANI"]
                if x["mean_ANI"] != "" else -1
            ),
            reverse=True
        )

    def save_results(self, results):
        """Save all unique genome pairs."""

        self.output_file.parent.mkdir(
            parents=True, exist_ok=True
        )

        with self.output_file.open(
            "w", newline=""
        ) as file:

            writer = csv.DictWriter(
                file,
                fieldnames=list(results[0].keys()),
                delimiter="\t"
            )

            writer.writeheader()
            writer.writerows(results)

    def save_candidates(self, results):
        """Save high-similarity candidate pairs."""

        candidates = [
            row for row in results
            if row["high_similarity_candidate"]
        ]

        with self.candidate_file.open(
            "w", newline=""
        ) as file:

            writer = csv.DictWriter(
                file,
                fieldnames=list(results[0].keys()),
                delimiter="\t"
            )

            writer.writeheader()
            writer.writerows(candidates)

        return candidates

    def run(self):

        self.load_results()
        results = self.build_pair_table()

        candidates = self.save_candidates(results)
        self.save_results(results)

        print("FastANI pairwise analysis")
        print("-------------------------")
        print(f"Unique genome pairs: {len(results)}")
        print(f"Self comparisons: {self.self_comparisons}")
        print(f"High similarity candidates: {len(candidates)}")

        print(
            f"\nCandidate criteria: "
            f"ANI >= {self.ani_threshold}% in both directions"
        )

        print(
            f"Reciprocal query-fragment mapping "
            f">= {self.coverage_threshold}%"
        )

        print("\nMost similar genome pairs:")

        for row in results[:15]:
            print(
                row["genome_1"],
                row["genome_2"],
                row["mean_ANI"]
            )

        print(f"\nResults saved to: {self.output_file}")
        print(f"Candidates saved to: {self.candidate_file}")


if __name__ == "__main__":

    analyzer = PairwiseANIAnalyzer(
        input_file="results/metrics/ecoli_all_vs_all.tsv",
        output_file="results/metrics/ecoli_pairwise_summary.tsv",
        candidate_file="results/metrics/ecoli_high_similarity_pairs.tsv",
        ani_threshold=99.9,
        coverage_threshold=95.0
    )

    analyzer.run()
