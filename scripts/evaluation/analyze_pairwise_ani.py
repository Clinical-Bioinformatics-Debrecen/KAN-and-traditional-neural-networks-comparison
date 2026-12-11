#!/usr/bin/env python3

"""
Analyze bidirectional FastANI comparisons.

Calculates:
- Directional query-fragment coverage
- Mean and minimum ANI
- Reciprocal coverage
- High-similarity candidate pairs

Works with any species-specific FastANI output.
"""

import argparse
import csv
import math

from collections import defaultdict
from pathlib import Path
from statistics import mean


class PairwiseANIAnalyzer:
    """Summarize bidirectional FastANI comparisons."""

    FIELDS = [
        "genome_1",
        "genome_2",
        "ANI_1_to_2",
        "coverage_1_to_2",
        "ANI_2_to_1",
        "coverage_2_to_1",
        "mean_ANI",
        "min_ANI",
        "min_coverage",
        "high_similarity_candidate"
    ]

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

        self.comparisons = defaultdict(dict)
        self.self_comparisons = 0
        self.genomes = set()

    @staticmethod
    def get_accession(path):
        """Extract assembly accession from FASTA path."""

        name = Path(path.replace("\\", "/")).name

        return name.removesuffix("_chromosomes.fna")

    def load_results(self):
        """Read directional FastANI results."""

        if not self.input_file.is_file():
            raise FileNotFoundError(
                f"FastANI input file not found: {self.input_file}"
            )

        row_count = 0

        with self.input_file.open(
            "r",
            encoding="utf-8",
            newline=""
        ) as file:

            reader = csv.reader(file, delimiter="\t")

            for line_number, row in enumerate(reader, start=1):

                if not row or all(not field.strip() for field in row):
                    continue

                if len(row) != 5:
                    raise ValueError(
                        f"Invalid FastANI row {line_number}: "
                        f"expected 5 columns, found {len(row)}"
                    )

                query = self.get_accession(row[0].strip())
                reference = self.get_accession(row[1].strip())

                try:
                    ani = float(row[2])
                    mapped = int(row[3])
                    total = int(row[4])

                except ValueError as error:
                    raise ValueError(
                        f"Invalid numeric value in row {line_number}: {row}"
                    ) from error

                if (
                    not math.isfinite(ani)
                    or ani < 0
                    or ani > 100
                    or mapped < 0
                    or total < 0
                    or mapped > total
                ):
                    raise ValueError(
                        f"Invalid ANI or fragment counts in row {line_number}"
                    )

                if total == 0:
                    coverage = None
                else:
                    coverage = 100.0 * mapped / total

                self.genomes.update([query, reference])

                row_count += 1

                if query == reference:
                    self.self_comparisons += 1
                    continue

                pair = tuple(sorted([query, reference]))

                direction = (query, reference)

                if direction in self.comparisons[pair]:
                    raise ValueError(
                        f"Duplicate directional comparison in row "
                        f"{line_number}: {query} vs {reference}"
                    )

                self.comparisons[pair][direction] = {
                    "ANI": ani,
                    "mapped": mapped,
                    "total": total,
                    "coverage": coverage
                }

        print(f"FastANI records read: {row_count}")
        print(f"Unique genomes identified: {len(self.genomes)}")
        print(f"Self comparisons: {self.self_comparisons}")

        if not self.genomes:
            raise ValueError("No genomes found in FastANI input.")

    def build_pair_table(self):
        """Create one record for every observed unique genome pair."""

        results = []

        for (genome_1, genome_2), directions in sorted(
            self.comparisons.items()
        ):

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

                coverages = [
                    forward["coverage"],
                    reverse["coverage"]
                ]

                if all(value is not None for value in coverages):
                    min_coverage = min(coverages)
                else:
                    min_coverage = None

            else:
                min_ani = None
                min_coverage = None

            candidate = (
                forward is not None
                and reverse is not None
                and min_ani is not None
                and min_coverage is not None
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
                    forward["coverage"]
                    if forward and forward["coverage"] is not None
                    else ""
                ),

                "ANI_2_to_1": (
                    reverse["ANI"] if reverse else ""
                ),

                "coverage_2_to_1": (
                    reverse["coverage"]
                    if reverse and reverse["coverage"] is not None
                    else ""
                ),

                "mean_ANI": (
                    mean_ani if mean_ani is not None else ""
                ),

                "min_ANI": (
                    min_ani if min_ani is not None else ""
                ),

                "min_coverage": (
                    min_coverage
                    if min_coverage is not None
                    else ""
                ),

                "high_similarity_candidate": candidate
            })

        return sorted(
            results,
            key=lambda x: (
                x["mean_ANI"]
                if x["mean_ANI"] != ""
                else -1
            ),
            reverse=True
        )

    def save_table(self, filename, results):
        """Save results as a tab-separated table."""

        filename = Path(filename)

        filename.parent.mkdir(
            parents=True,
            exist_ok=True
        )

        with filename.open(
            "w",
            encoding="utf-8",
            newline=""
        ) as file:

            writer = csv.DictWriter(
                file,
                fieldnames=self.FIELDS,
                delimiter="\t",
                lineterminator="\n"
            )

            writer.writeheader()
            writer.writerows(results)

        print(f"Results saved to: {filename}")

    def save_candidates(self, results):
        """Save high-similarity candidate pairs."""

        candidates = [
            row for row in results
            if row["high_similarity_candidate"]
        ]

        self.save_table(
            self.candidate_file,
            candidates
        )

        return candidates

    def run(self):

        self.load_results()

        results = self.build_pair_table()

        candidates = self.save_candidates(results)

        self.save_table(
            self.output_file,
            results
        )

        expected_pairs = (
            len(self.genomes) * (len(self.genomes) - 1) // 2
        )

        complete_pairs = sum(
            1 for directions in self.comparisons.values()
            if len(directions) == 2
        )

        incomplete_pairs = sum(
            1 for directions in self.comparisons.values()
            if len(directions) != 2
        )

        print("\nFASTANI PAIRWISE ANALYSIS")
        print("=" * 55)

        print(f"Unique genomes: {len(self.genomes)}")
        print(f"Expected unique pairs: {expected_pairs}")
        print(f"Observed unique pairs: {len(results)}")
        print(f"Pairs with both directions: {complete_pairs}")
        print(f"Incomplete pairs: {incomplete_pairs}")
        print(f"Self comparisons: {self.self_comparisons}")
        print(f"High similarity candidates: {len(candidates)}")

        print("\nCandidate criteria:")
        print(
            f"ANI >= {self.ani_threshold}% in both directions"
        )
        print(
            f"Reciprocal query-fragment coverage "
            f">= {self.coverage_threshold}%"
        )

        if len(results) != expected_pairs:
            print(
                "\nWARNING: Observed pair count differs "
                "from expected pair count."
            )

        if incomplete_pairs:
            print(
                "\nWARNING: Some pairs lack a complete "
                "bidirectional comparison."
            )

        print("\nTop 15 most similar genome pairs")
        print("-" * 80)

        for row in results[:15]:

            print(
                f'{row["mean_ANI"]:.4f}%  '
                f'{row["genome_1"]} vs {row["genome_2"]}'
            )

        available = [
            row for row in results
            if row["mean_ANI"] != ""
        ]

        print("\nTop 15 least similar genome pairs")
        print("-" * 80)

        for row in available[-15:]:

            print(
                f'{row["mean_ANI"]:.4f}%  '
                f'{row["genome_1"]} vs {row["genome_2"]}'
            )


def main():

    parser = argparse.ArgumentParser(
        description="Analyze bidirectional FastANI comparisons."
    )

    parser.add_argument(
        "--input",
        required=True,
        help="Input FastANI directional results TSV."
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Output pairwise summary TSV."
    )

    parser.add_argument(
        "--candidates",
        required=True,
        help="Output high-similarity candidate TSV."
    )

    parser.add_argument(
        "--ani-threshold",
        type=float,
        default=99.9,
        help="Minimum ANI required in both directions (default: 99.9)."
    )

    parser.add_argument(
        "--coverage-threshold",
        type=float,
        default=95.0,
        help="Minimum reciprocal coverage (default: 95.0)."
    )

    args = parser.parse_args()

    if not 0 <= args.ani_threshold <= 100:
        parser.error("--ani-threshold must be between 0 and 100.")

    if not 0 <= args.coverage_threshold <= 100:
        parser.error("--coverage-threshold must be between 0 and 100.")

    analyzer = PairwiseANIAnalyzer(
        input_file=args.input,
        output_file=args.output,
        candidate_file=args.candidates,
        ani_threshold=args.ani_threshold,
        coverage_threshold=args.coverage_threshold
    )

    analyzer.run()


if __name__ == "__main__":
    main()
