
import csv
from pathlib import Path
from collections import Counter


class GenomeQualityScreen:
    """Screen genome assemblies using CheckM quality metrics."""

    def __init__(self, input_file, output_dir):
        self.input_file = Path(input_file)
        self.output_dir = Path(output_dir)

        self.completeness_threshold = 95.0
        self.contamination_threshold = 2.0

    def load_data(self):
        with self.input_file.open(
            encoding="utf-8-sig", newline=""
        ) as file:
            return list(csv.DictReader(file, delimiter="\t"))

    def evaluate(self, row):

        completeness = row["Completeness"].strip()
        contamination = row["Contamination"].strip()

        if not completeness or not contamination:
            return "REVIEW_MISSING_METRICS"

        completeness = float(completeness)
        contamination = float(contamination)

        problems = []

        if completeness < self.completeness_threshold:
            problems.append("LOW_COMPLETENESS")

        if contamination > self.contamination_threshold:
            problems.append("HIGH_CONTAMINATION")

        if problems:
            return ";".join(problems)

        return "PASS"

    def run(self):

        rows = self.load_data()
        counts = Counter()

        for row in rows:
            row["Quality_status"] = self.evaluate(row)
            counts[row["Quality_status"]] += 1

        self.output_dir.mkdir(
            parents=True, exist_ok=True
        )

        all_file = self.output_dir / "ecoli_quality_screen.tsv"
        pass_file = self.output_dir / "ecoli_quality_pass.tsv"

        fields = list(rows[0].keys())

        for output_file, selected in [
            (all_file, rows),
            (
                pass_file,
                [r for r in rows if r["Quality_status"] == "PASS"]
            )
        ]:
            with output_file.open(
                "w", newline="", encoding="utf-8"
            ) as file:

                writer = csv.DictWriter(
                    file,
                    fieldnames=fields,
                    delimiter="\t"
                )

                writer.writeheader()
                writer.writerows(selected)

        print("GENOME QUALITY SCREEN")
        print("-------------------------")
        print("Total genomes:", len(rows))

        for status, count in sorted(counts.items()):
            print(f"{status}: {count}")

        print("\nFiles saved:")
        print(all_file)
        print(pass_file)


if __name__ == "__main__":

    screen = GenomeQualityScreen(
        input_file="results/metrics/ecoli_selection_candidates.tsv",
        output_dir="results/metrics"
    )

    screen.run()

