
import csv
from pathlib import Path


class GenomeSelectionData:
    """Combine genome clusters with NCBI assembly metadata."""

    def __init__(self):
        self.cluster_file = Path(
            "results/metrics/ecoli_cluster_assignments.tsv"
        )
        self.quality_file = Path(
            "data/metadata/ecoli_candidates_100.tsv"
        )
        self.sample_file = Path(
            "data/metadata/ecoli_sample_info.tsv"
        )
        self.output_file = Path(
            "results/metrics/ecoli_selection_candidates.tsv"
        )

    @staticmethod
    def load_tsv(path):
        with path.open(
            encoding="utf-8-sig", newline=""
        ) as file:
            return list(csv.reader(file, delimiter="\t"))

    def run(self):

        cluster_rows = self.load_tsv(self.cluster_file)
        quality_rows = self.load_tsv(self.quality_file)
        sample_rows = self.load_tsv(self.sample_file)

        clusters = {
            row[0]: row[2:]
            for row in cluster_rows[1:]
        }

        quality = {
            row[0]: row
            for row in quality_rows[1:]
        }

        samples = {
            row[0]: row
            for row in sample_rows[1:]
        }

        fields = [
            "Assembly",
            "Cluster_99_5",
            "Cluster_98_0",
            "Strain",
            "BioSample",
            "BioProject",
            "Assembly_level",
            "Genome_length",
            "Number_of_contigs",
            "GC_percent",
            "Completeness",
            "Contamination"
        ]

        self.output_file.parent.mkdir(
            parents=True, exist_ok=True
        )

        with self.output_file.open(
            "w", newline="", encoding="utf-8"
        ) as file:

            writer = csv.writer(file, delimiter="\t")
            writer.writerow(fields)

            for accession in sorted(clusters):

                q = quality.get(accession)
                s = samples.get(accession)

                if q is None:
                    print("Missing quality metadata:", accession)
                    continue

                writer.writerow([
                    accession,
                    clusters[accession][0],
                    clusters[accession][2],
                    q[3],
                    s[4] if s else "",
                    s[5] if s else "",
                    q[5],
                    q[8],
                    q[9],
                    q[10],
                    q[11],
                    q[12]
                ])

        print("Genome selection table created.")
        print("Genomes included:", len(clusters))
        print("Output:", self.output_file)


if __name__ == "__main__":
    GenomeSelectionData().run()
