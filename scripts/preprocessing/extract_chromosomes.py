
import csv
from pathlib import Path


class FastaExtractor:
    """Extract selected genomic sequences using an NCBI sequence report."""

    def __init__(self, fasta_file, report_file, output_file):
        self.fasta_file = Path(fasta_file)
        self.report_file = Path(report_file)
        self.output_file = Path(output_file)

    def get_chromosome_accessions(self):
        """Read chromosome accessions from the NCBI TSV report."""
        accessions = set()

        with self.report_file.open(
            "r", encoding="utf-8-sig", newline=""
        ) as file:
            reader = csv.DictReader(file, delimiter="\t")

            required = {"RefSeq seq accession", "Molecule type"}
            if not required.issubset(reader.fieldnames or []):
                raise ValueError("Required columns are missing from the report.")

            for row in reader:
                if row["Molecule type"].strip().lower() == "chromosome":
                    accession = row["RefSeq seq accession"].strip()
                    if accession:
                        accessions.add(accession)

        if not accessions:
            raise ValueError("No chromosome accessions found.")

        return accessions

    def extract(self):
        """Extract chromosome records from the input FASTA file."""
        accessions = self.get_chromosome_accessions()

        self.output_file.parent.mkdir(parents=True, exist_ok=True)

        extracted = set()
        write_record = False

        with self.fasta_file.open("r") as source, \
             self.output_file.open("w") as output:

            for line in source:
                if line.startswith(">"):
                    accession = line[1:].split()[0]
                    write_record = accession in accessions

                    if write_record:
                        extracted.add(accession)

                if write_record:
                    output.write(line)

        missing = accessions - extracted

        print(f"Chromosome accessions found: {len(accessions)}")
        print(f"Sequences extracted: {len(extracted)}")
        print(f"Missing sequences: {len(missing)}")

        if missing:
            print("Missing accessions:", ", ".join(sorted(missing)))

        if not extracted:
            raise RuntimeError("No chromosome sequences were extracted.")

        print(f"Output saved to: {self.output_file}")


if __name__ == "__main__":
    extractor = FastaExtractor(
        fasta_file=(
            "data/raw/test_assemblies/ecoli_test/"
            "ncbi_dataset/data/GCF_000784925.1/"
            "GCF_000784925.1_ASM78492v1_genomic.fna"
        ),
        report_file="data/metadata/ecoli_sequence_report.tsv",
        output_file="data/processed/test/ecoli_chromosome_auto.fna"
    )

    extractor.extract()
