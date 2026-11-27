
import csv
import json
import logging
import subprocess
import zipfile

from pathlib import Path


class GenomeDownloader:
    """Download and unpack genome assemblies from NCBI."""

    def __init__(self, output_dir):
        self.output_dir = Path(output_dir)

    def find_package_files(self, package_dir):
        """Locate genomic FASTA and sequence report files."""

        reports = list(package_dir.rglob("sequence_report.jsonl"))
        fastas = list(package_dir.rglob("*_genomic.fna"))

        if len(reports) != 1 or len(fastas) != 1:
            return None

        return reports[0], fastas[0]

    def download(self, accession):
        """Download an NCBI genome package."""

        assembly_dir = self.output_dir / accession
        package_dir = assembly_dir / "unpacked"
        zip_file = assembly_dir / f"{accession}.zip"

        assembly_dir.mkdir(parents=True, exist_ok=True)

        # Reuse an already extracted package if available.
        files = self.find_package_files(package_dir)

        if files:
            logging.info("Using existing package: %s", accession)
            return files

        command = [
            "datasets", "download", "genome", "accession",
            accession,
            "--include", "genome,seq-report",
            "--filename", str(zip_file),
            "--no-progressbar"
        ]

        logging.info("Downloading %s", accession)

        subprocess.run(command, check=True)

        if not zipfile.is_zipfile(zip_file):
            raise RuntimeError(f"Invalid ZIP package: {accession}")

        package_dir.mkdir(parents=True, exist_ok=True)

        with zipfile.ZipFile(zip_file, "r") as archive:
            archive.extractall(package_dir)

        files = self.find_package_files(package_dir)

        if not files:
            raise RuntimeError(
                f"Genome FASTA or sequence report missing: {accession}"
            )

        return files


class SequenceReportReader:
    """Identify chromosome sequences from the NCBI report."""

    def get_chromosomes(self, report_file):

        chromosomes = {}

        with open(report_file, "r", encoding="utf-8") as file:

            for line in file:
                record = json.loads(line)

                molecule_type = record.get(
                    "assignedMoleculeLocationType", ""
                )

                if molecule_type.lower() != "chromosome":
                    continue

                accession = (
                    record.get("refseqAccession")
                    or record.get("genbankAccession")
                )

                if accession:
                    chromosomes[accession] = int(record["length"])

        if not chromosomes:
            raise ValueError("No chromosome records found.")

        return chromosomes


class FastaChromosomeExtractor:
    """Extract chromosome sequences from a genomic FASTA file."""

    def extract(self, fasta_file, chromosomes, output_file):

        output_file = Path(output_file)
        output_file.parent.mkdir(parents=True, exist_ok=True)

        temp_file = output_file.with_suffix(
            output_file.suffix + ".tmp"
        )

        found = {}
        current_accession = None
        write_record = False
        current_length = 0

        try:
            with open(fasta_file, "r") as source, \
                    open(temp_file, "w") as output:

                for line in source:

                    if line.startswith(">"):

                        if write_record:
                            found[current_accession] = current_length

                        current_accession = line[1:].split()[0]
                        write_record = current_accession in chromosomes
                        current_length = 0

                    if write_record:
                        output.write(line)

                        if not line.startswith(">"):
                            current_length += len(line.strip())

                if write_record:
                    found[current_accession] = current_length

            missing = set(chromosomes) - set(found)

            if missing:
                raise ValueError(
                    f"Missing chromosome sequences: {sorted(missing)}"
                )

            for accession, expected_length in chromosomes.items():

                observed_length = found[accession]

                if observed_length != expected_length:
                    raise ValueError(
                        f"Length mismatch for {accession}: "
                        f"expected {expected_length}, "
                        f"observed {observed_length}"
                    )

            temp_file.replace(output_file)

        except Exception:
            temp_file.unlink(missing_ok=True)
            raise

        return found


class GenomePipeline:
    """Process multiple genome assemblies."""

    def __init__(self, accession_file):

        self.accession_file = Path(accession_file)

        self.downloader = GenomeDownloader(
            "data/raw/assemblies"
        )

        self.report_reader = SequenceReportReader()
        self.extractor = FastaChromosomeExtractor()

        self.output_dir = Path(
            "data/processed/chromosomes"
        )

    def load_accessions(self):

        with open(self.accession_file, "r") as file:

            accessions = [
                line.strip()
                for line in file
                if line.strip() and not line.startswith("#")
            ]

        if not accessions:
            raise ValueError("Accession list is empty.")

        return accessions

    def run(self):

        accessions = self.load_accessions()
        summary = []

        for accession in accessions:

            logging.info("Processing %s", accession)

            try:
                report_file, fasta_file = (
                    self.downloader.download(accession)
                )

                chromosomes = (
                    self.report_reader.get_chromosomes(report_file)
                )

                output_file = (
                    self.output_dir / f"{accession}_chromosomes.fna"
                )

                extracted = self.extractor.extract(
                    fasta_file,
                    chromosomes,
                    output_file
                )

                for seq_accession, length in extracted.items():

                    summary.append([
                        accession,
                        seq_accession,
                        length,
                        "SUCCESS"
                    ])

                logging.info(
                    "%s: %d chromosome(s) extracted",
                    accession,
                    len(extracted)
                )

            except Exception as error:

                logging.exception(
                    "Failed to process %s", accession
                )

                summary.append([
                    accession,
                    "",
                    "",
                    f"ERROR: {error}"
                ])

        self.save_summary(summary)

    def save_summary(self, summary):

        summary_file = Path(
            "data/metadata/chromosome_extraction_summary.tsv"
        )

        summary_file.parent.mkdir(parents=True, exist_ok=True)

        with open(summary_file, "w", newline="") as file:

            writer = csv.writer(file, delimiter="\t")

            writer.writerow([
                "Assembly accession",
                "Chromosome accession",
                "Sequence length",
                "Status"
            ])

            writer.writerows(summary)

        logging.info("Summary saved to %s", summary_file)


if __name__ == "__main__":

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s"
    )

    pipeline = GenomePipeline(
        "data/metadata/ecoli_accessions_100.txt"
    )

    pipeline.run()
