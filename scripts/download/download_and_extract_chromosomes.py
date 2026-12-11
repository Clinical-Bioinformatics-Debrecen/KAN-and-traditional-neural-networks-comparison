#!/usr/bin/env python3

"""
Download NCBI genome assemblies and extract chromosome sequences.

Species-specific output directories are generated automatically.
"""

import argparse
import csv
import json
import logging
import re
import shutil
import subprocess
import zipfile

from pathlib import Path


class GenomeDownloader:
    """Download and unpack genome assemblies from NCBI."""

    def __init__(self, output_dir):
        self.output_dir = Path(output_dir)

    def find_package_files(self, package_dir):
        """Locate genomic FASTA and sequence report files."""

        package_dir = Path(package_dir)

        if not package_dir.exists():
            return None

        reports = sorted(
            package_dir.rglob("sequence_report.jsonl")
        )

        fastas = sorted(
            package_dir.rglob("*_genomic.fna")
        )

        if not reports and not fastas:
            return None

        if len(reports) != 1 or len(fastas) != 1:
            raise RuntimeError(
                "Expected exactly one sequence report and "
                f"one genomic FASTA in {package_dir}. "
                f"Found reports={len(reports)}, "
                f"fastas={len(fastas)}"
            )

        return reports[0], fastas[0]

    def download(self, accession):
        """Download or reuse an NCBI genome package."""

        assembly_dir = self.output_dir / accession
        package_dir = assembly_dir / "unpacked"
        zip_file = assembly_dir / f"{accession}.zip"

        assembly_dir.mkdir(
            parents=True,
            exist_ok=True
        )

        # Reuse an already extracted package.
        files = self.find_package_files(package_dir)

        if files:
            logging.info(
                "Using existing package: %s",
                accession
            )
            return files

        # Reuse a valid ZIP if one is already available.
        if zip_file.exists() and not zipfile.is_zipfile(zip_file):
            logging.warning(
                "Existing ZIP is invalid; downloading again: %s",
                accession
            )
            zip_file.unlink()

        if not zip_file.exists():

            command = [
                "datasets",
                "download",
                "genome",
                "accession",
                accession,
                "--include",
                "genome,seq-report",
                "--filename",
                str(zip_file),
                "--no-progressbar"
            ]

            logging.info(
                "Downloading %s",
                accession
            )

            subprocess.run(
                command,
                check=True
            )

        else:
            logging.info(
                "Reusing existing ZIP: %s",
                accession
            )

        if not zipfile.is_zipfile(zip_file):
            raise RuntimeError(
                f"Invalid ZIP package: {accession}"
            )

        # Extract into a clean package directory.
        if package_dir.exists():
            shutil.rmtree(package_dir)

        package_dir.mkdir(
            parents=True,
            exist_ok=True
        )

        with zipfile.ZipFile(zip_file, "r") as archive:

            # Prevent extraction outside the package directory.
            root = package_dir.resolve()

            for member in archive.infolist():
                destination = (
                    package_dir / member.filename
                ).resolve()

                if destination != root and root not in destination.parents:
                    raise RuntimeError(
                        f"Unsafe path in ZIP archive: {member.filename}"
                    )

            archive.extractall(package_dir)

        files = self.find_package_files(package_dir)

        if not files:
            raise RuntimeError(
                f"Genome FASTA or sequence report missing: {accession}"
            )

        return files


class SequenceReportReader:
    """Identify chromosome sequences from the NCBI sequence report."""

    def get_chromosomes(self, report_file):

        chromosomes = {}

        with open(
            report_file,
            "r",
            encoding="utf-8"
        ) as file:

            for line in file:

                if not line.strip():
                    continue

                record = json.loads(line)

                molecule_type = record.get(
                    "assignedMoleculeLocationType",
                    ""
                )

                if str(molecule_type).lower() != "chromosome":
                    continue

                accession = (
                    record.get("refseqAccession")
                    or record.get("genbankAccession")
                )

                if not accession:
                    continue

                length = int(record["length"])

                chromosomes[accession] = length

        if not chromosomes:
            raise ValueError(
                "No chromosome records found."
            )

        return chromosomes


class FastaChromosomeExtractor:
    """Extract chromosome sequences from genomic FASTA."""

    def extract(
        self,
        fasta_file,
        chromosomes,
        output_file
    ):

        output_file = Path(output_file)

        output_file.parent.mkdir(
            parents=True,
            exist_ok=True
        )

        temp_file = output_file.with_suffix(
            output_file.suffix + ".tmp"
        )

        found = {}

        current_accession = None
        write_record = False
        current_length = 0

        try:

            with open(
                fasta_file,
                "r",
                encoding="utf-8"
            ) as source, open(
                temp_file,
                "w",
                encoding="utf-8"
            ) as output:

                for line in source:

                    if line.startswith(">"):

                        # Finish the previous FASTA record.
                        if write_record:
                            found[current_accession] = current_length

                        header_fields = (
                            line[1:].strip().split()
                        )

                        current_accession = (
                            header_fields[0]
                            if header_fields
                            else None
                        )

                        write_record = (
                            current_accession in chromosomes
                        )

                        current_length = 0

                    if write_record:

                        output.write(line)

                        if not line.startswith(">"):
                            current_length += len(
                                line.strip()
                            )

                # Finish the final FASTA record.
                if write_record:
                    found[current_accession] = current_length

            # Check whether all reported chromosomes were extracted.
            missing = set(chromosomes) - set(found)

            if missing:
                raise ValueError(
                    "Missing chromosome sequences: "
                    f"{sorted(missing)}"
                )

            # Verify sequence lengths against the NCBI report.
            for accession, expected_length in chromosomes.items():

                observed_length = found[accession]

                if observed_length != expected_length:

                    raise ValueError(
                        f"Length mismatch for {accession}: "
                        f"expected {expected_length}, "
                        f"observed {observed_length}"
                    )

            # Replace output only after successful validation.
            temp_file.replace(output_file)

        except Exception:

            temp_file.unlink(missing_ok=True)
            raise

        return found


class GenomePipeline:
    """Process multiple genome assemblies for one species."""

    def __init__(
        self,
        accession_file,
        raw_dir,
        chromosome_dir,
        summary_file
    ):

        self.accession_file = Path(accession_file)

        self.downloader = GenomeDownloader(raw_dir)

        self.report_reader = SequenceReportReader()

        self.extractor = FastaChromosomeExtractor()

        self.output_dir = Path(chromosome_dir)

        self.summary_file = Path(summary_file)

    def load_accessions(self):
        """Load unique assembly accessions."""

        with open(
            self.accession_file,
            "r",
            encoding="utf-8"
        ) as file:

            accessions = [
                line.strip()
                for line in file
                if line.strip()
                and not line.strip().startswith("#")
            ]

        unique_accessions = list(dict.fromkeys(accessions))

        if not unique_accessions:
            raise ValueError(
                "Accession list is empty."
            )

        if len(accessions) != len(unique_accessions):
            logging.warning(
                "Duplicate accessions were removed: %d",
                len(accessions) - len(unique_accessions)
            )

        return unique_accessions

    def run(self):

        accessions = self.load_accessions()

        summary = []

        self.output_dir.mkdir(
            parents=True,
            exist_ok=True
        )

        logging.info(
            "Processing %d genome assemblies",
            len(accessions)
        )

        for accession in accessions:

            logging.info(
                "Processing %s",
                accession
            )

            try:

                # Download or reuse assembly package.
                report_file, fasta_file = (
                    self.downloader.download(accession)
                )

                # Identify chromosome accessions and lengths.
                chromosomes = (
                    self.report_reader.get_chromosomes(
                        report_file
                    )
                )

                # Extract only chromosome sequences.
                output_file = (
                    self.output_dir
                    / f"{accession}_chromosomes.fna"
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
                    "Failed to process %s",
                    accession
                )

                summary.append([
                    accession,
                    "",
                    "",
                    f"ERROR: {error}"
                ])

        self.save_summary(summary)

        successful = sum(
            1 for row in summary
            if row[3] == "SUCCESS"
        )

        failed = sum(
            1 for row in summary
            if row[3] != "SUCCESS"
        )

        logging.info(
            "Finished. Successful chromosome records: %d",
            successful
        )

        logging.info(
            "Failed assembly records: %d",
            failed
        )

        logging.info(
            "Summary saved to %s",
            self.summary_file
        )

        return failed

    def save_summary(self, summary):

        self.summary_file.parent.mkdir(
            parents=True,
            exist_ok=True
        )

        with open(
            self.summary_file,
            "w",
            encoding="utf-8",
            newline=""
        ) as file:

            writer = csv.writer(
                file,
                delimiter="\t",
                lineterminator="\n"
            )

            writer.writerow([
                "Assembly accession",
                "Chromosome accession",
                "Sequence length",
                "Status"
            ])

            writer.writerows(summary)


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Download NCBI genome assemblies "
            "and extract chromosome sequences."
        )
    )

    parser.add_argument(
        "--accessions",
        required=True,
        type=Path,
        help="Text file containing assembly accessions."
    )

    parser.add_argument(
        "--species",
        required=True,
        help="Species identifier, e.g. ecoli or efaecium."
    )

    parser.add_argument(
        "--raw-root",
        type=Path,
        default=Path("data/raw"),
        help="Root directory for downloaded assemblies."
    )

    parser.add_argument(
        "--chromosome-root",
        type=Path,
        default=Path("data/processed/chromosomes"),
        help="Root directory for extracted chromosomes."
    )

    parser.add_argument(
        "--metadata-dir",
        type=Path,
        default=Path("data/metadata"),
        help="Directory for extraction summaries."
    )

    args = parser.parse_args()

    # Restrict species identifiers to safe directory names.
    if not re.fullmatch(
        r"[a-z0-9][a-z0-9_-]*",
        args.species
    ):
        parser.error(
            "--species must contain only lowercase letters, "
            "numbers, underscores or hyphens."
        )

    if not args.accessions.is_file():
        parser.error(
            f"Accession file does not exist: {args.accessions}"
        )

    # Generate species-specific paths automatically.
    raw_dir = (
        args.raw_root
        / f"{args.species}_assemblies"
    )

    chromosome_dir = (
        args.chromosome_root
        / args.species
    )

    summary_file = (
        args.metadata_dir
        / f"{args.species}_chromosome_extraction_summary.tsv"
    )

    logging.info(
        "Species: %s",
        args.species
    )

    logging.info(
        "Raw directory: %s",
        raw_dir
    )

    logging.info(
        "Chromosome directory: %s",
        chromosome_dir
    )

    logging.info(
        "Summary file: %s",
        summary_file
    )

    pipeline = GenomePipeline(
        args.accessions,
        raw_dir,
        chromosome_dir,
        summary_file
    )

    failed = pipeline.run()

    if failed:
        logging.error(
            "Pipeline completed with %d failed assembly(ies).",
            failed
        )
        raise SystemExit(1)


if __name__ == "__main__":

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s"
    )

    main()
