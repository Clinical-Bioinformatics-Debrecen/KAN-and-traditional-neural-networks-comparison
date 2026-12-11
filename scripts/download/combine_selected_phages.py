#!/usr/bin/env python3
"""Validate and combine the selected phage FASTA records."""

import argparse
import csv
import os
import re
import sys
from pathlib import Path

DEFAULT_MANIFEST = Path(
    "data/metadata/phages/phage_download_manifest.tsv"
)

DEFAULT_FASTA_DIR = Path(
    "data/raw/phages/fasta"
)

DEFAULT_OUTPUT = Path(
    "data/processed/phages/phages_70.fasta"
)

VALID_BASES = re.compile(r"[ACGTRYSWKMBDHVN]+")

REQUIRED_COLUMNS = {
    "Phage_ID",
    "accession",
    "length_bp",
    "quality",
}


def safe_filename(value):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", value)


def load_manifest(path, expected_records):
    if not path.is_file():
        raise FileNotFoundError(f"Manifest not found: {path}")

    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if not reader.fieldnames:
            raise ValueError("Manifest has no header.")

        missing = REQUIRED_COLUMNS - set(reader.fieldnames)

        if missing:
            raise ValueError(
                f"Missing manifest columns: {sorted(missing)}"
            )

        records = list(reader)

    if expected_records and len(records) != expected_records:
        raise ValueError(
            f"Expected {expected_records} manifest records, "
            f"found {len(records)}."
        )

    seen_ids = set()
    seen_accessions = set()

    for row in records:
        phage_id = row["Phage_ID"].strip()
        accession = row["accession"].strip()

        if not phage_id or not accession:
            raise ValueError("Empty Phage_ID or accession.")

        if phage_id in seen_ids:
            raise ValueError(f"Duplicate Phage_ID: {phage_id}")

        if accession in seen_accessions:
            raise ValueError(f"Duplicate accession: {accession}")

        seen_ids.add(phage_id)
        seen_accessions.add(accession)

        try:
            length = int(row["length_bp"])
        except ValueError as error:
            raise ValueError(
                f"Invalid sequence length: {accession}"
            ) from error

        if length <= 0:
            raise ValueError(
                f"Non-positive sequence length: {accession}"
            )

        row["length_bp"] = length

    return records


def read_fasta(path):
    """Read FASTA records and reject malformed input."""

    records = []
    header = None
    sequence_parts = []

    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(sequence_parts)))

                header = line[1:].strip()
                sequence_parts = []

                if not header:
                    raise ValueError(
                        f"Empty FASTA header in {path}"
                    )

            else:
                if header is None:
                    raise ValueError(
                        f"Sequence before FASTA header in {path}, "
                        f"line {line_number}"
                    )

                sequence_parts.append(line)

    if header is not None:
        records.append((header, "".join(sequence_parts)))

    return records


def load_individual_fastas(records, fasta_dir):
    """Validate every individual FASTA against the manifest."""

    validated = []

    for index, row in enumerate(records, start=1):
        accession = row["accession"].strip()
        expected_length = row["length_bp"]

        fasta_path = (
            fasta_dir /
            (safe_filename(accession) + ".fasta")
        )

        if not fasta_path.is_file():
            raise FileNotFoundError(
                f"Missing FASTA for {accession}: {fasta_path}"
            )

        fasta_records = read_fasta(fasta_path)

        if len(fasta_records) != 1:
            raise ValueError(
                f"{accession}: expected exactly one FASTA record, "
                f"found {len(fasta_records)}."
            )

        header, sequence = fasta_records[0]

        header_accession = header.split()[0]

        if header_accession != accession:
            raise ValueError(
                f"Header mismatch for {accession}: {header}"
            )

        sequence = sequence.upper()

        if not sequence:
            raise ValueError(f"Empty sequence: {accession}")

        if len(sequence) != expected_length:
            raise ValueError(
                f"Length mismatch for {accession}: "
                f"expected {expected_length}, "
                f"observed {len(sequence)}."
            )

        if not VALID_BASES.fullmatch(sequence):
            raise ValueError(
                f"Invalid nucleotide symbols: {accession}"
            )

        validated.append({
            "accession": accession,
            "header": header,
            "sequence": sequence,
        })

        print(
            f"[{index}/{len(records)}] OK: "
            f"{accession} ({len(sequence)} bp)"
        )

    return validated


def compare_combined(output_path, expected):
    """Compare an existing combined FASTA with all source records."""

    if not output_path.is_file():
        raise FileNotFoundError(
            f"Combined FASTA not found: {output_path}"
        )

    actual = read_fasta(output_path)

    if len(actual) != len(expected):
        print(
            f"Record count mismatch: "
            f"expected {len(expected)}, found {len(actual)}"
        )
        return False

    differences = []

    for index, (actual_record, expected_record) in enumerate(
        zip(actual, expected), start=1
    ):
        actual_header, actual_sequence = actual_record

        if actual_header.split()[0] != expected_record["accession"]:
            differences.append(
                f"Record {index}: accession mismatch"
            )

        if actual_sequence.upper() != expected_record["sequence"]:
            differences.append(
                f"Record {index}: sequence mismatch"
            )

    if differences:
        for difference in differences:
            print("ERROR:", difference)
        return False

    print("Combined FASTA matches all individual FASTA files.")
    return True


def write_combined(output_path, expected):
    """Write atomically and validate before replacing the output."""

    output_path.parent.mkdir(parents=True, exist_ok=True)

    temporary_path = output_path.with_name(
        output_path.name + ".tmp"
    )

    try:
        with temporary_path.open("w", encoding="utf-8") as handle:
            for record in expected:
                handle.write(">" + record["header"] + "\n")

                sequence = record["sequence"]

                for start in range(0, len(sequence), 80):
                    handle.write(sequence[start:start + 80] + "\n")

        if not compare_combined(temporary_path, expected):
            raise ValueError(
                "Generated FASTA failed validation."
            )

        os.replace(temporary_path, output_path)

    except Exception:
        temporary_path.unlink(missing_ok=True)
        raise


def main():
    parser = argparse.ArgumentParser(
        description="Validate and combine selected phage FASTA records."
    )

    parser.add_argument(
        "--manifest",
        type=Path,
        default=DEFAULT_MANIFEST,
    )

    parser.add_argument(
        "--fasta-dir",
        type=Path,
        default=DEFAULT_FASTA_DIR,
    )

    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
    )

    parser.add_argument(
        "--expected-records",
        type=int,
        default=70,
    )

    mode = parser.add_mutually_exclusive_group()

    mode.add_argument(
        "--check",
        action="store_true",
        help="Validate the existing combined FASTA without modifying files.",
    )

    mode.add_argument(
        "--overwrite",
        action="store_true",
        help="Allow replacing an existing combined FASTA.",
    )

    args = parser.parse_args()

    if args.expected_records < 0:
        parser.error("--expected-records cannot be negative.")

    print("=" * 65)
    print("BACTERIOPHAGE FASTA VALIDATION AND COMBINATION")
    print("=" * 65)

    records = load_manifest(
        args.manifest,
        args.expected_records,
    )

    print("Manifest records:", len(records))

    expected = load_individual_fastas(
        records,
        args.fasta_dir,
    )

    print("\nValidated individual FASTA files:", len(expected))

    if args.check:
        success = compare_combined(args.output, expected)

        if not success:
            return 1

        print("\nCheck completed. No files modified.")
        return 0

    if args.output.exists() and not args.overwrite:
        print(
            "\nExisting output was not overwritten.",
            "\nUse --check to verify it, or --overwrite "
            "to regenerate it.",
            file=sys.stderr,
        )
        return 1

    write_combined(args.output, expected)

    print("\n" + "=" * 65)
    print("COMBINATION SUCCESSFUL")
    print("=" * 65)
    print("FASTA records:", len(expected))
    print("Output:", args.output)
    print(f"Output size: {args.output.stat().st_size / (1024 ** 2):.2f} MB")

    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        print(f"\nERROR: {error}", file=sys.stderr)
        raise SystemExit(1)
