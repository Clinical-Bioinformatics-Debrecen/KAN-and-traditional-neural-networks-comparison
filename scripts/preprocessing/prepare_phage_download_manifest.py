#!/usr/bin/env python3
"""Generate the deduplicated phage download manifest from the vOTU mapping."""

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

DEFAULT_MAPPING = Path(
    "data/metadata/phages/phage_representatives_votu_mapping.tsv"
)

DEFAULT_OUTPUT = Path(
    "data/metadata/phages/phage_download_manifest.tsv"
)

FIELDS = [
    "Phage_ID",
    "accession",
    "dataset",
    "length_bp",
    "quality",
]

REQUIRED_MAPPING_FIELDS = {
    "Phage_ID",
    "accession",
    "dataset",
    "selected_length_bp",
    "checkv_quality",
    "length_match",
}


def read_tsv(path):
    if not path.is_file():
        raise FileNotFoundError(f"Input file not found: {path}")

    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if not reader.fieldnames:
            raise ValueError(f"Missing TSV header: {path}")

        return list(reader), set(reader.fieldnames)


def build_manifest(mapping_rows, mapping_fields, expected_records):
    missing = REQUIRED_MAPPING_FIELDS - mapping_fields

    if missing:
        raise ValueError(
            f"Missing mapping columns: {sorted(missing)}"
        )

    groups = defaultdict(list)

    for line_number, row in enumerate(mapping_rows, start=2):
        phage_id = (row.get("Phage_ID") or "").strip()

        if not phage_id:
            raise ValueError(
                f"Empty Phage_ID at mapping line {line_number}"
            )

        groups[phage_id].append(row)

    if expected_records and len(groups) != expected_records:
        raise ValueError(
            f"Expected {expected_records} unique phages, "
            f"found {len(groups)}"
        )

    manifest_rows = []
    warnings = []

    for phage_id, rows in groups.items():

        accessions = {
            (row.get("accession") or "").strip()
            for row in rows
        }

        lengths = {
            (row.get("selected_length_bp") or "").strip()
            for row in rows
        }

        qualities = {
            (row.get("checkv_quality") or "").strip()
            for row in rows
        }

        datasets = sorted({
            (row.get("dataset") or "").strip()
            for row in rows
            if (row.get("dataset") or "").strip()
        })

        length_statuses = {
            (row.get("length_match") or "").strip().upper()
            for row in rows
        }

        if len(accessions) != 1 or "" in accessions:
            raise ValueError(
                f"Conflicting or missing accession: {phage_id}"
            )

        if len(lengths) != 1 or "" in lengths:
            raise ValueError(
                f"Conflicting or missing sequence lengths: {phage_id}"
            )

        try:
            length = int(next(iter(lengths)))
        except ValueError as error:
            raise ValueError(
                f"Invalid sequence length: {phage_id}"
            ) from error

        if length <= 0:
            raise ValueError(
                f"Non-positive sequence length: {phage_id}"
            )

        if len(qualities) != 1 or "" in qualities:
            raise ValueError(
                f"Conflicting or missing quality values: {phage_id}"
            )

        if not datasets:
            raise ValueError(
                f"Missing dataset information: {phage_id}"
            )

        if "NO" in length_statuses:
            raise ValueError(
                f"Length mismatch in mapping: {phage_id}"
            )

        unknown_statuses = length_statuses - {
            "YES", "NOT_CHECKED", ""
        }

        if unknown_statuses:
            raise ValueError(
                f"Unknown length-match status for {phage_id}: "
                f"{sorted(unknown_statuses)}"
            )

        if "NOT_CHECKED" in length_statuses or "" in length_statuses:
            warnings.append(
                f"Length comparison not checked: {phage_id}"
            )

        manifest_rows.append({
            "Phage_ID": phage_id,
            "accession": next(iter(accessions)),
            "dataset": ";".join(datasets),
            "length_bp": str(length),
            "quality": next(iter(qualities)),
        })

    # The downloader requires unique accessions.
    accession_index = {}

    for row in manifest_rows:
        accession = row["accession"]
        phage_id = row["Phage_ID"]

        if accession in accession_index:
            raise ValueError(
                f"Duplicate accession assigned to different phages: "
                f"{accession}"
            )

        accession_index[accession] = phage_id

    return manifest_rows, warnings


def read_existing_manifest(path):
    if not path.is_file():
        raise FileNotFoundError(
            f"Existing manifest not found: {path}"
        )

    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if not reader.fieldnames or not set(FIELDS).issubset(reader.fieldnames):
            raise ValueError("Existing manifest has missing columns.")

        rows = list(reader)

    result = {}

    for row in rows:
        phage_id = (row.get("Phage_ID") or "").strip()
        if not phage_id or phage_id in result:
            raise ValueError(
                f"Empty or duplicate Phage_ID in existing manifest: "
                f"{phage_id}"
            )
        result[phage_id] = {
            field: (row.get(field) or "").strip()
            for field in FIELDS
        }

    return result


def check_existing(path, generated):
    existing = read_existing_manifest(path)

    generated_index = {
        row["Phage_ID"]: row
        for row in generated
    }

    differences = []

    for phage_id in sorted(set(generated_index) | set(existing)):
        if phage_id not in generated_index:
            differences.append(f"Extra existing record: {phage_id}")
            continue

        if phage_id not in existing:
            differences.append(f"Missing existing record: {phage_id}")
            continue

        for field in FIELDS:
            new_value = str(generated_index[phage_id][field]).strip()
            old_value = existing[phage_id][field]

            if new_value != old_value:
                differences.append(
                    f"{phage_id} | {field}: "
                    f"existing={old_value!r}, generated={new_value!r}"
                )

    if differences:
        print("Manifest comparison FAILED.")
        for difference in differences:
            print("  ", difference)
        return False

    print("Manifest comparison PASSED.")
    print("All generated records match the existing manifest.")
    return True


def write_manifest(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)

    temporary_path = path.with_suffix(path.suffix + ".tmp")

    try:
        with temporary_path.open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=FIELDS,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(rows)

        temporary_path.replace(path)

    except Exception:
        temporary_path.unlink(missing_ok=True)
        raise


def main():
    parser = argparse.ArgumentParser(
        description="Generate the deduplicated phage download manifest."
    )

    parser.add_argument(
        "--mapping",
        type=Path,
        default=DEFAULT_MAPPING,
        help="Input vOTU mapping TSV."
    )

    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
        help="Output download manifest TSV."
    )

    parser.add_argument(
        "--expected-records",
        type=int,
        default=70,
        help="Expected number of unique phages; use 0 to disable."
    )

    parser.add_argument(
        "--check",
        action="store_true",
        help="Compare generated records with the existing manifest "
             "without modifying any files."
    )

    args = parser.parse_args()

    if args.expected_records < 0:
        parser.error("--expected-records cannot be negative.")

    mapping_rows, mapping_fields = read_tsv(args.mapping)

    generated, warnings = build_manifest(
        mapping_rows,
        mapping_fields,
        args.expected_records
    )

    print("PHAGE DOWNLOAD MANIFEST")
    print("=" * 60)
    print("Mapping rows:", len(mapping_rows))
    print("Unique phages:", len(generated))
    print("Warnings:", len(warnings))

    for warning in warnings:
        print("WARNING:", warning)

    if args.check:
        if not check_existing(args.output, generated):
            return 1

        print("\nCheck completed. No files modified.")
        return 0

    write_manifest(args.output, generated)

    print("\nManifest successfully generated:")
    print(args.output)
    print("Records written:", len(generated))

    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(1)
