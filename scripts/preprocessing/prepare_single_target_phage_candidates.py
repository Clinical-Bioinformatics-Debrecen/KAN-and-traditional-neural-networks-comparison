#!/usr/bin/env python3
"""Prepare phage candidates by setting multi-target-species IDs aside.

Input:
  - phage_candidates_deduplicated_7species.tsv
  - phage_cross_target_host_review.tsv

The script does not delete or overwrite the inputs. Every Phage_ID assigned to
more than one target species is excluded from the species-specific candidate
pool and preserved in a separate review table. Remaining annotation conflicts
are retained and flagged; this script does not silently resolve them.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Set


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Set phage IDs assigned to multiple target hosts aside and create "
            "a conservative single-target-species candidate table."
        )
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("data/metadata/phages/phage_candidates_deduplicated_7species.tsv"),
        help="One-row-per-Phage_ID-and-target-species table.",
    )
    parser.add_argument(
        "--cross-host",
        type=Path,
        default=Path("data/metadata/phages/phage_cross_target_host_review.tsv"),
        help="Cross-target host review table produced by deduplicate_phage_candidates.py.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("data/metadata/phages"),
        help="Output directory.",
    )
    return parser.parse_args()


def read_tsv(path: Path) -> tuple[List[str], List[Dict[str, str]]]:
    if not path.is_file():
        raise FileNotFoundError(f"Input file not found: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"TSV has no header: {path}")
        return list(reader.fieldnames), list(reader)


def write_tsv(path: Path, fields: List[str], rows: Iterable[Dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def clean(value: object) -> str:
    return " ".join(str(value or "").strip().split())


def main() -> int:
    args = parse_args()
    try:
        fields, candidates = read_tsv(args.input)
        cross_fields, cross_rows = read_tsv(args.cross_host)
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    required_candidate = {"Phage_ID", "Target_species", "Cross_target_host_assignment", "Review_flags"}
    required_cross = {"Phage_ID", "Target_species", "All_target_species_for_Phage_ID"}
    missing_candidate = required_candidate - set(fields)
    missing_cross = required_cross - set(cross_fields)
    if missing_candidate or missing_cross:
        if missing_candidate:
            print("Missing columns in candidate TSV: " + ", ".join(sorted(missing_candidate)), file=sys.stderr)
        if missing_cross:
            print("Missing columns in cross-host TSV: " + ", ".join(sorted(missing_cross)), file=sys.stderr)
        return 1

    # Build the set of globally multi-host Phage_IDs using both the cross-host
    # review file and the flag in the deduplicated candidate table.
    multi_host_ids: Set[str] = {
        clean(row.get("Phage_ID"))
        for row in cross_rows
        if clean(row.get("Phage_ID"))
    }
    multi_host_ids.update(
        clean(row.get("Phage_ID"))
        for row in candidates
        if clean(row.get("Cross_target_host_assignment")).upper() == "YES"
    )

    review_species: Dict[str, Set[str]] = defaultdict(set)
    for row in cross_rows:
        phage_id = clean(row.get("Phage_ID"))
        species = clean(row.get("Target_species"))
        all_species = [x.strip() for x in clean(row.get("All_target_species_for_Phage_ID")).split("|") if x.strip()]
        if phage_id:
            review_species[phage_id].update(all_species)
            if species:
                review_species[phage_id].add(species)

    single_host_rows: List[Dict[str, str]] = []
    excluded_rows: List[Dict[str, str]] = []
    annotation_review_rows: List[Dict[str, str]] = []
    species_counts = Counter()
    species_sources = defaultdict(Counter)
    species_review_flags = defaultdict(Counter)

    for row in candidates:
        phage_id = clean(row.get("Phage_ID"))
        species = clean(row.get("Target_species"))
        row_out = dict(row)
        if phage_id in multi_host_ids:
            excluded_rows.append(row_out)
            continue

        single_host_rows.append(row_out)
        species_counts[species] += 1

        source_list = [x.strip() for x in clean(row.get("Phage_sources")).split("|") if x.strip() and x.strip() != "(empty)"]
        for source in source_list:
            species_sources[species][source] += 1

        flags = clean(row.get("Review_flags"))
        if flags and flags != "NONE":
            annotation_review_rows.append(row_out)
            for flag in flags.split("|"):
                flag = flag.strip()
                if flag:
                    species_review_flags[species][flag] += 1

    # Defensive validation: no multi-host ID may remain in the main pool.
    remaining_multi = sorted({clean(r.get("Phage_ID")) for r in single_host_rows} & multi_host_ids)
    if remaining_multi:
        print("ERROR: multi-host IDs remain in the candidate pool.", file=sys.stderr)
        return 1

    args.output_dir.mkdir(parents=True, exist_ok=True)
    status_field = "Host_assignment_status"
    output_fields = fields + ([status_field] if status_field not in fields else [])

    for row in single_host_rows:
        row[status_field] = "SINGLE_TARGET_SPECIES_IN_PROJECT"
    for row in excluded_rows:
        row[status_field] = "MULTIPLE_TARGET_SPECIES_SET_ASIDE"

    single_path = args.output_dir / "phage_candidates_single_target_7species.tsv"
    excluded_path = args.output_dir / "phage_candidates_multi_target_excluded.tsv"
    annotation_path = args.output_dir / "phage_single_target_annotation_review.tsv"
    summary_path = args.output_dir / "phage_single_target_summary.tsv"
    report_path = args.output_dir / "phage_single_target_preparation_report.txt"

    write_tsv(single_path, output_fields, single_host_rows)
    write_tsv(excluded_path, output_fields, excluded_rows)
    write_tsv(annotation_path, output_fields, annotation_review_rows)

    summary_rows = []
    all_species = sorted(set(species_counts) | set(species_sources))
    for species in all_species:
        summary_rows.append({
            "Target_species": species,
            "Single_host_unique_phage_candidates": str(species_counts[species]),
            "Most_common_sequence_sources": "; ".join(
                f"{source}:{count}" for source, count in species_sources[species].most_common(8)
            ),
            "Annotation_review_records": str(sum(
                1 for row in annotation_review_rows if clean(row.get("Target_species")) == species
            )),
        })
    write_tsv(
        summary_path,
        ["Target_species", "Single_host_unique_phage_candidates", "Most_common_sequence_sources", "Annotation_review_records"],
        summary_rows,
    )

    cross_host_ids_count = len(multi_host_ids)
    cross_host_mappings = len(excluded_rows)
    report_lines = [
        "PhageScope single-target-species candidate preparation report",
        "===================================================",
        f"Input deduplicated rows: {len(candidates)}",
        f"Unique Phage_IDs flagged for multiple target hosts: {cross_host_ids_count}",
        f"Target-species rows set aside: {cross_host_mappings}",
        f"Single-target-species candidate rows retained: {len(single_host_rows)}",
        f"Single-host rows with other annotation review flags retained: {len(annotation_review_rows)}",
        "",
        "Handling policy:",
        "- A Phage_ID assigned to multiple target species is set aside from the species-specific pool.",
        "- Those records are preserved in phage_candidates_multi_target_excluded.tsv.",
        "- Other annotation conflicts are not silently resolved or deleted; they remain flagged.",
        "- Original source labels and annotation-value columns are preserved.",
        "- The input tables are not modified.",
        "",
        "Cross-host assignments by unique Phage_ID:",
    ]
    for phage_id in sorted(multi_host_ids):
        hosts = sorted(review_species.get(phage_id, set()))
        report_lines.append(f"- {phage_id}: {' | '.join(hosts) if hosts else 'host list unavailable'}")
    report_lines.extend([
        "",
        "Output files:",
        f"- {single_path}",
        f"- {excluded_path}",
        f"- {annotation_path}",
        f"- {summary_path}",
    ])
    report_path.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    print("\nPHAGESCOPE TÖBB CÉLFAJHOZ RENDELT REKORDOK ELKÜLÖNÍTÉSE BEFEJEZVE")
    print("=" * 68)
    print(f"Bemeneti egyedi Phage_ID + gazdafaj rekordok: {len(candidates):,}")
    print(f"Több célgazdához rendelt egyedi Phage_ID-k: {cross_host_ids_count:,}")
    print(f"Elkülönített fág–gazda rekordok: {cross_host_mappings:,}")
    print(f"Megmaradó egy célfajhoz rendelt jelöltrekordok: {len(single_host_rows):,}")
    print(f"Egyéb annotációs jelzéssel megtartott rekordok: {len(annotation_review_rows):,}")
    print("\nFajonként:")
    for row in summary_rows:
        print(f"{row['Target_species']}: {row['Single_host_unique_phage_candidates']} egygazdás jelölt")
    print("\nKimeneti fájlok:")
    for path in [single_path, excluded_path, annotation_path, summary_path, report_path]:
        print(f"- {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
