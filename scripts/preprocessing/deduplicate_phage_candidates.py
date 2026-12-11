#!/usr/bin/env python3
"""Deduplicate PhageScope candidates by (Target_species, Phage_ID).

The input candidate table keeps all source-level rows. This script creates a
one-row-per-phage-and-target-species table while preserving source provenance
and conflicting annotations in explicit columns/review reports.

It does not modify the input file and does not collapse a Phage_ID across
multiple target host species.
"""

from __future__ import annotations

import argparse
import csv
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Set, Tuple


REQUIRED_COLUMNS = {
    "Phage_ID",
    "Target_species",
    "Length",
    "GC_content",
    "Taxonomy",
    "Completeness",
    "Host",
    "Lifestyle",
    "Cluster",
    "Subcluster",
    "Phage_source",
}

# Higher value means preferred if multiple quality annotations exist.
QUALITY_RANK = {
    "Complete": 2,
    "High-quality": 1,
}

GROUP_FIELDS = [
    "Length",
    "GC_content",
    "Taxonomy",
    "Completeness",
    "Host",
    "Lifestyle",
    "Cluster",
    "Subcluster",
    "Phage_source",
    "Host_match_type",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Collapse repeated PhageScope source rows by Target_species + Phage_ID, "
            "while preserving provenance and annotation conflicts."
        )
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("data/metadata/phages/phage_candidates_7species.tsv"),
        help="Filtered candidate TSV produced by filter_phage_metadata.py",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("data/metadata/phages"),
        help="Directory for deduplicated outputs",
    )
    return parser.parse_args()


def clean(value: object) -> str:
    return " ".join(str(value or "").strip().split())


def unique_values(rows: List[Dict[str, str]], column: str) -> List[str]:
    return sorted({clean(row.get(column)) for row in rows if clean(row.get(column))})


def joined(values: List[str]) -> str:
    return " | ".join(values) if values else "(empty)"


def numeric_values(rows: List[Dict[str, str]], column: str) -> List[float]:
    values: List[float] = []
    for row in rows:
        raw = clean(row.get(column))
        if not raw:
            continue
        try:
            values.append(float(raw))
        except ValueError:
            continue
    return values


def quality_best(values: List[str]) -> str:
    accepted = [value for value in values if value in QUALITY_RANK]
    if not accepted:
        return ""
    return max(accepted, key=lambda value: QUALITY_RANK[value])


def write_tsv(path: Path, fieldnames: List[str], rows: Iterable[Dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    args = parse_args()
    input_path = args.input
    output_dir = args.output_dir

    if not input_path.is_file():
        print(f"ERROR: Input file not found: {input_path}", file=sys.stderr)
        print("Run this script from the project root or use --input.", file=sys.stderr)
        return 1

    output_dir.mkdir(parents=True, exist_ok=True)

    groups: Dict[Tuple[str, str], List[Dict[str, str]]] = defaultdict(list)
    phage_to_species: Dict[str, Set[str]] = defaultdict(set)
    input_rows = 0
    skipped_empty_key = 0

    with input_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            print("ERROR: Input TSV has no header.", file=sys.stderr)
            return 1

        missing = REQUIRED_COLUMNS - set(reader.fieldnames)
        if missing:
            print(
                "ERROR: Missing required columns: " + ", ".join(sorted(missing)),
                file=sys.stderr,
            )
            print("Found: " + ", ".join(reader.fieldnames), file=sys.stderr)
            return 1

        input_fields = list(reader.fieldnames)
        for row in reader:
            input_rows += 1
            phage_id = clean(row.get("Phage_ID"))
            species = clean(row.get("Target_species"))
            if not phage_id or not species:
                skipped_empty_key += 1
                continue
            groups[(species, phage_id)].append(row)
            phage_to_species[phage_id].add(species)

    # Mark IDs assigned to more than one target species. Keep one row per
    # species+ID but flag these cases for manual review.
    cross_host_ids = {
        phage_id: sorted(species_set)
        for phage_id, species_set in phage_to_species.items()
        if len(species_set) > 1
    }

    deduplicated_rows: List[Dict[str, str]] = []
    duplicate_resolution_rows: List[Dict[str, str]] = []
    conflict_rows: List[Dict[str, str]] = []
    cross_host_review_rows: List[Dict[str, str]] = []

    conflict_counts = Counter()
    group_size_counts = Counter()
    quality_best_counts = Counter()
    source_combination_counts = Counter()
    collapsed_extra_rows = 0

    for (species, phage_id), rows in sorted(groups.items()):
        rows = sorted(
            rows,
            key=lambda row: (
                -QUALITY_RANK.get(clean(row.get("Completeness")), 0),
                clean(row.get("Phage_source")),
            ),
        )
        n = len(rows)
        group_size_counts[n] += 1
        collapsed_extra_rows += n - 1

        sources = unique_values(rows, "Phage_source")
        qualities = unique_values(rows, "Completeness")
        lifestyles = unique_values(rows, "Lifestyle")
        hosts = unique_values(rows, "Host")
        taxonomies = unique_values(rows, "Taxonomy")
        clusters = unique_values(rows, "Cluster")
        subclusters = unique_values(rows, "Subcluster")
        host_match_types = unique_values(rows, "Host_match_type")
        lengths = unique_values(rows, "Length")
        gc_raw = unique_values(rows, "GC_content")
        gc_numeric = numeric_values(rows, "GC_content")

        best_quality = quality_best(qualities)
        quality_best_counts[best_quality or "(empty)"] += 1
        source_combination_counts[joined(sources)] += 1

        flags: List[str] = []
        if len(lifestyles) > 1:
            flags.append("CONFLICT_LIFESTYLE")
            conflict_counts["Lifestyle"] += 1
        if len(taxonomies) > 1:
            flags.append("MULTIPLE_TAXONOMY_ANNOTATIONS")
            conflict_counts["Taxonomy"] += 1
        if len(hosts) > 1:
            flags.append("HOST_LABEL_VARIATION")
            conflict_counts["Host"] += 1
        if len(qualities) > 1:
            flags.append("CONFLICT_COMPLETENESS")
            conflict_counts["Completeness"] += 1
        if len(lengths) > 1:
            flags.append("CONFLICT_LENGTH")
            conflict_counts["Length"] += 1
        if len(clusters) > 1:
            flags.append("CONFLICT_CLUSTER")
            conflict_counts["Cluster"] += 1
        if len(subclusters) > 1:
            flags.append("CONFLICT_SUBCLUSTER")
            conflict_counts["Subcluster"] += 1

        # Small floating-point representation differences are normalized.
        gc_spread = (max(gc_numeric) - min(gc_numeric)) if len(gc_numeric) > 1 else 0.0
        if gc_spread > 1e-6:
            flags.append("CONFLICT_GC_CONTENT")
            conflict_counts["GC_content"] += 1

        cross_host = phage_id in cross_host_ids
        if cross_host:
            flags.append("SAME_PHAGE_ID_MULTIPLE_TARGET_HOSTS")

        # These fields are consolidated only when the values agree. For
        # discrepancies, an explicit marker is used and all original values
        # are retained in *_values columns.
        if len(lengths) == 1:
            consolidated_length = lengths[0]
        else:
            consolidated_length = "MULTIPLE_VALUES" if lengths else ""

        if gc_numeric and gc_spread <= 1e-6:
            consolidated_gc = f"{statistics.median(gc_numeric):.6f}"
        elif gc_numeric:
            consolidated_gc = "MULTIPLE_VALUES"
        else:
            consolidated_gc = ""

        consolidated = {
            "Phage_ID": phage_id,
            "Target_species": species,
            "Length": consolidated_length,
            "GC_content": consolidated_gc,
            "Taxonomy": taxonomies[0] if len(taxonomies) == 1 else (
                "MULTIPLE_ANNOTATIONS" if taxonomies else ""
            ),
            "Completeness": best_quality,
            # Keep the species-level grouping used by the filter, while
            # preserving strain/subspecies labels below.
            "Host": species,
            "Lifestyle": lifestyles[0] if len(lifestyles) == 1 else (
                "CONFLICTING_ANNOTATIONS" if lifestyles else ""
            ),
            "Cluster": clusters[0] if len(clusters) == 1 else (
                "MULTIPLE_VALUES" if clusters else ""
            ),
            "Subcluster": subclusters[0] if len(subclusters) == 1 else (
                "MULTIPLE_VALUES" if subclusters else ""
            ),
            "Phage_sources": joined(sources),
            "Source_record_count": str(n),
            "Completeness_values": joined(qualities),
            "Host_values": joined(hosts),
            "Lifestyle_values": joined(lifestyles),
            "Taxonomy_values": joined(taxonomies),
            "Length_values": joined(lengths),
            "GC_content_values": joined(gc_raw),
            "Cluster_values": joined(clusters),
            "Subcluster_values": joined(subclusters),
            "Host_match_type_values": joined(host_match_types),
            "Cross_target_host_assignment": "YES" if cross_host else "NO",
            "Review_flags": " | ".join(flags) if flags else "NONE",
        }
        deduplicated_rows.append(consolidated)

        if n > 1:
            duplicate_resolution_rows.append(consolidated.copy())

        if flags:
            conflict_rows.append(consolidated.copy())

        if cross_host:
            cross_host_review_rows.append(
                {
                    "Phage_ID": phage_id,
                    "Target_species": species,
                    "All_target_species_for_Phage_ID": " | ".join(cross_host_ids[phage_id]),
                    "Source_record_count": str(n),
                    "Phage_sources": joined(sources),
                    "Completeness_values": joined(qualities),
                    "Lifestyle_values": joined(lifestyles),
                    "Review_flags": " | ".join(flags),
                }
            )

    dedup_fields = [
        "Phage_ID",
        "Target_species",
        "Length",
        "GC_content",
        "Taxonomy",
        "Completeness",
        "Host",
        "Lifestyle",
        "Cluster",
        "Subcluster",
        "Phage_sources",
        "Source_record_count",
        "Completeness_values",
        "Host_values",
        "Lifestyle_values",
        "Taxonomy_values",
        "Length_values",
        "GC_content_values",
        "Cluster_values",
        "Subcluster_values",
        "Host_match_type_values",
        "Cross_target_host_assignment",
        "Review_flags",
    ]

    dedup_path = output_dir / "phage_candidates_deduplicated_7species.tsv"
    write_tsv(dedup_path, dedup_fields, deduplicated_rows)

    duplicate_path = output_dir / "phage_duplicate_resolution.tsv"
    write_tsv(duplicate_path, dedup_fields, duplicate_resolution_rows)

    conflict_path = output_dir / "phage_annotation_conflicts.tsv"
    write_tsv(conflict_path, dedup_fields, conflict_rows)

    cross_host_path = output_dir / "phage_cross_target_host_review.tsv"
    write_tsv(
        cross_host_path,
        [
            "Phage_ID",
            "Target_species",
            "All_target_species_for_Phage_ID",
            "Source_record_count",
            "Phage_sources",
            "Completeness_values",
            "Lifestyle_values",
            "Review_flags",
        ],
        cross_host_review_rows,
    )

    # Species-level summary after collapsing repeated source records.
    summary_rows = []
    species_names = sorted({species for species, _ in groups})
    for species in species_names:
        species_group_items = [
            row for row in deduplicated_rows if row["Target_species"] == species
        ]
        source_counts = Counter()
        for row in species_group_items:
            for source in row["Phage_sources"].split(" | "):
                if source and source != "(empty)":
                    source_counts[source] += 1
        summary_rows.append(
            {
                "Target_species": species,
                "Candidate_source_rows": str(
                    sum(int(row["Source_record_count"]) for row in species_group_items)
                ),
                "Unique_Phage_ID_species_pairs": str(len(species_group_items)),
                "Rows_collapsed": str(
                    sum(int(row["Source_record_count"]) - 1 for row in species_group_items)
                ),
                "Unique_records_with_lifestyle_conflict": str(
                    sum("CONFLICT_LIFESTYLE" in row["Review_flags"] for row in species_group_items)
                ),
                "Unique_records_with_multiple_taxonomy_annotations": str(
                    sum("MULTIPLE_TAXONOMY_ANNOTATIONS" in row["Review_flags"] for row in species_group_items)
                ),
                "Unique_records_assigned_to_multiple_target_hosts": str(
                    sum(row["Cross_target_host_assignment"] == "YES" for row in species_group_items)
                ),
                "Most_common_sequence_sources": "; ".join(
                    f"{source}:{count}" for source, count in source_counts.most_common(5)
                ),
            }
        )

    summary_path = output_dir / "phage_deduplicated_summary.tsv"
    write_tsv(
        summary_path,
        [
            "Target_species",
            "Candidate_source_rows",
            "Unique_Phage_ID_species_pairs",
            "Rows_collapsed",
            "Unique_records_with_lifestyle_conflict",
            "Unique_records_with_multiple_taxonomy_annotations",
            "Unique_records_assigned_to_multiple_target_hosts",
            "Most_common_sequence_sources",
        ],
        summary_rows,
    )

    total_groups = len(groups)
    total_source_rows = sum(len(rows) for rows in groups.values())
    duplicate_groups = sum(1 for rows in groups.values() if len(rows) > 1)
    extra_rows = sum(len(rows) - 1 for rows in groups.values())

    report_lines = [
        "PhageScope duplicate-resolution report",
        "======================================",
        f"Input file: {input_path}",
        f"Input candidate records: {input_rows}",
        f"Records skipped due to missing key: {skipped_empty_key}",
        f"Unique Target_species + Phage_ID pairs: {total_groups}",
        f"Repeated Target_species + Phage_ID groups: {duplicate_groups}",
        f"Extra source rows collapsed: {extra_rows}",
        f"Deduplicated output rows: {len(deduplicated_rows)}",
        f"Phage_IDs assigned to multiple target species: {len(cross_host_ids)}",
        f"Rows flagged for any annotation review: {len(conflict_rows)}",
        "",
        "Duplicate group size distribution:",
        *[f"- {size} source rows: {count} groups" for size, count in sorted(group_size_counts.items())],
        "",
        "Annotation conflict summary among repeated groups:",
        *[f"- {column}: {count} groups" for column, count in sorted(conflict_counts.items())],
        "",
        "Quality resolution rule:",
        "- Complete is preferred over High-quality when source rows disagree.",
        "- All original quality annotations remain in Completeness_values.",
        "Lifestyle resolution rule:",
        "- If all source rows agree, the common value is retained in Lifestyle.",
        "- If source rows disagree, Lifestyle is set to CONFLICTING_ANNOTATIONS.",
        "- All source lifestyle annotations remain in Lifestyle_values.",
        "Source provenance rule:",
        "- Phage_sources contains all source labels observed for the Phage_ID + host pair.",
        "- The original uncollapsed candidate TSV is not modified.",
        "Host rule:",
        "- Deduplication key is Target_species + Phage_ID, not Phage_ID alone.",
        "- IDs assigned to multiple target species remain as separate rows and are flagged.",
        "- Host is normalized to Target_species; original labels remain in Host_values.",
        "GC rule:",
        "- GC values differing only by <= 1e-6 are represented by their median to six decimals.",
        "- Original GC strings remain in GC_content_values.",
        "",
        "Output files:",
        f"- {dedup_path}",
        f"- {duplicate_path}",
        f"- {conflict_path}",
        f"- {cross_host_path}",
        f"- {summary_path}",
    ]
    report_path = output_dir / "phage_deduplication_report.txt"
    report_path.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    print("\nPHAGESCOPE DUPLIKÁCIÓKEZELÉS BEFEJEZVE")
    print("=" * 65)
    print(f"Bemeneti rekordok: {input_rows:,}")
    print(f"Egyedi Phage_ID + gazdafaj párok: {total_groups:,}")
    print(f"Duplikált párok: {duplicate_groups:,}")
    print(f"Összevont többletrekordok: {extra_rows:,}")
    print(f"Kimeneti sorok: {len(deduplicated_rows):,}")
    print(f"Több célgazdához rendelt Phage_ID-k: {len(cross_host_ids):,}")
    print(f"Annotációs ellenőrzést igénylő egyedi rekordok: {len(conflict_rows):,}")
    print("\nAnnotációs eltérések:")
    for column, count in sorted(conflict_counts.items()):
        print(f"  {column}: {count:,}")
    print("\nFajonként:")
    for row in summary_rows:
        print(
            f"{row['Target_species']}: "
            f"{row['Unique_Phage_ID_species_pairs']} egyedi fág-gazda pár, "
            f"{row['Rows_collapsed']} összevont többletrekord"
        )
    print("\nKimeneti fájlok:")
    for path in [dedup_path, duplicate_path, conflict_path, cross_host_path, summary_path, report_path]:
        print(f"- {path}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
