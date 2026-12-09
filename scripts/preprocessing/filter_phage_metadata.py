#!/usr/bin/env python3
"""Filter PhageScope metadata to the seven bacterial host species in the project.

Input (default):  data/raw/phages/all_phage_meta_data_v2.tsv
Outputs (default): data/metadata/phages/

The script intentionally preserves repeated Phage_ID records. The same phage
may occur in more than one source and may have differing host/lifestyle labels.
Those cases are reported separately for review instead of being silently
collapsed into one record.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple


TARGET_SPECIES = [
    "Escherichia coli",
    "Enterococcus faecium",
    "Staphylococcus aureus",
    "Klebsiella pneumoniae",
    "Acinetobacter baumannii",
    "Pseudomonas aeruginosa",
    "Enterobacter cloacae",
]

ACCEPTED_QUALITIES = {"Complete", "High-quality"}
REQUIRED_COLUMNS = {
    "Phage_ID",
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

# A suffix such as a strain or isolate name is allowed after the binomial name.
# Generic taxonomic labels and explicitly multi-host entries are not assigned
# to a species automatically.
GENERIC_SUFFIXES = ("complex", "sp.", "spp.", "species", "group")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Filter PhageScope metadata for the project's seven host species."
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("data/raw/phages/all_phage_meta_data_v2.tsv"),
        help="Input PhageScope TSV (default: data/raw/phages/all_phage_meta_data_v2.tsv)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("data/metadata/phages"),
        help="Output directory (default: data/metadata/phages)",
    )
    return parser.parse_args()


def mentioned_target_species(host_value: str) -> List[str]:
    """Find target binomial names mentioned anywhere in a possibly multi-host label."""
    host = " ".join((host_value or "").strip().split())
    found = []
    host_folded = host.casefold()
    for species in TARGET_SPECIES:
        # A boundary after the binomial prevents partial-name matches.
        pattern = re.compile(re.escape(species) + r"(?=$|[\s(;,|])", re.IGNORECASE)
        if pattern.search(host_folded):
            found.append(species)
    return found


def match_host(host_value: str) -> Tuple[Optional[str], str]:
    """Return (target species, match type), or (None, reason)."""
    host = " ".join((host_value or "").strip().split())
    if not host:
        return None, "missing_host"

    # Do not silently assign a record that lists several hosts. Keep records
    # mentioning a target host in a separate review file.
    if (
        ";" in host
        or "|" in host
        or re.search(r"\s+(?:or|and)\s+", host, flags=re.IGNORECASE)
    ):
        if mentioned_target_species(host):
            return None, "multiple_hosts_target_relevant"
        return None, "multiple_hosts_other"

    host_folded = host.casefold()

    for species in TARGET_SPECIES:
        species_folded = species.casefold()

        if host_folded == species_folded:
            return species, "exact_species_name"

        if host_folded.startswith(species_folded):
            remainder = host[len(species):]
            # Require a boundary after the species binomial.
            if not remainder or remainder[0] not in " (\t":
                continue

            suffix = remainder.strip().casefold()
            if any(suffix.startswith(label) for label in GENERIC_SUFFIXES):
                return None, "ambiguous_taxonomic_label"

            return species, "strain_or_subspecies_suffix"

    return None, "not_one_of_target_species"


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
        print(
            "Run this script from the project root, or provide --input.",
            file=sys.stderr,
        )
        return 1

    output_dir.mkdir(parents=True, exist_ok=True)

    total_rows = 0
    blank_id_rows = 0
    matched_target_rows = Counter()
    quality_counts = defaultdict(Counter)
    candidate_rows = []
    pair_info = defaultdict(
        lambda: {
            "records": 0,
            "hosts": set(),
            "qualities": set(),
            "lifestyles": set(),
            "sources": set(),
            "clusters": set(),
            "subclusters": set(),
        }
    )
    phage_to_target_species = defaultdict(set)
    skipped_reasons = Counter()
    ambiguous_target_rows = []
    candidate_source_counts = Counter()

    with input_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            print("ERROR: The input file has no header.", file=sys.stderr)
            return 1

        missing_columns = REQUIRED_COLUMNS - set(reader.fieldnames)
        if missing_columns:
            print(
                "ERROR: Missing required TSV columns: "
                + ", ".join(sorted(missing_columns)),
                file=sys.stderr,
            )
            print("Found columns: " + ", ".join(reader.fieldnames), file=sys.stderr)
            return 1

        original_fields = list(reader.fieldnames)

        for row in reader:
            total_rows += 1
            phage_id = (row.get("Phage_ID") or "").strip()
            if not phage_id:
                blank_id_rows += 1
                continue

            host = (row.get("Host") or "").strip()
            target_species, match_type = match_host(host)
            if target_species is None:
                skipped_reasons[match_type] += 1
                if match_type == "multiple_hosts_target_relevant":
                    ambiguous_row = dict(row)
                    ambiguous_row["Potential_target_species"] = " | ".join(
                        mentioned_target_species(host)
                    )
                    ambiguous_target_rows.append(ambiguous_row)
                continue

            matched_target_rows[target_species] += 1
            quality = (row.get("Completeness") or "").strip()
            quality_counts[target_species][quality or "(empty)"] += 1

            if quality not in ACCEPTED_QUALITIES:
                continue

            # Retain all source rows, including repeated Phage_IDs. The
            # duplicate reports below allow later review without data loss.
            candidate = dict(row)
            candidate["Target_species"] = target_species
            candidate["Host_match_type"] = match_type
            candidate_rows.append(candidate)

            candidate_source_counts[(target_species, row.get("Phage_source", "").strip() or "(empty)")] += 1

            info = pair_info[(target_species, phage_id)]
            info["records"] += 1
            info["hosts"].add(host)
            info["qualities"].add(quality)
            info["lifestyles"].add((row.get("Lifestyle") or "").strip() or "(empty)")
            info["sources"].add((row.get("Phage_source") or "").strip() or "(empty)")
            info["clusters"].add((row.get("Cluster") or "").strip() or "(empty)")
            info["subclusters"].add((row.get("Subcluster") or "").strip() or "(empty)")
            phage_to_target_species[phage_id].add(target_species)

    candidate_fields = original_fields + ["Target_species", "Host_match_type"]
    candidate_path = output_dir / "phage_candidates_7species.tsv"
    write_tsv(candidate_path, candidate_fields, candidate_rows)

    ambiguous_path = output_dir / "phage_ambiguous_multihost_candidates.tsv"
    write_tsv(
        ambiguous_path,
        original_fields + ["Potential_target_species"],
        ambiguous_target_rows,
    )

    # Duplicate Phage_ID rows within the same target species.
    duplicate_rows = []
    for (species, phage_id), info in sorted(pair_info.items()):
        if info["records"] <= 1:
            continue
        duplicate_rows.append(
            {
                "Phage_ID": phage_id,
                "Target_species": species,
                "Record_count": str(info["records"]),
                "Host_values": " | ".join(sorted(info["hosts"])),
                "Completeness_values": " | ".join(sorted(info["qualities"])),
                "Lifestyle_values": " | ".join(sorted(info["lifestyles"])),
                "Phage_sources": " | ".join(sorted(info["sources"])),
                "Clusters": " | ".join(sorted(info["clusters"])),
                "Subclusters": " | ".join(sorted(info["subclusters"])),
            }
        )

    duplicate_path = output_dir / "phage_duplicate_id_host_pairs.tsv"
    write_tsv(
        duplicate_path,
        [
            "Phage_ID",
            "Target_species",
            "Record_count",
            "Host_values",
            "Completeness_values",
            "Lifestyle_values",
            "Phage_sources",
            "Clusters",
            "Subclusters",
        ],
        duplicate_rows,
    )

    # The same sequence ID may be annotated for more than one target host.
    multihost_rows = []
    for phage_id, species_set in sorted(phage_to_target_species.items()):
        if len(species_set) > 1:
            multihost_rows.append(
                {
                    "Phage_ID": phage_id,
                    "Target_species_count": str(len(species_set)),
                    "Target_species": " | ".join(sorted(species_set)),
                }
            )

    multihost_path = output_dir / "phage_multihost_ids_7species.tsv"
    write_tsv(
        multihost_path,
        ["Phage_ID", "Target_species_count", "Target_species"],
        multihost_rows,
    )

    # Summary by target species and completeness category.
    summary_rows = []
    for species in TARGET_SPECIES:
        species_pairs = {
            phage_id: info
            for (pair_species, phage_id), info in pair_info.items()
            if pair_species == species
        }
        unique_ids = len(species_pairs)
        # These are row counts from the original export, including source-level
        # duplicate records, and are therefore taken from the raw quality counter.
        complete_rows = quality_counts[species].get("Complete", 0)
        high_quality_rows = quality_counts[species].get("High-quality", 0)
        complete_ids = sum(
            "Complete" in info["qualities"] for info in species_pairs.values()
        )
        high_quality_ids = sum(
            "High-quality" in info["qualities"] for info in species_pairs.values()
        )
        summary_rows.append(
            {
                "Target_species": species,
                "All_host_records": str(matched_target_rows[species]),
                "Complete_records_in_candidate_file": str(complete_rows),
                "High_quality_records_in_candidate_file": str(high_quality_rows),
                "Candidate_records_including_source_duplicates": str(
                    sum(info["records"] for info in species_pairs.values())
                ),
                "Unique_Phage_IDs_within_species": str(unique_ids),
                "Unique_IDs_with_Complete_annotation": str(complete_ids),
                "Unique_IDs_with_High_quality_annotation": str(high_quality_ids),
                "Duplicate_ID_host_pairs": str(
                    sum(info["records"] > 1 for info in species_pairs.values())
                ),
            }
        )

    summary_path = output_dir / "phage_candidates_summary.tsv"
    write_tsv(
        summary_path,
        [
            "Target_species",
            "All_host_records",
            "Complete_records_in_candidate_file",
            "High_quality_records_in_candidate_file",
            "Candidate_records_including_source_duplicates",
            "Unique_Phage_IDs_within_species",
            "Unique_IDs_with_Complete_annotation",
            "Unique_IDs_with_High_quality_annotation",
            "Duplicate_ID_host_pairs",
        ],
        summary_rows,
    )

    # Source breakdown. Phage_source describes the phage sequence data source,
    # not the evidence used to assign its host.
    source_rows = []
    for (species, source), count in sorted(candidate_source_counts.items()):
        source_rows.append(
            {
                "Target_species": species,
                "Phage_source": source,
                "Candidate_record_count": str(count),
            }
        )
    source_path = output_dir / "phage_candidates_by_sequence_source.tsv"
    write_tsv(
        source_path,
        ["Target_species", "Phage_source", "Candidate_record_count"],
        source_rows,
    )

    unique_phage_ids_all = len({phage_id for _, phage_id in pair_info})
    unique_phage_ids_by_species = sum(
        1 for _ in pair_info
    )
    duplicate_extra_rows = sum(
        info["records"] - 1 for info in pair_info.values() if info["records"] > 1
    )

    report_lines = [
        "PhageScope metadata filtering report",
        "====================================",
        f"Input file: {input_path}",
        f"Total parsed data rows (including possible blank trailing row): {total_rows}",
        f"Rows with missing Phage_ID: {blank_id_rows}",
        f"Output candidate rows (Complete + High-quality; duplicates preserved): {len(candidate_rows)}",
        f"Unique Phage_IDs across all target species: {unique_phage_ids_all}",
        f"Unique Phage_ID-target species pairs: {unique_phage_ids_by_species}",
        f"Duplicate Phage_ID-target species groups: {len(duplicate_rows)}",
        f"Extra rows within duplicate groups: {duplicate_extra_rows}",
        f"Phage_IDs associated with more than one target species: {len(multihost_rows)}",
        f"Multi-host records mentioning any target species (separate review file): {len(ambiguous_target_rows)}",
        "",
        "Records by target species and quality (all quality categories):",
    ]

    for species in TARGET_SPECIES:
        counts = quality_counts[species]
        total_species_rows = matched_target_rows[species]
        comp = counts.get("Complete", 0)
        high = counts.get("High-quality", 0)
        unique_pair_count = sum(
            1 for pair_species, _ in pair_info if pair_species == species
        )
        report_lines.append(
            f"- {species}: all host rows={total_species_rows}; "
            f"Complete={comp}; High-quality={high}; "
            f"candidate rows={comp + high}; "
            f"unique Phage_IDs in candidate file={unique_pair_count}"
        )
        if counts:
            report_lines.append(
                "  Quality breakdown: "
                + ", ".join(f"{key}={value}" for key, value in sorted(counts.items()))
            )

    report_lines.extend(
        [
            "",
            "Skipped host-label categories:",
            *(
                [f"- {reason}: {count}" for reason, count in sorted(skipped_reasons.items())]
                or ["- none"]
            ),
            "",
            "Important interpretation note:",
            "- Phage_source identifies the database/source of the phage sequence.",
            "- This 10-column metadata export does NOT include a separate Host source/evidence field.",
            "- Therefore, host-assignment evidence (e.g. experimental, BLAST, or other prediction) cannot be inferred from Phage_source.",
            "- Duplicate records are preserved in the candidate TSV and summarized separately.",
            "- The same Phage_ID assigned to multiple target species is reported for manual review.",
            "",
            "Output files:",
            f"- {candidate_path}",
            f"- {summary_path}",
            f"- {duplicate_path}",
            f"- {multihost_path}",
            f"- {ambiguous_path}",
            f"- {source_path}",
        ]
    )

    report_path = output_dir / "phage_filter_report.txt"
    report_path.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    print("\nPHAGESCOPE SZŰRÉS BEFEJEZVE")
    print("=" * 65)
    print(f"Beolvasott sorok: {total_rows:,}")
    print(f"Hiányzó Phage_ID: {blank_id_rows:,}")
    print(f"Kimeneti jelöltek (Complete + High-quality): {len(candidate_rows):,}")
    print(f"Egyedi Phage_ID-k a célfajokban: {unique_phage_ids_all:,}")
    print(f"Duplikált ID–gazdafaj csoportok: {len(duplicate_rows):,}")
    print(f"Több célfajhoz rendelt Phage_ID-k: {len(multihost_rows):,}")
    print(f"Célfajt említő többgazdás rekordok (kézi ellenőrzésre): {len(ambiguous_target_rows):,}")
    print("\nFajonként:")
    for row in summary_rows:
        print(
            f"{row['Target_species']}: "
            f"{row['Candidate_records_including_source_duplicates']} rekord, "
            f"{row['Unique_Phage_IDs_within_species']} egyedi Phage_ID"
        )

    print("\nKimeneti fájlok:")
    for path in [candidate_path, summary_path, duplicate_path, multihost_path, ambiguous_path, source_path, report_path]:
        print(f"- {path}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
