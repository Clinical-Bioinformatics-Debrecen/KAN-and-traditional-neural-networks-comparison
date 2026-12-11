#!/usr/bin/env python3
"""Select up to 10 length-diverse phage representatives per host species.

Input:
    data/metadata/phages/phage_candidates_single_target_7species.tsv

Method:
    1. Keep records with a single target host, accepted completeness
       (Complete or High-quality), positive sequence length, and exactly
       one Subcluster assignment.
    2. Within each species and Subcluster, choose the sequence closest to
       that Subcluster's median genome length. Ties prefer Complete records,
       then an unambiguous Lifestyle annotation, then Phage_ID.
    3. From these Subcluster representatives, select up to 10 different
       Subclusters across the log-length distribution (10 quantile targets).

Lifestyle is NOT used as a stratification target. Its observed distribution
is highly species-dependent and some records have conflicting annotations.
All original annotations and source fields are retained in the output.
This selects representatives by PhageScope Subcluster, not by vOTU.
"""

from __future__ import annotations

import csv
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

INPUT = Path("data/metadata/phages/phage_candidates_single_target_7species.tsv")
OUTPUT_DIR = Path("data/metadata/phages")

TARGET_SPECIES = [
    "Acinetobacter baumannii",
    "Enterobacter cloacae",
    "Enterococcus faecium",
    "Escherichia coli",
    "Klebsiella pneumoniae",
    "Pseudomonas aeruginosa",
    "Staphylococcus aureus",
]

ACCEPTED_COMPLETENESS = {"complete", "high-quality"}
N_PER_SPECIES = 10

OUTPUT_SELECTED = OUTPUT_DIR / "phage_representatives_10_provisional.tsv"
OUTPUT_SUMMARY = OUTPUT_DIR / "phage_representative_selection_summary.tsv"
OUTPUT_SUBCLUSTER_REPS = OUTPUT_DIR / "phage_subcluster_representatives.tsv"
OUTPUT_REPORT = OUTPUT_DIR / "phage_representative_selection_report.txt"


def split_values(value: str | None) -> list[str]:
    if not value:
        return []
    values = []
    for item in value.split("|"):
        item = item.strip()
        if item and item.lower() not in {"nan", "none", "null", "-", "(üres)"}:
            if item not in values:
                values.append(item)
    return values


def get_single_subcluster(row: dict[str, str]) -> str | None:
    values = split_values(row.get("Subcluster_values"))
    if not values:
        values = split_values(row.get("Subcluster"))
    if len(values) != 1:
        return None
    return values[0]


def parse_length(row: dict[str, str]) -> int | None:
    raw = (row.get("Length") or "").strip()
    try:
        length = int(float(raw))
    except (TypeError, ValueError):
        return None
    return length if length > 0 else None


def completeness_rank(row: dict[str, str]) -> int:
    value = (row.get("Completeness") or "").strip().lower()
    return 0 if value == "complete" else 1


def lifestyle_rank(row: dict[str, str]) -> int:
    value = (row.get("Lifestyle") or "").strip().lower()
    return 0 if value in {"virulent", "temperate"} else 1


def log_distance(a: float, b: float) -> float:
    return abs(math.log(a) - math.log(b))


def quantile(sorted_values: list[float], q: float) -> float:
    """Linear quantile for an already sorted list."""
    if not sorted_values:
        raise ValueError("Cannot calculate quantile of empty data")
    if len(sorted_values) == 1:
        return sorted_values[0]
    position = (len(sorted_values) - 1) * q
    lower = int(math.floor(position))
    upper = int(math.ceil(position))
    if lower == upper:
        return sorted_values[lower]
    fraction = position - lower
    return sorted_values[lower] * (1 - fraction) + sorted_values[upper] * fraction


def read_candidates(path: Path) -> tuple[list[dict[str, str]], list[str]]:
    if not path.exists():
        raise FileNotFoundError(f"Input file not found: {path}")

    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError("Input TSV has no header")

        required = {"Phage_ID", "Target_species", "Length", "Completeness"}
        missing = sorted(required - set(reader.fieldnames))
        if missing:
            raise ValueError(f"Missing required columns: {', '.join(missing)}")
        if "Subcluster_values" not in reader.fieldnames and "Subcluster" not in reader.fieldnames:
            raise ValueError("Input TSV must contain Subcluster_values or Subcluster")

        rows = list(reader)
        return rows, list(reader.fieldnames)


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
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


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    input_rows, original_fields = read_candidates(INPUT)

    by_species: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in input_rows:
        species = (row.get("Target_species") or "").strip()
        if species in TARGET_SPECIES:
            by_species[species].append(row)

    counters = defaultdict(Counter)
    all_subcluster_reps: list[dict[str, str]] = []
    selected_rows: list[dict[str, str]] = []
    summary_rows: list[dict[str, str]] = []
    report_lines: list[str] = [
        "PHAGESCOPE REPRESENTATIVE SELECTION REPORT",
        "=" * 72,
        f"Input: {INPUT}",
        f"Input rows: {len(input_rows):,}",
        f"Selection target: up to {N_PER_SPECIES} phages per species",
        "Method: one candidate per Subcluster, then log-length quantile selection",
        "Lifestyle was retained as metadata, not used as a balancing target.",
        "Subcluster is not interpreted as a vOTU.",
        "",
    ]

    for species in TARGET_SPECIES:
        rows = by_species.get(species, [])
        counters[species]["input_rows"] = len(rows)
        subcluster_groups: dict[str, list[tuple[dict[str, str], int]]] = defaultdict(list)

        for row in rows:
            phage_id = (row.get("Phage_ID") or "").strip()
            if not phage_id:
                counters[species]["missing_phage_id"] += 1
                continue

            completeness = (row.get("Completeness") or "").strip().lower()
            if completeness not in ACCEPTED_COMPLETENESS:
                counters[species]["excluded_completeness"] += 1
                continue

            length = parse_length(row)
            if length is None:
                counters[species]["excluded_invalid_length"] += 1
                continue

            subcluster_values = split_values(row.get("Subcluster_values"))
            if not subcluster_values:
                subcluster_values = split_values(row.get("Subcluster"))
            if len(subcluster_values) == 0:
                counters[species]["excluded_missing_subcluster"] += 1
                continue
            if len(subcluster_values) > 1:
                counters[species]["excluded_multiple_subclusters"] += 1
                continue

            subcluster_groups[subcluster_values[0]].append((row, length))

        # Pick one medoid-like representative per Subcluster: closest to
        # the group's median genome length. The other rules are tie-breakers.
        representatives: list[dict[str, str]] = []
        for subcluster, members in sorted(subcluster_groups.items()):
            median_length = statistics.median(length for _, length in members)
            chosen_row, chosen_length = min(
                members,
                key=lambda pair: (
                    log_distance(pair[1], median_length),
                    completeness_rank(pair[0]),
                    lifestyle_rank(pair[0]),
                    (pair[0].get("Phage_ID") or ""),
                ),
            )
            rep = dict(chosen_row)
            rep["SELECTED_SUBCLUSTER"] = subcluster
            rep["SUBCLUSTER_MEMBER_COUNT"] = str(len(members))
            rep["SUBCLUSTER_MEDIAN_LENGTH_BP"] = str(round(median_length))
            rep["REPRESENTATIVE_LENGTH_BP"] = str(chosen_length)
            representatives.append(rep)

        all_subcluster_reps.extend(representatives)
        counters[species]["eligible_rows"] = sum(len(x) for x in subcluster_groups.values())
        counters[species]["distinct_subclusters"] = len(representatives)

        # Select evenly spaced targets over the log-length distribution of
        # Subcluster representatives. Each selected record comes from a
        # distinct Subcluster by construction.
        if representatives:
            ordered_logs = sorted(math.log(int(r["REPRESENTATIVE_LENGTH_BP"])) for r in representatives)
            available = list(representatives)
            selected_for_species = []

            for i in range(N_PER_SPECIES):
                q = (i + 0.5) / N_PER_SPECIES
                target_log_length = quantile(ordered_logs, q)
                chosen = min(
                    available,
                    key=lambda r: (
                        abs(math.log(int(r["REPRESENTATIVE_LENGTH_BP"])) - target_log_length),
                        completeness_rank(r),
                        lifestyle_rank(r),
                        r.get("Phage_ID", ""),
                    ),
                )
                chosen = dict(chosen)
                chosen["SELECTION_LENGTH_QUANTILE_TARGET"] = f"{q:.2f}"
                chosen["SELECTION_TARGET_LENGTH_BP"] = str(round(math.exp(target_log_length)))
                chosen["SELECTION_METHOD"] = "Distinct_Subcluster; log-length quantile"
                selected_for_species.append(chosen)
                available = [r for r in available if r["SELECTED_SUBCLUSTER"] != chosen["SELECTED_SUBCLUSTER"]]
                if not available:
                    break

            # The target list may be exhausted only if fewer than 10 eligible
            # Subclusters exist. Do not duplicate any Subcluster to reach quota.
            selected_rows.extend(selected_for_species)
        else:
            selected_for_species = []

        lengths = [int(r["Length"]) for r in selected_for_species]
        summary_rows.append({
            "Target_species": species,
            "Input_candidate_rows": str(len(rows)),
            "Eligible_candidate_rows": str(counters[species]["eligible_rows"]),
            "Distinct_Subclusters": str(counters[species]["distinct_subclusters"]),
            "Selected_representatives": str(len(selected_for_species)),
            "Selected_unique_Subclusters": str(len({r["SELECTED_SUBCLUSTER"] for r in selected_for_species})),
            "Selected_min_length_bp": str(min(lengths)) if lengths else "",
            "Selected_median_length_bp": str(round(statistics.median(lengths))) if lengths else "",
            "Selected_max_length_bp": str(max(lengths)) if lengths else "",
            "Selected_completeness": " | ".join(sorted({r.get("Completeness", "") for r in selected_for_species})),
            "Selected_lifestyle": " | ".join(sorted({r.get("Lifestyle", "") for r in selected_for_species})),
        })

        report_lines.extend([
            species,
            f"  input rows: {len(rows)}",
            f"  eligible candidate rows: {counters[species]['eligible_rows']}",
            f"  distinct Subclusters: {counters[species]['distinct_subclusters']}",
            f"  selected representatives: {len(selected_for_species)}",
            f"  excluded missing Subcluster: {counters[species]['excluded_missing_subcluster']}",
            f"  excluded multiple Subcluster assignments: {counters[species]['excluded_multiple_subclusters']}",
            f"  excluded unsupported completeness: {counters[species]['excluded_completeness']}",
            f"  excluded invalid length: {counters[species]['excluded_invalid_length']}",
            "",
        ])

    extra_fields = [
        "SELECTED_SUBCLUSTER",
        "SUBCLUSTER_MEMBER_COUNT",
        "SUBCLUSTER_MEDIAN_LENGTH_BP",
        "REPRESENTATIVE_LENGTH_BP",
        "SELECTION_LENGTH_QUANTILE_TARGET",
        "SELECTION_TARGET_LENGTH_BP",
        "SELECTION_METHOD",
    ]
    selected_fields = original_fields + [f for f in extra_fields if f not in original_fields]
    subcluster_fields = original_fields + [
        f for f in ["SELECTED_SUBCLUSTER", "SUBCLUSTER_MEMBER_COUNT", "SUBCLUSTER_MEDIAN_LENGTH_BP", "REPRESENTATIVE_LENGTH_BP"]
        if f not in original_fields
    ]

    write_tsv(OUTPUT_SELECTED, selected_fields, selected_rows)
    write_tsv(OUTPUT_SUMMARY, list(summary_rows[0].keys()) if summary_rows else [], summary_rows)
    write_tsv(OUTPUT_SUBCLUSTER_REPS, subcluster_fields, all_subcluster_reps)
    OUTPUT_REPORT.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    print("PHAGESCOPE REPREZENTÁNS-KIVÁLASZTÁS BEFEJEZVE")
    print("=" * 72)
    print(f"Bemeneti jelöltrekordok: {len(input_rows):,}")
    print(f"Kiválasztott reprezentánsok: {len(selected_rows):,}")
    print("\nFajonként:")
    for row in summary_rows:
        print(
            f"{row['Target_species']}: "
            f"{row['Selected_representatives']} kiválasztott / "
            f"{row['Distinct_Subclusters']} Subcluster; "
            f"hossz {row['Selected_min_length_bp']}–{row['Selected_max_length_bp']} bp"
        )

    print("\nKimeneti fájlok:")
    print(f"- {OUTPUT_SELECTED}")
    print(f"- {OUTPUT_SUMMARY}")
    print(f"- {OUTPUT_SUBCLUSTER_REPS}")
    print(f"- {OUTPUT_REPORT}")

    if len(selected_rows) == len(TARGET_SPECIES) * N_PER_SPECIES:
        print("\nELLENŐRZÉS: minden fajhoz 10 különböző Subclusterből választottunk.")
    else:
        print("\nFIGYELEM: egyes fajoknál 10-nél kevesebb reprezentáns áll rendelkezésre.")


if __name__ == "__main__":
    main()
