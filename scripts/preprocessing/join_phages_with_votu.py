#!/usr/bin/env python3
"""Join the 70 selected PhageScope representatives to the genome-to-vOTU table.

The selected Phage_ID field matches the vOTU table's `accession` column.
The vOTU table's `phage_id` column is a separate PhageScope detail-page ID.
Original files are read-only; outputs are written to data/metadata/phages/.
"""

from __future__ import annotations

import csv
import gzip
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path.cwd()
SELECTED_PATH = ROOT / "data/metadata/phages/phage_representatives_10_provisional.tsv"
VOTU_PATH = ROOT / "data/raw/phages/phagescope_votu_members.tsv.gz"
OUT_DIR = ROOT / "data/metadata/phages"

OUTPUT_MAPPING = OUT_DIR / "phage_representatives_votu_mapping.tsv"
OUTPUT_ONE_ROW = OUT_DIR / "phage_representatives_with_votu.tsv"
OUTPUT_DUP_VOTU = OUT_DIR / "phage_representatives_shared_votu.tsv"
OUTPUT_SUMMARY = OUT_DIR / "phage_votu_join_summary.tsv"
OUTPUT_REPORT = OUT_DIR / "phage_votu_join_report.txt"

SELECTED_REQUIRED = ["Phage_ID", "Target_species", "Length", "Subcluster"]
VOTU_REQUIRED = [
    "votu_id", "accession", "phage_id", "dataset", "length",
    "checkv_quality", "votu_size", "is_representative", "subcluster", "cluster"
]


def read_tsv(path: Path) -> tuple[list[dict[str, str]], list[str]]:
    if not path.exists():
        raise FileNotFoundError(f"Input file not found: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"No header found in {path}")
        return list(reader), list(reader.fieldnames)


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", extrasaction="ignore",
            lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "" if row.get(k) is None else row.get(k, "") for k in fields})


def safe_int(value: str) -> int | None:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    selected, selected_fields = read_tsv(SELECTED_PATH)
    missing_selected_cols = [c for c in SELECTED_REQUIRED if c not in selected_fields]
    if missing_selected_cols:
        raise ValueError(f"Missing columns in selected TSV: {missing_selected_cols}")

    selected_by_accession: dict[str, dict[str, str]] = {}
    for row in selected:
        key = (row.get("Phage_ID") or "").strip()
        if not key:
            raise ValueError("An empty Phage_ID was found in the selected representatives file.")
        if key in selected_by_accession:
            raise ValueError(f"Selected file contains duplicate Phage_ID: {key}")
        selected_by_accession[key] = row

    matched_rows: dict[str, list[dict[str, str]]] = defaultdict(list)
    votu_header: list[str] | None = None
    total_votu_rows = 0

    if not VOTU_PATH.exists():
        raise FileNotFoundError(f"vOTU table not found: {VOTU_PATH}")

    with gzip.open(VOTU_PATH, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        votu_header = list(reader.fieldnames or [])
        missing_votu_cols = [c for c in VOTU_REQUIRED if c not in votu_header]
        if missing_votu_cols:
            raise ValueError(f"Missing columns in vOTU TSV: {missing_votu_cols}")

        for row in reader:
            total_votu_rows += 1
            accession = (row.get("accession") or "").strip()
            if accession in selected_by_accession:
                matched_rows[accession].append({
                    k: (row.get(k) or "").strip() for k in VOTU_REQUIRED
                })

    # Build one-row-per-selected-phage mapping with all distinct vOTU IDs preserved.
    one_row_output: list[dict[str, object]] = []
    long_mapping_output: list[dict[str, object]] = []
    missing_accessions: list[str] = []
    multiple_votu_accessions: list[str] = []
    accessions_with_multiple_table_rows: list[str] = []

    matched_species = Counter()
    unique_votus_by_species: dict[str, set[str]] = defaultdict(set)
    representative_votu_members: dict[str, list[dict[str, str]]] = defaultdict(list)

    for accession, selected_row in selected_by_accession.items():
        rows = matched_rows.get(accession, [])
        distinct_pairs = {}
        for r in rows:
            # Keep rows if source/dataset differs; collapse exact repeated table lines only.
            k = (r["votu_id"], r["dataset"], r["phage_id"])
            distinct_pairs[k] = r
        unique_rows = list(distinct_pairs.values())
        votu_ids = sorted({r["votu_id"] for r in unique_rows if r["votu_id"]})
        species = selected_row["Target_species"].strip()
        if not unique_rows:
            missing_accessions.append(accession)
        elif not votu_ids:
            # The accession exists in the genome-to-vOTU table, but the README
            # notes that mapped genomes can remain unassigned to a vOTU.
            pass
        else:
            matched_species[species] += 1
            unique_votus_by_species[species].update(votu_ids)
        if len(votu_ids) > 1:
            multiple_votu_accessions.append(accession)
        if len(unique_rows) > 1:
            accessions_with_multiple_table_rows.append(accession)

        # All original vOTU rows are retained in a long-form mapping table.
        for r in unique_rows:
            selected_length = safe_int(selected_row.get("Length", ""))
            votu_length = safe_int(r.get("length", ""))
            selected_subcluster = (selected_row.get("Subcluster") or "").strip()
            length_match = (
                "YES" if selected_length is not None and votu_length is not None
                and selected_length == votu_length else
                "NO" if selected_length is not None and votu_length is not None else "NOT_CHECKED"
            )
            long_mapping_output.append({
                "Target_species": species,
                "Phage_ID": accession,
                "votu_id": r["votu_id"],
                "accession": r["accession"],
                "votu_phage_id": r["phage_id"],
                "dataset": r["dataset"],
                "selected_length_bp": selected_length if selected_length is not None else "",
                "votu_length_bp": votu_length if votu_length is not None else "",
                "length_match": length_match,
                "selected_completeness": selected_row.get("Completeness", ""),
                "checkv_quality": r["checkv_quality"],
                "votu_size": r["votu_size"],
                "is_representative": r["is_representative"],
                "selected_subcluster": selected_subcluster,
                "votu_table_subcluster": r["subcluster"],
                "selected_cluster": selected_row.get("Cluster", ""),
                "votu_table_cluster": r["cluster"],
                "votu_mapping_count_for_accession": len(unique_rows),
                "distinct_votu_count_for_accession": len(votu_ids),
                "review_flags": selected_row.get("Review_flags", ""),
                "mapping_status": "ASSIGNED_TO_VOTU" if r["votu_id"] else "NO_VOTU_ASSIGNMENT",
            })
            if r["votu_id"]:
                representative_votu_members[r["votu_id"]].append({
                    "Target_species": species,
                    "Phage_ID": accession,
                    "dataset": r["dataset"],
                })

        one_row = dict(selected_row)
        one_row["votu_ids"] = " | ".join(votu_ids)
        one_row["votu_mapping_rows"] = len(unique_rows)
        one_row["distinct_votu_count"] = len(votu_ids)
        one_row["votu_match_status"] = (
            "NO_ACCESSION_MATCH" if not unique_rows else
            "NO_VOTU_ASSIGNMENT" if not votu_ids else
            "MULTIPLE_VOTU_IDS" if len(votu_ids) > 1 else
            "MATCHED"
        )
        one_row_output.append(one_row)

    # Find vOTUs represented by >1 selected phage. This can happen across hosts too.
    shared_votu_output: list[dict[str, object]] = []
    for votu_id, members in sorted(representative_votu_members.items()):
        unique_members = {(m["Target_species"], m["Phage_ID"]) for m in members}
        if len(unique_members) > 1:
            shared_votu_output.append({
                "votu_id": votu_id,
                "selected_member_count": len(unique_members),
                "target_species": " | ".join(sorted({m["Target_species"] for m in members})),
                "phage_ids": " | ".join(sorted({m["Phage_ID"] for m in members})),
                "datasets": " | ".join(sorted({m["dataset"] for m in members})),
            })

    species_all = sorted({r["Target_species"].strip() for r in selected})
    summary_rows = []
    for species in species_all:
        species_selected = [r for r in selected if r["Target_species"].strip() == species]
        species_present = [r for r in species_selected if matched_rows.get(r["Phage_ID"].strip())]
        species_assigned = [
            r for r in species_selected
            if any(x["votu_id"] for x in matched_rows.get(r["Phage_ID"].strip(), []))
        ]
        species_unassigned = len(species_present) - len(species_assigned)
        species_votus = unique_votus_by_species.get(species, set())
        summary_rows.append({
            "Target_species": species,
            "selected_representatives": len(species_selected),
            "accession_found_in_votu_table": len(species_present),
            "assigned_to_vOTU": len(species_assigned),
            "accession_found_but_no_vOTU": species_unassigned,
            "missing_accession_from_votu_table": len(species_selected) - len(species_present),
            "distinct_vOTUs": len(species_votus),
            "representatives_with_multiple_vOTUs": sum(
                len({r["votu_id"] for r in matched_rows.get(x["Phage_ID"].strip(), []) if r["votu_id"]}) > 1
                for x in species_selected
            ),
        })

    one_row_fields = selected_fields + [
        "votu_ids", "votu_mapping_rows", "distinct_votu_count", "votu_match_status"
    ]
    mapping_fields = [
        "Target_species", "Phage_ID", "votu_id", "accession", "votu_phage_id",
        "dataset", "selected_length_bp", "votu_length_bp", "length_match",
        "selected_completeness", "checkv_quality", "votu_size", "is_representative",
        "selected_subcluster", "votu_table_subcluster", "selected_cluster",
        "votu_table_cluster", "votu_mapping_count_for_accession",
        "distinct_votu_count_for_accession", "review_flags", "mapping_status"
    ]
    shared_fields = ["votu_id", "selected_member_count", "target_species", "phage_ids", "datasets"]
    summary_fields = [
        "Target_species", "selected_representatives", "accession_found_in_votu_table",
        "assigned_to_vOTU", "accession_found_but_no_vOTU",
        "missing_accession_from_votu_table", "distinct_vOTUs",
        "representatives_with_multiple_vOTUs"
    ]

    write_tsv(OUTPUT_ONE_ROW, one_row_fields, one_row_output)
    write_tsv(OUTPUT_MAPPING, mapping_fields, long_mapping_output)
    write_tsv(OUTPUT_DUP_VOTU, shared_fields, shared_votu_output)
    write_tsv(OUTPUT_SUMMARY, summary_fields, summary_rows)

    table_found_count = len(selected_by_accession) - len(missing_accessions)
    assigned_count = sum(
        1 for accession in selected_by_accession
        if any(r["votu_id"] for r in matched_rows.get(accession, []))
    )
    unassigned_accessions = [
        accession for accession in selected_by_accession
        if matched_rows.get(accession)
        and not any(r["votu_id"] for r in matched_rows.get(accession, []))
    ]
    total_matched_votu_ids = sum(
        len({r["votu_id"] for r in matched_rows.get(acc, []) if r["votu_id"]})
        for acc in selected_by_accession
    )

    report_lines = [
        "PHAGESCOPE VOTU JOIN REPORT",
        "=" * 65,
        f"Selected representatives: {len(selected_by_accession)}",
        f"vOTU table rows scanned: {total_votu_rows}",
        "Join key: selected Phage_ID == vOTU table accession",
        f"Accessions found in vOTU table: {table_found_count}",
        f"Representatives assigned to a vOTU: {assigned_count}",
        f"Accessions present but with no vOTU assignment: {len(unassigned_accessions)}",
        f"Accessions missing from vOTU table: {len(missing_accessions)}",
        f"Selected representatives with >1 distinct vOTU: {len(multiple_votu_accessions)}",
        f"Selected accessions with >1 distinct vOTU table row: {len(accessions_with_multiple_table_rows)}",
        f"Distinct vOTU assignments across selected representatives (summed): {total_matched_votu_ids}",
        f"vOTUs shared by multiple selected representatives: {len(shared_votu_output)}",
        "",
        "Accessions present in table but with no vOTU assignment:",
        *[f"- {x}" for x in unassigned_accessions],
        "",
        "Accessions missing from vOTU table:",
        *[f"- {x}" for x in missing_accessions],
        "",
        "Accessions with multiple distinct vOTUs:",
        *[f"- {x}" for x in multiple_votu_accessions],
        "",
        "Outputs:",
        f"- {OUTPUT_ONE_ROW.relative_to(ROOT)}",
        f"- {OUTPUT_MAPPING.relative_to(ROOT)}",
        f"- {OUTPUT_DUP_VOTU.relative_to(ROOT)}",
        f"- {OUTPUT_SUMMARY.relative_to(ROOT)}",
    ]
    OUTPUT_REPORT.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    print("PHAGESCOPE VOTU-KAPCSOLÁS BEFEJEZVE")
    print("=" * 70)
    print(f"Kiválasztott reprezentánsok: {len(selected_by_accession):,}")
    print(f"vOTU-táblázat beolvasott sorai: {total_votu_rows:,}")
    print("Összekapcsolási kulcs: Phage_ID == accession")
    print(f"Accession megtalálható a táblázatban: {table_found_count}")
    print(f"Tényleges vOTU-hozzárendelés: {assigned_count}")
    print(f"Táblázatban szerepel, de nincs vOTU-hozzárendelés: {len(unassigned_accessions)}")
    print(f"Accession nem található: {len(missing_accessions)}")
    print(f"Több vOTU-hoz rendelt reprezentáns: {len(multiple_votu_accessions)}")
    print(f"Több sorral szereplő accession: {len(accessions_with_multiple_table_rows)}")
    print(f"Több reprezentánsban közös vOTU: {len(shared_votu_output)}")
    print("\nFajonként:")
    for row in summary_rows:
        print(
            f"{row['Target_species']}: {row['assigned_to_vOTU']}/"
            f"{row['selected_representatives']} vOTU-hozzárendelés, "
            f"{row['distinct_vOTUs']} különböző vOTU"
        )
    print("\nKimeneti fájlok:")
    for path in [OUTPUT_ONE_ROW, OUTPUT_MAPPING, OUTPUT_DUP_VOTU, OUTPUT_SUMMARY, OUTPUT_REPORT]:
        print(f"- {path.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
