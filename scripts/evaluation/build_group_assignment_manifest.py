
#!/usr/bin/env python3

import csv
import sys
from pathlib import Path
from collections import Counter, defaultdict


# ==================================================
# PATHS
# ==================================================

BASE_MANIFEST = Path(
    "data/metadata/combined_sequence_manifest.tsv"
)

CHROMOSOME_METRICS = Path(
    "results/metrics"
)

PLASMID_GROUPS = Path(
    "results/metrics/plasmids/plasmid_mash_groups_005.tsv"
)

PHAGE_MAPPING = Path(
    "data/metadata/phages/phage_representatives_votu_mapping.tsv"
)

OUTPUT = Path(
    "data/metadata/sequence_group_assignments.tsv"
)


# Previously confirmed exact duplicate pair.
# Keep the lexicographically first accession.

DUPLICATE_TO_KEEP = "NZ_CP062741.1"

DUPLICATE_TO_EXCLUDE = "NZ_CP062773.1"


# ==================================================
# HELPERS
# ==================================================

def read_tsv(path):

    if not path.exists():
        raise FileNotFoundError(path)

    with path.open(
        encoding="utf-8-sig",
        newline=""
    ) as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        return list(reader), reader.fieldnames or []


def require(mapping, key, description):

    if key not in mapping:
        raise ValueError(
            f"Hiányzó csoport-hozzárendelés: "
            f"{description}: {key}"
        )

    return mapping[key]


# ==================================================
# 1. CHROMOSOME GROUPS
# ==================================================

def load_chromosome_groups():

    groups = {}

    files = sorted(
        CHROMOSOME_METRICS.glob(
            "*_representative_10_provisional.tsv"
        )
    )

    if len(files) != 7:
        raise ValueError(
            f"7 kromoszóma-reprezentánslista helyett "
            f"{len(files)} található."
        )

    for path in files:

        species = path.name.replace(
            "_representative_10_provisional.tsv",
            ""
        )

        rows, fields = read_tsv(path)

        accession_column = (
            "Assembly"
            if "Assembly" in fields
            else "Assembly_accession"
        )

        cluster_column = (
            "ANI_99_5_cluster"
            if "ANI_99_5_cluster" in fields
            else "Cluster_99_5"
        )

        for row in rows:

            accession = row[accession_column].strip()
            cluster = row[cluster_column].strip()

            if not accession or not cluster:
                raise ValueError(
                    f"Hiányos kromoszóma metadata: {path}"
                )

            key = f"CHROMOSOME_{species}_{cluster}"

            if accession in groups:
                raise ValueError(
                    f"Duplikált assembly: {accession}"
                )

            groups[accession] = {
                "group_id": key,
                "method": "ANI_99.5"
            }

    if len(groups) != 70:
        raise ValueError(
            f"70 kromoszóma helyett {len(groups)} található."
        )

    return groups


# ==================================================
# 2. PLASMID GROUPS
# ==================================================

def load_plasmid_groups():

    rows, fields = read_tsv(PLASMID_GROUPS)

    required = {
        "plasmid_accession",
        "mash_group"
    }

    if not required.issubset(fields):
        raise ValueError(
            "Hiányzó plazmid csoportosítási oszlop."
        )

    groups = {}

    for row in rows:

        accession = row["plasmid_accession"].strip()

        groups[accession] = {
            "group_id": row["mash_group"].strip(),
            "method": "Mash_distance_0.05"
        }

    if len(groups) != 70:
        raise ValueError(
            f"70 plazmid helyett {len(groups)} található."
        )

    return groups


# ==================================================
# 3. PHAGE GROUPS
# ==================================================

def load_phage_groups():

    rows, fields = read_tsv(PHAGE_MAPPING)

    required = {
        "Phage_ID",
        "votu_id"
    }

    if not required.issubset(fields):
        raise ValueError(
            "Hiányzó fág mapping oszlop."
        )

    groups = {}

    for row in rows:

        phage_id = row["Phage_ID"].strip()
        votu = row["votu_id"].strip()

        if not phage_id or not votu:
            raise ValueError(
                f"Hiányzó Phage_ID vagy vOTU: {row}"
            )

        current = {
            "group_id": f"PHAGE_{votu}",
            "method": "vOTU"
        }

        if phage_id in groups:

            if groups[phage_id] != current:
                raise ValueError(
                    f"Eltérő vOTU ugyanahhoz a fág-ID-hoz: "
                    f"{phage_id}"
                )

        else:
            groups[phage_id] = current

    if len(groups) != 70:
        raise ValueError(
            f"70 egyedi fág helyett {len(groups)} található."
        )

    if len({
        item["group_id"]
        for item in groups.values()
    }) != 68:
        raise ValueError(
            "A vOTU-csoportok száma nem 68."
        )

    return groups


# ==================================================
# 4. BUILD UNIFIED TABLE
# ==================================================

def main():

    print("=" * 70)
    print("GENETIKAI CSOPORTOSÍTÁSI MANIFEST")
    print("=" * 70)

    base_rows, base_fields = read_tsv(BASE_MANIFEST)

    if len(base_rows) != 210:
        raise ValueError(
            f"210 metadata-rekord helyett {len(base_rows)} található."
        )

    chromosome_groups = load_chromosome_groups()
    plasmid_groups = load_plasmid_groups()
    phage_groups = load_phage_groups()

    print("Kromoszóma-csoportok betöltve:", len(chromosome_groups))
    print("Plazmid-csoportok betöltve:", len(plasmid_groups))
    print("Fágcsoportok betöltve:", len(phage_groups))

    if (
        DUPLICATE_TO_KEEP not in plasmid_groups
        or DUPLICATE_TO_EXCLUDE not in plasmid_groups
    ):
        raise ValueError(
            "A korábban azonosított duplikált plazmidpár "
            "nem található a csoportosításban."
        )

    output_rows = []

    for row in base_rows:

        class_name = row["class"]
        sample_id = row["sample_id"]

        if class_name == "chromosome":

            accession = row["assembly_accession"]

            info = require(
                chromosome_groups,
                accession,
                "chromosome"
            )

            include = "yes"
            duplicate_of = ""

        elif class_name == "plasmid":

            accession = row["sequence_accession"]

            info = require(
                plasmid_groups,
                accession,
                "plasmid"
            )

            include = "yes"
            duplicate_of = ""

            if accession == DUPLICATE_TO_EXCLUDE:

                include = "no"
                duplicate_of = DUPLICATE_TO_KEEP

        elif class_name == "phage":

            phage_id = sample_id.removeprefix("phage|")

            info = require(
                phage_groups,
                phage_id,
                "phage"
            )

            include = "yes"
            duplicate_of = ""

        else:

            raise ValueError(
                f"Ismeretlen osztály: {class_name}"
            )

        output_rows.append({
            **row,
            "group_id": info["group_id"],
            "group_method": info["method"],
            "include_in_modeling": include,
            "duplicate_of": duplicate_of
        })

    # ==================================================
    # VALIDATION
    # ==================================================

    group_counts = defaultdict(set)
    modeling_counts = Counter()
    group_members = defaultdict(list)

    for row in output_rows:

        group_counts[row["class"]].add(
            row["group_id"]
        )

        if row["include_in_modeling"] == "yes":

            modeling_counts[row["class"]] += 1

            group_members[
                (row["class"], row["group_id"])
            ].append(row)

    print("\nCsoportok osztályonként:")

    for class_name in [
        "chromosome",
        "plasmid",
        "phage"
    ]:

        print(
            f"  {class_name}: "
            f"{len(group_counts[class_name])} csoport, "
            f"{modeling_counts[class_name]} modellezési minta"
        )

    print("\nTöbbtagú csoportok:")

    for (class_name, group_id), members in sorted(
        group_members.items()
    ):

        if len(members) > 1:

            print(
                f"  {class_name}: {group_id}: "
                f"{len(members)} tag"
            )

    # Cross-host plasmid groups.

    print("\nTöbb gazdafajhoz tartozó plazmidcsoportok:")

    for (class_name, group_id), members in sorted(
        group_members.items()
    ):

        if class_name != "plasmid":
            continue

        species = {
            row["host_species"]
            for row in members
        }

        if len(species) > 1:

            print(
                f"  {group_id}: "
                f"{', '.join(sorted(species))}"
            )

    # ==================================================
    # SAVE
    # ==================================================

    fields = base_fields + [
        "group_id",
        "group_method",
        "include_in_modeling",
        "duplicate_of"
    ]

    OUTPUT.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with OUTPUT.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(output_rows)

    total_included = sum(modeling_counts.values())

    print("\n" + "=" * 70)
    print("SIKERES CSOPORTOSÍTÁS")
    print("=" * 70)

    print("Eredeti rekordok:", len(output_rows))
    print("Modellezésre kijelölt rekordok:", total_included)
    print("Kizárt duplikátumok:", len(output_rows) - total_included)

    print("Kimenet:", OUTPUT)

    print("\nAz eredeti FASTA- és metadata-fájlok változatlanok.")


if __name__ == "__main__":

    try:
        main()

    except Exception as error:

        print(f"\nHIBA: {error}", file=sys.stderr)
        sys.exit(1)
