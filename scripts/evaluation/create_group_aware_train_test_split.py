
#!/usr/bin/env python3

import csv
import random
import sys

from pathlib import Path
from collections import Counter, defaultdict


# ==================================================
# CONFIGURATION
# ==================================================

INPUT = Path(
    "data/metadata/sequence_group_assignments.tsv"
)

OUTPUT = Path(
    "data/metadata/train_test_split_manifest.tsv"
)

TEST_FRACTION = 0.20
RANDOM_SEED = 42

EXPECTED_CLASSES = {
    "chromosome": 70,
    "plasmid": 69,
    "phage": 70
}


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


def validate_group_split_integrity(rows):
    """Ensure each genetic group occurs in only one modeling split."""
    group_splits = defaultdict(set)

    for row in rows:
        if row["split"] == "excluded_duplicate":
            continue

        key = (row["class"], row["group_id"])
        group_splits[key].add(row["split"])

    split_groups = [
        key for key, values in group_splits.items()
        if len(values) > 1
    ]

    if split_groups:
        raise ValueError(
            f"Genetikai csoportok megosztása történt: {split_groups}"
        )

    return True


def calculate_species_targets(species_counts, target_total):
    """
    Allocate test samples proportionally across host species.

    Uses the largest-remainder method to reach the exact
    requested total without splitting genetic groups.
    """

    raw_targets = {
        species: count * TEST_FRACTION
        for species, count in species_counts.items()
    }

    targets = {
        species: int(value)
        for species, value in raw_targets.items()
    }

    remaining = target_total - sum(targets.values())

    ranked = sorted(
        raw_targets,
        key=lambda species: (
            -(raw_targets[species] - targets[species]),
            species
        )
    )

    for species in ranked[:remaining]:
        targets[species] += 1

    return targets


# ==================================================
# GROUP-AWARE TEST ALLOCATION
# ==================================================

def select_test_groups(rows, seed):

    species_counts = Counter(
        row["host_species"]
        for row in rows
    )

    target_total = round(
        len(rows) * TEST_FRACTION
    )

    species_targets = calculate_species_targets(
        species_counts,
        target_total
    )

    # Group samples by genetic group ID.

    groups = defaultdict(list)

    for row in rows:

        groups[row["group_id"]].append(row)

    species_list = sorted(species_counts)

    target_state = tuple(
        species_targets[species]
        for species in species_list
    )

    # Count the contribution of every group by species.

    group_vectors = {}

    for group_id, members in groups.items():

        counts = Counter(
            row["host_species"]
            for row in members
        )

        group_vectors[group_id] = tuple(
            counts[species]
            for species in species_list
        )

    # Randomized, reproducible group ordering.

    group_ids = sorted(groups)

    rng = random.Random(seed)
    rng.shuffle(group_ids)

    # Dynamic programming:
    # Each state represents the selected test sample count
    # for every host species.

    zero_state = tuple(
        0 for _ in species_list
    )

    states = {
        zero_state: tuple()
    }

    for group_id in group_ids:

        contribution = group_vectors[group_id]

        previous_states = list(states.items())

        for state, selected_groups in previous_states:

            new_state = tuple(
                state[i] + contribution[i]
                for i in range(len(species_list))
            )

            # Never exceed the species-specific test targets.

            if any(
                new_state[i] > target_state[i]
                for i in range(len(species_list))
            ):
                continue

            if new_state not in states:

                states[new_state] = (
                    selected_groups + (group_id,)
                )

    if target_state not in states:

        raise ValueError(
            "Nem található olyan teljes csoportokból álló "
            "teszthalmaz, amely pontosan teljesíti a "
            "gazdafajonkénti célértékeket.\n"
            f"Célértékek: {species_targets}"
        )

    selected = set(states[target_state])

    return selected, species_targets, groups


# ==================================================
# MAIN
# ==================================================

def main():

    print("=" * 70)
    print("GENETIKAI CSOPORTOK ALAPJÁN TÖRTÉNŐ TRAIN/TEST FELOSZTÁS")
    print("=" * 70)

    rows, fields = read_tsv(INPUT)

    required = {
        "sample_id",
        "class",
        "host_species",
        "group_id",
        "include_in_modeling",
        "duplicate_of"
    }

    missing = required - set(fields)

    if missing:
        raise ValueError(
            f"Hiányzó oszlopok: {sorted(missing)}"
        )

    if len(rows) != 210:
        raise ValueError(
            f"210 eredeti rekord helyett {len(rows)} található."
        )

    sample_ids = [
        row["sample_id"]
        for row in rows
    ]

    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError("Duplikált sample_id található!")

    eligible = [
        row for row in rows
        if row["include_in_modeling"].strip().lower() == "yes"
    ]

    excluded = [
        row for row in rows
        if row["include_in_modeling"].strip().lower() != "yes"
    ]

    if len(eligible) != 209:
        raise ValueError(
            f"209 modellezési rekord helyett {len(eligible)} található."
        )

    if len(excluded) != 1:
        raise ValueError(
            f"1 kizárt duplikátum helyett {len(excluded)} található."
        )

    # Verify original class counts.

    class_counts = Counter(
        row["class"]
        for row in eligible
    )

    if dict(class_counts) != EXPECTED_CLASSES:
        raise ValueError(
            f"Nem megfelelő osztályeloszlás: {dict(class_counts)}"
        )

    # Allocate each class independently.

    test_groups = set()
    targets_by_class = {}
    seeds_by_class = {}

    classes = [
        "chromosome",
        "plasmid",
        "phage"
    ]

    for class_index, class_name in enumerate(classes):

        class_rows = [
            row for row in eligible
            if row["class"] == class_name
        ]

        class_seed = RANDOM_SEED + class_index
        seeds_by_class[class_name] = class_seed

        selected, species_targets, groups = (
            select_test_groups(
                class_rows,
                class_seed
            )
        )

        test_groups.update(
            (class_name, group_id)
            for group_id in selected
        )

        targets_by_class[class_name] = species_targets

    # Assign train/test labels.

    output_rows = []

    for row in rows:

        new_row = row.copy()

        if row["include_in_modeling"].strip().lower() != "yes":

            new_row["split"] = "excluded_duplicate"

        else:

            key = (
                row["class"],
                row["group_id"]
            )

            new_row["split"] = (
                "test"
                if key in test_groups
                else "train"
            )

        new_row["split_seed"] = str(seeds_by_class[row["class"]])
        new_row["test_fraction"] = str(TEST_FRACTION)

        output_rows.append(new_row)

    # ==================================================
    # VALIDATION
    # ==================================================

    validate_group_split_integrity(output_rows)

    split_counts = Counter(
        row["split"]
        for row in output_rows
    )

    expected_counts = {
        "train": 167,
        "test": 42,
        "excluded_duplicate": 1
    }

    if dict(split_counts) != expected_counts:
        raise ValueError(
            f"Nem várt felosztási eredmény: {dict(split_counts)}"
        )

    # Check host distribution in the test set.

    print("\n" + "=" * 70)
    print("FELOSZTÁS EREDMÉNYEI")
    print("=" * 70)

    for class_name in classes:

        class_rows = [
            row for row in output_rows
            if row["class"] == class_name
        ]

        train_rows = [
            row for row in class_rows
            if row["split"] == "train"
        ]

        test_rows = [
            row for row in class_rows
            if row["split"] == "test"
        ]

        print(f"\n{class_name.upper()}")

        print("Train minták:", len(train_rows))
        print("Test minták:", len(test_rows))

        print(
            "Train csoportok:",
            len({
                row["group_id"]
                for row in train_rows
            })
        )

        print(
            "Test csoportok:",
            len({
                row["group_id"]
                for row in test_rows
            })
        )

        print("Test gazdafaj-eloszlás:")

        test_species = Counter(
            row["host_species"]
            for row in test_rows
        )

        for species in sorted(test_species):

            print(
                f"  {species}: "
                f"{test_species[species]}"
            )

        if dict(test_species) != targets_by_class[class_name]:
            raise ValueError(
                f"Nem megfelelő gazdafaj-eloszlás: {class_name}"
            )

    # ==================================================
    # SAVE
    # ==================================================

    output_fields = fields + [
        "split",
        "split_seed",
        "test_fraction"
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
            fieldnames=output_fields,
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(output_rows)

    print("\n" + "=" * 70)
    print("SIKERES TRAIN/TEST FELOSZTÁS")
    print("=" * 70)

    print("Train:", split_counts["train"])
    print("Test:", split_counts["test"])
    print("Kizárt duplikátum:", split_counts["excluded_duplicate"])

    print(
        "Train arány:",
        f"{100 * split_counts['train'] / 209:.2f}%"
    )

    print(
        "Test arány:",
        f"{100 * split_counts['test'] / 209:.2f}%"
    )

    print("Random seed:", RANDOM_SEED)
    print("Kimenet:", OUTPUT)

    print("\nMinden genetikai csoport egyben maradt.")
    print("Az eredeti FASTA- és metadata-fájlok változatlanok.")


if __name__ == "__main__":

    try:
        main()

    except Exception as error:

        print(f"\nHIBA: {error}", file=sys.stderr)
        sys.exit(1)
