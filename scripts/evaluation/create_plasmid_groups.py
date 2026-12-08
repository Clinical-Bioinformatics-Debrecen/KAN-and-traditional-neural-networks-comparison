
import csv
import itertools
from pathlib import Path
from collections import defaultdict


INPUT = Path(
    "results/metrics/plasmids/plasmid_mash_pairs_annotated.tsv"
)

OUTPUT = Path(
    "results/metrics/plasmids/plasmid_mash_groups_005.tsv"
)

DISTANCE_THRESHOLD = 0.05
P_VALUE_THRESHOLD = 0.01

EXACT_DUPLICATE_PAIR = {
    "NZ_CP062741.1",
    "NZ_CP062773.1"
}


def main():

    pairs = []
    hosts = {}
    pair_lookup = {}

    with INPUT.open(encoding="utf-8-sig", newline="") as f:

        reader = csv.DictReader(f, delimiter="\t")

        for row in reader:

            a = row["accession_1"]
            b = row["accession_2"]

            distance = float(row["mash_distance"])
            pvalue = float(row["p_value"])

            hosts[a] = row["host_species_1"]
            hosts[b] = row["host_species_2"]

            pair = {
                "a": a,
                "b": b,
                "distance": distance,
                "pvalue": pvalue
            }

            pairs.append(pair)

            pair_lookup[tuple(sorted([a, b]))] = pair

    if len(pairs) != 2415:
        raise ValueError(
            f"Várt 2415 pár, kapott: {len(pairs)}"
        )

    if len(hosts) != 70:
        raise ValueError(
            f"Várt 70 plazmid, kapott: {len(hosts)}"
        )

    # Build similarity graph.

    graph = {
        accession: set()
        for accession in hosts
    }

    accepted_edges = 0

    for pair in pairs:

        if (
            pair["distance"] <= DISTANCE_THRESHOLD
            and pair["pvalue"] <= P_VALUE_THRESHOLD
        ):

            a = pair["a"]
            b = pair["b"]

            graph[a].add(b)
            graph[b].add(a)

            accepted_edges += 1

    # Find connected components.

    visited = set()
    components = []

    for node in sorted(graph):

        if node in visited:
            continue

        stack = [node]
        visited.add(node)

        component = []

        while stack:

            current = stack.pop()
            component.append(current)

            for neighbor in graph[current]:

                if neighbor not in visited:

                    visited.add(neighbor)
                    stack.append(neighbor)

        components.append(sorted(component))

    components.sort(
        key=lambda group: (-len(group), group[0])
    )

    # Create cluster assignments.

    output_rows = []

    print("=" * 70)
    print("PLAZMIDOK VÉGLEGES HASONLÓSÁGI CSOPORTOSÍTÁSA")
    print("=" * 70)

    print("Mash-distance küszöb:", DISTANCE_THRESHOLD)
    print("P-value küszöb:", P_VALUE_THRESHOLD)
    print("Elfogadott kapcsolatok:", accepted_edges)
    print("Összes komponens:", len(components))

    for index, group in enumerate(components, start=1):

        group_id = f"PLASMID_MASH_005_{index:03d}"

        distances = []
        complete = True

        # Check all possible pairs within the component.

        for a, b in itertools.combinations(group, 2):

            key = tuple(sorted([a, b]))
            pair = pair_lookup[key]

            distances.append(pair["distance"])

            if (
                pair["distance"] > DISTANCE_THRESHOLD
                or pair["pvalue"] > P_VALUE_THRESHOLD
            ):
                complete = False

        maximum_distance = (
            max(distances) if distances else 0.0
        )

        species = sorted({
            hosts[accession].split("(")[0].strip()
            for accession in group
        })

        exact_duplicate = (
            EXACT_DUPLICATE_PAIR.issubset(set(group))
        )

        for accession in group:

            output_rows.append({
                "plasmid_accession": accession,
                "host_species": hosts[accession],
                "mash_group": group_id,
                "group_size": len(group),
                "is_singleton": "no" if len(group) > 1 else "yes",
                "max_within_group_distance": (
                    f"{maximum_distance:.6f}"
                ),
                "all_pairs_pass_threshold": (
                    "yes" if complete else "no"
                ),
                "contains_exact_duplicate_pair": (
                    "yes" if exact_duplicate else "no"
                )
            })

        if len(group) > 1:

            print(f"\n{group_id}")
            print("Tagok:", len(group))
            print("Gazdafajok:", ", ".join(species))
            print(
                "Maximális belső távolság:",
                f"{maximum_distance:.6f}"
            )
            print(
                "Minden pár teljesíti a küszöböt:",
                "IGEN" if complete else "NEM"
            )

            if exact_duplicate:
                print("Korábban azonosított pontos duplikáció: IGEN")

            if len(species) > 1:
                print("FIGYELEM: több gazdafaj szerepel a csoportban!")

            if not complete:
                print(
                    "FIGYELEM: láncszerű kapcsolat, "
                    "további ellenőrzés szükséges!"
                )

    # Save the assignment table.

    OUTPUT.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    fields = list(output_rows[0].keys())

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

    # Final summary.

    multi = [
        group for group in components
        if len(group) > 1
    ]

    singletons = [
        group for group in components
        if len(group) == 1
    ]

    print("\n" + "=" * 70)
    print("ÖSSZESÍTÉS")
    print("=" * 70)

    print("Összes plazmid:", len(hosts))
    print("Összes genetikai csoport:", len(components))
    print("Többtagú csoportok:", len(multi))
    print("Egytagú csoportok:", len(singletons))
    print(
        "Többtagú csoportokban lévő plazmidok:",
        sum(len(g) for g in multi)
    )

    print("Kimeneti fájl:", OUTPUT)

    print("\nAz eredeti FASTA és metadata fájlok változatlanok.")


if __name__ == "__main__":
    main()
