
import csv
from pathlib import Path
from statistics import median


MASH_FILE = Path(
    "results/metrics/plasmids/plasmid_mash_pairs.tsv"
)

MANIFEST = Path(
    "data/metadata/plasmids/plasmid_fasta_download_manifest.tsv"
)

OUTPUT = Path(
    "results/metrics/plasmids/plasmid_mash_pairs_annotated.tsv"
)


def load_hosts():

    hosts = {}

    with MANIFEST.open(
        encoding="utf-8-sig",
        newline=""
    ) as f:

        reader = csv.DictReader(f, delimiter="\t")

        for row in reader:

            accession = row["NUCCORE_ACC"].strip()
            species = row["HOST_SPECIES"].strip()

            hosts[accession] = species

    return hosts


def main():

    if not MASH_FILE.exists():
        raise FileNotFoundError(MASH_FILE)

    hosts = load_hosts()

    pairs = []

    with MASH_FILE.open(encoding="utf-8") as f:

        for line_number, line in enumerate(f, start=1):

            fields = line.strip().split()

            if not fields:
                continue

            if len(fields) != 5:
                raise ValueError(
                    f"Hibás Mash-sor: {line_number}: {line}"
                )

            seq1, seq2, distance, pvalue, shared = fields

            shared_count, sketch_size = shared.split("/")

            pairs.append({
                "accession_1": seq1,
                "host_species_1": hosts.get(seq1, "UNKNOWN"),
                "accession_2": seq2,
                "host_species_2": hosts.get(seq2, "UNKNOWN"),
                "mash_distance": float(distance),
                "p_value": float(pvalue),
                "shared_hashes": int(shared_count),
                "sketch_size": int(sketch_size)
            })

    if len(pairs) != 2415:
        raise ValueError(
            f"2415 pár helyett {len(pairs)} található!"
        )

    distances = [
        p["mash_distance"] for p in pairs
    ]

    pvalues = [
        p["p_value"] for p in pairs
    ]

    # Save annotated pair table.

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    fields = list(pairs[0].keys())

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

        writer.writerows(
            sorted(
                pairs,
                key=lambda x: x["mash_distance"]
            )
        )

    print("=" * 65)
    print("PLAZMID MASH ELEMZÉS")
    print("=" * 65)

    print("Összehasonlított párok:", len(pairs))
    print("Legkisebb távolság:", min(distances))
    print("Medián távolság:", round(median(distances), 6))
    print("Legnagyobb távolság:", max(distances))

    print("\nP-értékek:")

    for threshold in [0.01, 0.001, 0.0001]:

        count = sum(
            p <= threshold for p in pvalues
        )

        print(f"  p <= {threshold}: {count} pár")

    print("\nTávolságeloszlás:")

    bins = [
        (0.0, 0.05),
        (0.05, 0.10),
        (0.10, 0.20),
        (0.20, 0.30),
        (0.30, 0.50),
        (0.50, 1.000001)
    ]

    for low, high in bins:

        count = sum(
            low <= d < high for d in distances
        )

        print(
            f"  {low:.2f} - {min(high, 1):.2f}: "
            f"{count} pár"
        )

    # Report the 20 closest pairs.

    print("\n" + "=" * 65)
    print("A 20 LEGHASONLÓBB PLAZMIDPÁR")
    print("=" * 65)

    for pair in sorted(
        pairs,
        key=lambda x: x["mash_distance"]
    )[:20]:

        print(
            f"{pair['accession_1']} "
            f"({pair['host_species_1']})"
        )

        print(
            f"{pair['accession_2']} "
            f"({pair['host_species_2']})"
        )

        print(
            f"Distance: {pair['mash_distance']:.6f} | "
            f"P-value: {pair['p_value']:.3g} | "
            f"Shared hashes: "
            f"{pair['shared_hashes']}/{pair['sketch_size']}"
        )

        print("-" * 50)

    # Check the previously identified exact duplicate pair.

    duplicate_pair = {
        "NZ_CP062741.1",
        "NZ_CP062773.1"
    }

    print("\n" + "=" * 65)
    print("KORÁBBAN AZONOSÍTOTT DUPLIKÁLT PLAZMIDPÁR")
    print("=" * 65)

    for pair in pairs:

        if {
            pair["accession_1"],
            pair["accession_2"]
        } == duplicate_pair:

            print("Mash-distance:", pair["mash_distance"])
            print("P-value:", pair["p_value"])
            print("Shared hashes:", pair["shared_hashes"])

    print("\nAnnotált eredmény:")
    print(OUTPUT)

    print("\nElemzés befejezve.")


if __name__ == "__main__":
    main()
