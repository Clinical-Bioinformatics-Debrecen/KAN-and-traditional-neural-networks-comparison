
#!/usr/bin/env python3

import csv
import sys
from pathlib import Path


# ==================================================
# PATHS AND SETTINGS
# ==================================================

METRICS_DIR = Path("results/metrics")

CHROMOSOME_DIR = Path("data/processed/chromosomes")

OUTPUT_FASTA = (
    CHROMOSOME_DIR / "chromosomes_70.fasta"
)

OUTPUT_MANIFEST = Path(
    "data/metadata/chromosomes/chromosomes_70_manifest.tsv"
)

SPECIES = [
    "abaumannii",
    "ecloacae",
    "ecoli",
    "efaecium",
    "kpneumoniae",
    "paeruginosa",
    "saureus"
]

EXPECTED_PER_SPECIES = 10

VALID_BASES = set("ACGTRYSWKMBDHVN")


# ==================================================
# LOAD REPRESENTATIVE LISTS
# ==================================================

def load_representatives():

    selected = []
    errors = []

    for species in SPECIES:

        selection_file = (
            METRICS_DIR /
            f"{species}_representative_10_provisional.tsv"
        )

        if not selection_file.exists():
            errors.append(f"Hiányzó lista: {selection_file}")
            continue

        with selection_file.open(
            encoding="utf-8-sig",
            newline=""
        ) as f:

            reader = csv.DictReader(f, delimiter="\t")
            rows = list(reader)

            if "Assembly" in (reader.fieldnames or []):
                accession_column = "Assembly"

            elif "Assembly_accession" in (
                reader.fieldnames or []
            ):
                accession_column = "Assembly_accession"

            else:
                errors.append(
                    f"Nem található accession oszlop: {species}"
                )
                continue

        if len(rows) != EXPECTED_PER_SPECIES:
            errors.append(
                f"{species}: {len(rows)} rekord van 10 helyett"
            )
            continue

        for row in rows:

            accession = row[accession_column].strip()

            selected.append({
                "species": species,
                "assembly": accession
            })

    assemblies = [
        item["assembly"] for item in selected
    ]

    if len(set(assemblies)) != len(assemblies):
        errors.append("Duplikált assembly accession található!")

    if errors:

        print("HIBÁK A REPREZENTÁNSLISTÁKBAN:")

        for error in errors:
            print(" -", error)

        sys.exit(1)

    if len(selected) != 70:
        sys.exit(
            f"Várt 70 assembly helyett: {len(selected)}"
        )

    return selected


# ==================================================
# FASTA READER
# ==================================================

def read_fasta(path):

    records = []

    header = None
    sequence_parts = []

    with path.open(encoding="utf-8") as f:

        for line in f:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if header is not None:

                    sequence = "".join(
                        sequence_parts
                    ).upper()

                    records.append((header, sequence))

                header = line[1:].strip()
                sequence_parts = []

            else:

                if header is None:
                    raise ValueError(
                        f"FASTA-fejléc előtti szekvencia: {path}"
                    )

                sequence_parts.append(line)

    if header is not None:

        sequence = "".join(
            sequence_parts
        ).upper()

        records.append((header, sequence))

    return records


# ==================================================
# VALIDATE SOURCE FILES
# ==================================================

def main():

    print("=" * 65)
    print("70 REPREZENTÁNS KROMOSZÓMA EGYESÍTÉSE")
    print("=" * 65)

    selected = load_representatives()

    print("Kiválasztott assemblyk:", len(selected))

    sources = []
    missing = []

    for item in selected:

        species = item["species"]
        assembly = item["assembly"]

        source = (
            CHROMOSOME_DIR /
            species /
            f"{assembly}_chromosomes.fna"
        )

        if not source.exists():

            missing.append(
                f"{species}: {assembly}"
            )

        else:

            sources.append({
                **item,
                "path": source
            })

    if missing:

        print("\nHIÁNYZÓ FASTA-FÁJLOK:")

        for item in missing:
            print(" -", item)

        sys.exit(1)

    print("Megtalált FASTA-fájlok:", len(sources))

    # ==================================================
    # WRITE TEMPORARY OUTPUTS
    # ==================================================

    OUTPUT_FASTA.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    OUTPUT_MANIFEST.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    temp_fasta = OUTPUT_FASTA.with_name(
        OUTPUT_FASTA.name + ".tmp"
    )

    temp_manifest = OUTPUT_MANIFEST.with_name(
        OUTPUT_MANIFEST.name + ".tmp"
    )

    manifest_rows = []
    total_records = 0

    try:

        with temp_fasta.open(
            "w",
            encoding="utf-8"
        ) as out:

            for index, item in enumerate(
                sources,
                start=1
            ):

                species = item["species"]
                assembly = item["assembly"]
                source = item["path"]

                print(
                    f"[{index}/70] "
                    f"{species}: {assembly}"
                )

                records = read_fasta(source)

                if not records:
                    raise ValueError(
                        f"Üres FASTA: {source}"
                    )

                for original_header, sequence in records:

                    if not sequence:
                        raise ValueError(
                            f"Üres szekvencia: {source}"
                        )

                    invalid = set(sequence) - VALID_BASES

                    if invalid:
                        raise ValueError(
                            f"Érvénytelen bázisok: "
                            f"{invalid} in {source}"
                        )

                    chromosome_accession = (
                        original_header.split()[0]
                    )

                    new_header = (
                        f">{chromosome_accession} "
                        f"[class=chromosome] "
                        f"[species={species}] "
                        f"[assembly={assembly}]"
                    )

                    out.write(new_header + "\n")

                    for i in range(0, len(sequence), 80):

                        out.write(
                            sequence[i:i + 80] + "\n"
                        )

                    manifest_rows.append({
                        "class": "chromosome",
                        "species": species,
                        "assembly_accession": assembly,
                        "chromosome_accession": (
                            chromosome_accession
                        ),
                        "length_bp": len(sequence),
                        "source_fasta": str(source)
                    })

                    total_records += 1

                print(
                    f"   Kromoszómarekordok: {len(records)}"
                )

        # ==================================================
        # WRITE MANIFEST
        # ==================================================

        with temp_manifest.open(
            "w",
            encoding="utf-8",
            newline=""
        ) as f:

            fields = [
                "class",
                "species",
                "assembly_accession",
                "chromosome_accession",
                "length_bp",
                "source_fasta"
            ]

            writer = csv.DictWriter(
                f,
                fieldnames=fields,
                delimiter="\t"
            )

            writer.writeheader()
            writer.writerows(manifest_rows)

        # Replace final files only after successful processing.

        temp_fasta.replace(OUTPUT_FASTA)

        temp_manifest.replace(OUTPUT_MANIFEST)

    except Exception:

        temp_fasta.unlink(missing_ok=True)
        temp_manifest.unlink(missing_ok=True)

        raise

    # ==================================================
    # SUMMARY
    # ==================================================

    print("\n" + "=" * 65)
    print("EGYESÍTÉS SIKERES")
    print("=" * 65)

    print("Kiválasztott genomok:", len(selected))
    print("Feldolgozott assemblyk:", len(sources))
    print("FASTA-rekordok:", total_records)

    print("\nFájlok:")
    print("FASTA:", OUTPUT_FASTA)
    print("Manifest:", OUTPUT_MANIFEST)

    print("\nFájlméret:", round(
        OUTPUT_FASTA.stat().st_size / (1024 ** 2), 2
    ), "MB")

    print("\nMinden szekvencia érvényes nukleotidokat tartalmazott.")

    if total_records != 70:
        print(
            "\nFIGYELEM: 70 assembly van, de "
            f"{total_records} kromoszómarekord készült."
        )
        print(
            "Az assemblyk és a kromoszómarekordok "
            "kapcsolata a manifestben követhető."
        )


if __name__ == "__main__":
    main()
