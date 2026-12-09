
#!/usr/bin/env python3

import csv
import re
import sys
from pathlib import Path
from collections import Counter


# ==================================================
# 1. INPUT FILES
# ==================================================

CHROMOSOME_MANIFEST = Path(
    "data/metadata/chromosomes/chromosomes_70_manifest.tsv"
)

PLASMID_MANIFEST = Path(
    "data/metadata/plasmids/plasmid_fasta_download_manifest.tsv"
)

PHAGE_MANIFEST = Path(
    "data/metadata/phages/phage_download_manifest.tsv"
)

PHAGE_MAPPING = Path(
    "data/metadata/phages/phage_representatives_votu_mapping.tsv"
)


# ==================================================
# 2. FASTA FILES
# ==================================================

FASTA_FILES = {
    "chromosome": Path(
        "data/processed/chromosomes/chromosomes_70.fasta"
    ),
    "plasmid": Path(
        "data/processed/plasmids/plasmids_70.fasta"
    ),
    "phage": Path(
        "data/processed/phages/phages_70.fasta"
    )
}


# ==================================================
# 3. OUTPUT
# ==================================================

OUTPUT = Path(
    "data/metadata/combined_sequence_manifest.tsv"
)

EXPECTED_PER_CLASS = 70

FIELDS = [
    "sample_id",
    "class",
    "host_species",
    "host_species_raw",
    "sequence_accession",
    "assembly_accession",
    "votu_id",
    "source_dataset",
    "length_bp",
    "quality",
    "fasta_file",
    "fasta_record_id",
    "source_fasta",
    "source_manifest"
]


# ==================================================
# 4. SPECIES NORMALIZATION
# ==================================================

CHROMOSOME_SPECIES = {
    "abaumannii": "Acinetobacter baumannii",
    "ecloacae": "Enterobacter cloacae",
    "ecoli": "Escherichia coli",
    "efaecium": "Enterococcus faecium",
    "kpneumoniae": "Klebsiella pneumoniae",
    "paeruginosa": "Pseudomonas aeruginosa",
    "saureus": "Staphylococcus aureus"
}


def normalize_species(value):

    value = value.strip()

    # Remove a trailing NCBI taxonomy ID, e.g. (562).
    value = re.sub(r"\s+\(\d+\)$", "", value)

    return value.strip()


# ==================================================
# 5. GENERAL HELPERS
# ==================================================

def read_tsv(path, required_columns):

    if not path.exists():
        raise FileNotFoundError(
            f"Hiányzó bemeneti fájl: {path}"
        )

    with path.open(
        encoding="utf-8-sig",
        newline=""
    ) as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        columns = reader.fieldnames or []

        missing = set(required_columns) - set(columns)

        if missing:
            raise ValueError(
                f"Hiányzó oszlopok a {path} fájlban: "
                f"{sorted(missing)}"
            )

        return list(reader)


def count_fasta_records(path):

    if not path.exists():
        raise FileNotFoundError(
            f"Hiányzó FASTA: {path}"
        )

    with path.open(encoding="utf-8") as f:

        return sum(
            1 for line in f
            if line.startswith(">")
        )


def make_row(
    sample_id,
    class_name,
    host_species,
    host_species_raw,
    accession,
    assembly_accession,
    votu_id,
    dataset,
    length,
    quality,
    fasta_file,
    fasta_record_id,
    source_fasta,
    source_manifest
):

    return {
        "sample_id": sample_id,
        "class": class_name,
        "host_species": host_species,
        "host_species_raw": host_species_raw,
        "sequence_accession": accession,
        "assembly_accession": assembly_accession,
        "votu_id": votu_id,
        "source_dataset": dataset,
        "length_bp": length,
        "quality": quality,
        "fasta_file": str(fasta_file),
        "fasta_record_id": fasta_record_id,
        "source_fasta": source_fasta,
        "source_manifest": str(source_manifest)
    }


# ==================================================
# 6. LOAD PHAGE MAPPING
# ==================================================

def load_phage_mapping():

    rows = read_tsv(
        PHAGE_MAPPING,
        ["Phage_ID", "Target_species", "votu_id", "dataset"]
    )

    mapping = {}

    for row in rows:

        phage_id = row["Phage_ID"].strip()
        species = normalize_species(
            row["Target_species"]
        )

        if not phage_id or not species:
            continue

        entry = mapping.setdefault(
            phage_id,
            {
                "species": set(),
                "votu_ids": set(),
                "datasets": set()
            }
        )

        entry["species"].add(species)

        if row["votu_id"].strip():
            entry["votu_ids"].add(
                row["votu_id"].strip()
            )

        if row["dataset"].strip():
            entry["datasets"].add(
                row["dataset"].strip()
            )

    conflicts = {
        phage: entry["species"]
        for phage, entry in mapping.items()
        if len(entry["species"]) > 1
    }

    if conflicts:
        raise ValueError(
            f"Ellentmondó gazdafaj-hozzárendelések: {conflicts}"
        )

    print("Phage mapping egyedi Phage_ID-k:", len(mapping))

    return mapping


# ==================================================
# 7. CHROMOSOME METADATA
# ==================================================

def load_chromosomes():

    required = [
        "class",
        "species",
        "assembly_accession",
        "chromosome_accession",
        "length_bp",
        "source_fasta"
    ]

    rows = read_tsv(
        CHROMOSOME_MANIFEST,
        required
    )

    results = []

    for row in rows:

        assembly = row["assembly_accession"].strip()
        chromosome = row["chromosome_accession"].strip()
        species_id = row["species"].strip()

        if species_id not in CHROMOSOME_SPECIES:
            raise ValueError(
                f"Ismeretlen kromoszóma-fajazonosító: {species_id}"
            )

        length = int(row["length_bp"])

        results.append(
            make_row(
                sample_id=f"chromosome|{assembly}",
                class_name="chromosome",
                host_species=CHROMOSOME_SPECIES[species_id],
                host_species_raw=species_id,
                accession=chromosome,
                assembly_accession=assembly,
                votu_id="",
                dataset="NCBI",
                length=length,
                quality="",
                fasta_file=FASTA_FILES["chromosome"],
                fasta_record_id=chromosome,
                source_fasta=row["source_fasta"].strip(),
                source_manifest=CHROMOSOME_MANIFEST
            )
        )

    return results


# ==================================================
# 8. PLASMID METADATA
# ==================================================

def load_plasmids():

    required = [
        "HOST_SPECIES",
        "NUCCORE_ACC",
        "EXPECTED_LENGTH",
        "FASTA_LENGTH",
        "LENGTH_MATCH",
        "FASTA_HEADER"
    ]

    rows = read_tsv(
        PLASMID_MANIFEST,
        required
    )

    results = []

    for row in rows:

        accession = row["NUCCORE_ACC"].strip()
        raw_species = row["HOST_SPECIES"].strip()
        species = normalize_species(raw_species)

        expected = int(row["EXPECTED_LENGTH"])
        observed = int(row["FASTA_LENGTH"])

        if row["LENGTH_MATCH"].strip().upper() != "YES":
            raise ValueError(
                f"Plazmid hosszellenőrzési hiba: {accession}"
            )

        if expected != observed:
            raise ValueError(
                f"Plazmid hosszeltérés: {accession}"
            )

        header = row["FASTA_HEADER"].strip()

        record_id = header.split()[0].lstrip(">")

        results.append(
            make_row(
                sample_id=f"plasmid|{accession}",
                class_name="plasmid",
                host_species=species,
                host_species_raw=raw_species,
                accession=accession,
                assembly_accession="",
                votu_id="",
                dataset="PLSDB2",
                length=expected,
                quality="",
                fasta_file=FASTA_FILES["plasmid"],
                fasta_record_id=record_id,
                source_fasta="",
                source_manifest=PLASMID_MANIFEST
            )
        )

    return results


# ==================================================
# 9. PHAGE METADATA
# ==================================================

def load_phages(mapping):

    required = [
        "Phage_ID",
        "accession",
        "dataset",
        "length_bp",
        "quality"
    ]

    rows = read_tsv(
        PHAGE_MANIFEST,
        required
    )

    results = []

    for row in rows:

        phage_id = row["Phage_ID"].strip()
        accession = row["accession"].strip()

        if phage_id not in mapping:
            raise ValueError(
                f"Hiányzó Phage_ID a mappingben: {phage_id}"
            )

        entry = mapping[phage_id]

        species = sorted(entry["species"])[0]

        datasets = set(entry["datasets"])

        if row["dataset"].strip():
            datasets.add(row["dataset"].strip())

        votu_ids = sorted(entry["votu_ids"])

        results.append(
            make_row(
                sample_id=f"phage|{phage_id}",
                class_name="phage",
                host_species=species,
                host_species_raw=species,
                accession=accession,
                assembly_accession="",
                votu_id=";".join(votu_ids),
                dataset=";".join(sorted(datasets)),
                length=int(row["length_bp"]),
                quality=row["quality"].strip(),
                fasta_file=FASTA_FILES["phage"],
                fasta_record_id=accession,
                source_fasta="",
                source_manifest=PHAGE_MANIFEST
            )
        )

    return results


# ==================================================
# 10. MAIN
# ==================================================

def main():

    print("=" * 65)
    print("KÖZÖS GENOMIKAI METADATA-TÁBLA ELŐÁLLÍTÁSA")
    print("=" * 65)

    # Check consolidated FASTA files.

    print("\nFASTA állományok ellenőrzése:")

    for class_name, path in FASTA_FILES.items():

        count = count_fasta_records(path)

        print(f"  {class_name}: {count} rekord")

        if count != EXPECTED_PER_CLASS:
            raise ValueError(
                f"{class_name}: {count} FASTA-rekord "
                f"található, 70 helyett."
            )

    # Load the three classes.

    print("\nMetadata betöltése...")

    mapping = load_phage_mapping()

    chromosomes = load_chromosomes()
    plasmids = load_plasmids()
    phages = load_phages(mapping)

    # Validate class sizes.

    class_results = {
        "chromosome": chromosomes,
        "plasmid": plasmids,
        "phage": phages
    }

    for class_name, records in class_results.items():

        if len(records) != EXPECTED_PER_CLASS:

            raise ValueError(
                f"{class_name}: {len(records)} rekord "
                f"található, 70 helyett."
            )

    combined = (
        chromosomes +
        plasmids +
        phages
    )

    # Check unique sample identifiers.

    sample_ids = [
        row["sample_id"] for row in combined
    ]

    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError(
            "Duplikált sample_id található!"
        )

    # Write combined metadata.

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
            fieldnames=FIELDS,
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(combined)

    # ==================================================
    # SUMMARY
    # ==================================================

    print("\n" + "=" * 65)
    print("EGYESÍTÉS SIKERES")
    print("=" * 65)

    print("Összes minta:", len(combined))

    for class_name, records in class_results.items():
        print(f"{class_name}: {len(records)}")

    print("\nGazdafajok szerinti eloszlás:")

    species_counts = Counter(
        row["host_species"]
        for row in combined
    )

    for species, count in sorted(species_counts.items()):
        print(f"  {species}: {count}")

    print("\nKimeneti fájl:")
    print(OUTPUT)

    print("\nOszlopok:", len(FIELDS))

    print("\nA három eredeti FASTA külön maradt.")
    print("A train/test felosztás még nem történt meg.")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"\nHIBA: {error}", file=sys.stderr)
        sys.exit(1)
