
import csv
import time
import urllib.parse
import urllib.request
from pathlib import Path
from collections import defaultdict

INPUT = Path(
    "data/metadata/plasmids/"
    "plasmid_representatives_10_provisional.tsv"
)

RAW_DIR = Path("data/raw/plasmids/fasta_by_species")
PROCESSED_DIR = Path("data/processed/plasmids")
MANIFEST = Path(
    "data/metadata/plasmids/plasmid_fasta_download_manifest.tsv"
)

EFETCH_URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
)

SPECIES_SLUGS = {
    "Escherichia coli (562)": "ecoli",
    "Enterococcus faecium (1352)": "efaecium",
    "Staphylococcus aureus (1280)": "saureus",
    "Klebsiella pneumoniae (573)": "kpneumoniae",
    "Acinetobacter baumannii (470)": "abaumannii",
    "Pseudomonas aeruginosa (287)": "paeruginosa",
    "Enterobacter cloacae (550)": "ecloacae",
}


def parse_fasta(text):
    records = {}
    header = None
    sequence = []

    for line in text.splitlines():
        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            if header is not None:
                accession = header.split()[0]
                records[accession] = (header, "".join(sequence))

            header = line[1:].strip()
            sequence = []
        elif header is not None:
            sequence.append(line)

    if header is not None:
        accession = header.split()[0]
        records[accession] = (header, "".join(sequence))

    return records


def fetch_fastas(accessions):
    payload = {
        "db": "nuccore",
        "id": ",".join(accessions),
        "rettype": "fasta",
        "retmode": "text",
        "tool": "plasmid_fasta_download",
    }

    data = urllib.parse.urlencode(payload).encode("utf-8")

    request = urllib.request.Request(
        EFETCH_URL,
        data=data,
        headers={
            "User-Agent": "PlasmidSequenceCollection/1.0",
            "Content-Type": "application/x-www-form-urlencoded",
        },
    )

    for attempt in range(3):
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                result = response.read().decode("utf-8")

            if not result.strip().startswith(">"):
                raise RuntimeError(
                    "Az NCBI válasza nem tartalmaz FASTA rekordokat."
                )

            return parse_fasta(result)

        except Exception as error:
            if attempt == 2:
                raise RuntimeError(
                    f"Letöltési hiba: {error}"
                ) from error

            print(f"  Hiba, újrapróbálkozás: {error}")
            time.sleep(3 * (attempt + 1))


def main():
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)

    species_rows = defaultdict(list)

    with INPUT.open(encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file, delimiter="\t")

        for row in reader:
            species_rows[row["HOST_SPECIES"]].append(row)

    combined_records = []
    manifest_rows = []
    downloaded_total = 0

    for species, slug in SPECIES_SLUGS.items():
        rows = species_rows.get(species, [])

        if len(rows) != 10:
            raise SystemExit(
                f"HIBA: {species}: {len(rows)} rekord található, "
                "a várt érték 10."
            )

        accessions = [row["NUCCORE_ACC"] for row in rows]

        if len(set(accessions)) != 10:
            raise SystemExit(
                f"HIBA: Ismétlődő accession: {species}"
            )

        print(f"\nLetöltés: {species} ({len(accessions)} szekvencia)")

        records = fetch_fastas(accessions)

        missing = set(accessions) - set(records)
        extra = set(records) - set(accessions)

        if missing or extra:
            raise SystemExit(
                f"HIBA {species} esetén.\n"
                f"Hiányzó: {missing}\n"
                f"Váratlan: {extra}"
            )

        species_fasta = []

        for row in rows:
            accession = row["NUCCORE_ACC"]
            header, sequence = records[accession]

            expected_length = int(float(row["Length"]))
            observed_length = len(sequence)

            if expected_length != observed_length:
                raise SystemExit(
                    f"HOSSZELTÉRÉS: {accession}: "
                    f"PLSDB={expected_length}, NCBI={observed_length}"
                )

            fasta_record = f">{header}\n"

            # FASTA formázás 80 karakteres sorokra
            fasta_record += "\n".join(
                sequence[i:i + 80]
                for i in range(0, len(sequence), 80)
            ) + "\n"

            species_fasta.append(fasta_record)
            combined_records.append(
                (species, accession, fasta_record)
            )

            manifest_rows.append({
                "HOST_SPECIES": species,
                "NUCCORE_ACC": accession,
                "EXPECTED_LENGTH": expected_length,
                "FASTA_LENGTH": observed_length,
                "LENGTH_MATCH": "YES",
                "FASTA_HEADER": header,
            })

        output = RAW_DIR / f"{slug}.fasta"
        output.write_text(
            "".join(species_fasta),
            encoding="utf-8"
        )

        downloaded_total += len(records)

        print(f"  Letöltve és ellenőrizve: {len(records)}")
        print(f"  Fájl: {output}")

        time.sleep(0.5)

    # Összesített FASTA
    combined_path = PROCESSED_DIR / "plasmids_70.fasta"

    combined_path.write_text(
        "".join(record[2] for record in combined_records),
        encoding="utf-8"
    )

    # Letöltési jegyzék
    with MANIFEST.open("w", encoding="utf-8", newline="") as file:
        fields = [
            "HOST_SPECIES",
            "NUCCORE_ACC",
            "EXPECTED_LENGTH",
            "FASTA_LENGTH",
            "LENGTH_MATCH",
            "FASTA_HEADER",
        ]

        writer = csv.DictWriter(
            file,
            fieldnames=fields,
            delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(manifest_rows)

    print("\n" + "=" * 60)
    print("LETÖLTÉS BEFEJEZVE")
    print("Összes letöltött plazmid:", downloaded_total)
    print("Összesített FASTA:", combined_path)
    print("Ellenőrzési jegyzék:", MANIFEST)
    print("Minden szekvencia hossza egyezik a PLSDB metaadatával.")


if __name__ == "__main__":
    main()
