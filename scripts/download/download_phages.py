
import argparse
import asyncio
import csv
import hashlib
import json
import os
import re
from pathlib import Path

import httpx2
from mcp import ClientSession
from mcp.client.streamable_http import streamable_http_client


# ==================================================
# 1. BEÁLLÍTÁSOK
# ==================================================

API_URL = "https://phageagent.deepomics.org/mcp"

MANIFEST = Path(
    "data/metadata/phages/phage_download_manifest.tsv"
)

RAW_DIR = Path("data/raw/phages")

OUTPUT_DIR = RAW_DIR / "fasta"

METADATA_DIR = Path("data/metadata/phages")

LOG_FILE = METADATA_DIR / "download_log.tsv"

REPORT_FILE = METADATA_DIR / "validation_report.tsv"

MAX_API_BASES = 200000

VALID_BASES = re.compile(r"[ACGTRYSWKMBDHVN]+")

LOG_FIELDS = [
    "Phage_ID",
    "accession",
    "dataset",
    "status",
    "fasta_path",
    "error"
]

REPORT_FIELDS = [
    "Phage_ID",
    "accession",
    "dataset",
    "expected_length_bp",
    "observed_length_bp",
    "quality",
    "status",
    "length_match",
    "sequence_valid",
    "sha256",
    "fasta_path",
    "error"
]


# ==================================================
# 2. FASTA SEGÉDFÜGGVÉNYEK
# ==================================================

def safe_filename(value):

    return re.sub(
        r"[^A-Za-z0-9._-]+",
        "_",
        value
    )


def read_fasta(path):

    """Egyetlen rekordot tartalmazó FASTA beolvasása."""

    try:
        header = None
        sequence_parts = []

        with open(path, encoding="utf-8") as f:

            for line in f:

                line = line.strip()

                if not line:
                    continue

                if line.startswith(">"):

                    if header is not None:
                        return None

                    header = line[1:].strip()

                else:

                    sequence_parts.append(line)

        if not header:
            return None

        sequence = "".join(sequence_parts).upper()

        return header, sequence

    except (OSError, UnicodeError):
        return None


def write_fasta(path, header, sequence):

    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    if not header.startswith(">"):
        header = ">" + header

    with path.open("w", encoding="utf-8") as f:

        f.write(header + "\n")

        for i in range(0, len(sequence), 80):

            f.write(
                sequence[i:i + 80] + "\n"
            )


def find_existing_fasta(accession, expected_length):

    """
    Megkeresi a projektben már meglévő,
    megfelelő azonosítójú és hosszúságú FASTA-t.
    """

    for path in sorted(RAW_DIR.rglob("*")):

        if not path.is_file():
            continue

        if path.suffix.lower() not in {
            ".fasta", ".fa", ".fna"
        }:
            continue

        parsed = read_fasta(path)

        if parsed is None:
            continue

        header, sequence = parsed

        if not header.startswith(accession):
            continue

        if len(sequence) != expected_length:
            continue

        if not VALID_BASES.fullmatch(sequence):
            continue

        return path, header, sequence

    return None


# ==================================================
# 3. API VÁLASZ FELDOLGOZÁSA
# ==================================================

def find_sequence_payload(obj):

    """
    Rekurzívan megkeresi a header és sequence
    mezőket tartalmazó JSON-objektumot.
    """

    if isinstance(obj, dict):

        if "header" in obj and "sequence" in obj:
            return obj

        for value in obj.values():

            found = find_sequence_payload(value)

            if found is not None:
                return found

    elif isinstance(obj, list):

        for value in obj:

            found = find_sequence_payload(value)

            if found is not None:
                return found

    elif isinstance(obj, str):

        try:

            parsed = json.loads(obj)

            return find_sequence_payload(parsed)

        except (json.JSONDecodeError, TypeError):
            pass

    return None


async def download_sequence(session, accession, expected_length):

    """Egyetlen FASTA-szekvencia lekérése a PhageAgenttől."""

    for attempt in range(1, 4):

        try:

            result = await session.call_tool(

                "get_sequence",

                {
                    "accession": accession,
                    "max_bases": expected_length
                }
            )

            if result.is_error:

                messages = [
                    item.text
                    for item in result.content
                    if hasattr(item, "text")
                ]

                raise RuntimeError(
                    "; ".join(messages) or "API-hiba"
                )

            payload = None

            # Strukturált válasz ellenőrzése

            structured = getattr(
                result,
                "structuredContent",
                None
            )

            if structured is not None:

                payload = find_sequence_payload(
                    structured
                )

            # Szöveges válasz ellenőrzése

            if payload is None:

                for item in result.content:

                    if hasattr(item, "text"):

                        payload = find_sequence_payload(
                            item.text
                        )

                        if payload is not None:
                            break

            if payload is None:

                raise RuntimeError(
                    "Nem található header és sequence "
                    "az API válaszában."
                )

            header = payload["header"]

            sequence = payload["sequence"]

            if not isinstance(header, str):
                raise RuntimeError("Érvénytelen FASTA-header.")

            if not isinstance(sequence, str):
                raise RuntimeError("Érvénytelen sequence mező.")

            sequence = "".join(
                sequence.split()
            ).upper()

            return header, sequence

        except Exception as error:

            if attempt == 3:
                raise RuntimeError(
                    f"3 próbálkozás után sikertelen: {error}"
                ) from error

            print(
                f"  Próba {attempt} sikertelen: {error}"
            )

            await asyncio.sleep(attempt * 2)


# ==================================================
# 4. NAPLÓZÁS
# ==================================================

def write_reports(results):

    METADATA_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    with LOG_FILE.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=LOG_FIELDS,
            delimiter="\t",
            extrasaction="ignore"
        )

        writer.writeheader()
        writer.writerows(results)

    with REPORT_FILE.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=REPORT_FIELDS,
            delimiter="\t",
            extrasaction="ignore"
        )

        writer.writeheader()
        writer.writerows(results)


def create_result(
    record,
    status,
    observed_length="",
    length_match="",
    sequence_valid="",
    checksum="",
    fasta_path="",
    error=""
):

    return {
        "Phage_ID": record["Phage_ID"],
        "accession": record["accession"],
        "dataset": record["dataset"],
        "expected_length_bp": record["length_bp"],
        "observed_length_bp": observed_length,
        "quality": record["quality"],
        "status": status,
        "length_match": length_match,
        "sequence_valid": sequence_valid,
        "sha256": checksum,
        "fasta_path": str(fasta_path),
        "error": str(error)[:1000]
    }


# ==================================================
# 5. MANIFEST BEOLVASÁSA
# ==================================================

def load_manifest():

    if not MANIFEST.exists():

        raise FileNotFoundError(
            f"A manifest nem található: {MANIFEST}"
        )

    records = []

    with MANIFEST.open(
        encoding="utf-8",
        newline=""
    ) as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        required = {
            "Phage_ID",
            "accession",
            "dataset",
            "length_bp",
            "quality"
        }

        if not required.issubset(reader.fieldnames or []):

            raise ValueError(
                "Hiányzó oszlop a manifest fájlban!"
            )

        seen = set()

        for row in reader:

            accession = row["accession"].strip()

            if not accession:
                continue

            if accession in seen:

                raise ValueError(
                    f"Duplikált accession a manifestben: "
                    f"{accession}"
                )

            seen.add(accession)

            records.append({
                "Phage_ID": row["Phage_ID"].strip(),
                "accession": accession,
                "dataset": row["dataset"].strip(),
                "length_bp": int(row["length_bp"]),
                "quality": row["quality"].strip()
            })

    return records


# ==================================================
# 6. LETÖLTÉSI FOLYAMAT
# ==================================================

async def main():

    parser = argparse.ArgumentParser(
        description="PhageScope reprezentáns fágok FASTA-letöltése"
    )

    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Csak ennyi új FASTA letöltése teszteléshez."
    )

    args = parser.parse_args()

    token = os.environ.get(
        "PHAGEAGENT_MCP_TOKEN"
    )

    if not token:

        raise RuntimeError(
            "Hiányzik a PHAGEAGENT_MCP_TOKEN!"
        )

    records = load_manifest()

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    print("=" * 65)
    print("PHAGESCOPE FASTA LETÖLTÉS")
    print("=" * 65)

    print("Manifest rekordok:", len(records))

    results = []
    pending = []

    # Korábban letöltött szekvenciák felismerése

    print("\nMeglévő FASTA-k ellenőrzése...")

    for record in records:

        accession = record["accession"]

        expected = record["length_bp"]

        destination = (
            OUTPUT_DIR /
            (safe_filename(accession) + ".fasta")
        )

        existing = find_existing_fasta(
            accession,
            expected
        )

        if existing is not None:

            source_path, header, sequence = existing

            write_fasta(
                destination,
                header,
                sequence
            )

            checksum = hashlib.sha256(
                sequence.encode("ascii")
            ).hexdigest()

            result = create_result(
                record,
                status="REUSED_LOCAL",
                observed_length=len(sequence),
                length_match="YES",
                sequence_valid="YES",
                checksum=checksum,
                fasta_path=destination
            )

            results.append(result)

            print(f"  Már rendelkezésre áll: {accession}")

        elif expected > MAX_API_BASES:

            results.append(
                create_result(
                    record,
                    status="SKIPPED_API_LIMIT",
                    error=(
                        f"A szekvencia {expected} bp, "
                        f"az API maximuma {MAX_API_BASES} bp."
                    )
                )
            )

        else:

            pending.append(record)

    print("\nMár meglévő FASTA-k:", len(results))
    print("Új letöltésre vár:", len(pending))

    # Korlátozott próba vagy teljes letöltés

    if args.limit is not None:

        if args.limit < 1:
            raise ValueError("--limit legalább 1 legyen.")

        selected = pending[:args.limit]

    else:

        selected = pending

    not_attempted = len(pending) - len(selected)

    if not selected:

        write_reports(results)

        print("\nNincs új letöltendő rekord.")

        has_incomplete_records = any(
            result["status"] in {"ERROR", "SKIPPED_API_LIMIT"}
            for result in results
        )

        return 1 if has_incomplete_records else 0

    # API-kapcsolat

    async with httpx2.AsyncClient(

        headers={
            "Authorization": f"Bearer {token}"
        },

        timeout=httpx2.Timeout(
            30,
            read=300
        )

    ) as http_client:

        async with streamable_http_client(

            API_URL,
            http_client=http_client

        ) as (read_stream, write_stream):

            async with ClientSession(

                read_stream,
                write_stream

            ) as session:

                await session.initialize()

                tools = await session.list_tools()

                tool_names = [
                    tool.name for tool in tools.tools
                ]

                if "get_sequence" not in tool_names:

                    raise RuntimeError(
                        "A get_sequence API-eszköz nem elérhető!"
                    )

                print("\nAPI-kapcsolat sikeres.")

                total = len(selected)

                for index, record in enumerate(
                    selected,
                    start=1
                ):

                    accession = record["accession"]

                    expected = record["length_bp"]

                    destination = (
                        OUTPUT_DIR /
                        (safe_filename(accession) + ".fasta")
                    )

                    print(
                        f"\n[{index}/{total}] {accession}"
                    )

                    try:

                        header, sequence = await download_sequence(
                            session,
                            accession,
                            expected
                        )

                        normalized_header = (
                            header.lstrip(">").strip()
                        )

                        if not normalized_header.startswith(
                            accession
                        ):

                            raise RuntimeError(
                                f"Header-eltérés: {header}"
                            )

                        if len(sequence) != expected:

                            raise RuntimeError(
                                f"Hosszel térés: "
                                f"várt {expected}, kapott {len(sequence)}"
                            )

                        if not VALID_BASES.fullmatch(sequence):

                            raise RuntimeError(
                                "Érvénytelen nukleotidkarakter!"
                            )

                        write_fasta(
                            destination,
                            header,
                            sequence
                        )

                        checksum = hashlib.sha256(
                            sequence.encode("ascii")
                        ).hexdigest()

                        result = create_result(
                            record,
                            status="DOWNLOADED",
                            observed_length=len(sequence),
                            length_match="YES",
                            sequence_valid="YES",
                            checksum=checksum,
                            fasta_path=destination
                        )

                        print(
                            f"  OK: {len(sequence)} bp"
                        )

                    except Exception as error:

                        result = create_result(
                            record,
                            status="ERROR",
                            fasta_path="",
                            error=error
                        )

                        print("  HIBA:", error)

                    results.append(result)

                    # Minden rekord után mentjük a naplót

                    write_reports(results)

                    # Kíméletes lekérdezési ütemezés

                    await asyncio.sleep(0.5)

    # ==================================================
    # 7. ÖSSZESÍTÉS
    # ==================================================

    successful = sum(
        1 for r in results
        if r["status"] in {
            "DOWNLOADED",
            "REUSED_LOCAL"
        }
    )

    downloaded = sum(
        1 for r in results
        if r["status"] == "DOWNLOADED"
    )

    reused = sum(
        1 for r in results
        if r["status"] == "REUSED_LOCAL"
    )

    failed = sum(
        1 for r in results
        if r["status"] == "ERROR"
    )

    skipped = sum(
        1 for r in results
        if r["status"] == "SKIPPED_API_LIMIT"
    )

    print("\n" + "=" * 65)
    print("LETÖLTÉSI ÖSSZESÍTÉS")
    print("=" * 65)

    print("Manifest rekordok:", len(records))
    print("Sikeres összesen:", successful)
    print("Új letöltések:", downloaded)
    print("Meglévő FASTA-k:", reused)
    print("Sikertelen:", failed)
    print("API-limit miatt kihagyva:", skipped)
    print("Most nem próbált:", not_attempted)

    print("\nLetöltési napló:", LOG_FILE)
    print("Validációs riport:", REPORT_FILE)

    print("\nFasta könyvtár:", OUTPUT_DIR)

    print("=" * 65)


    return 1 if failed > 0 or skipped > 0 else 0


if __name__ == "__main__":

    raise SystemExit(asyncio.run(main()))
