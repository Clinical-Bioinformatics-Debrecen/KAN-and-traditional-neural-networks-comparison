
#!/usr/bin/env python3

import csv
import sys
import itertools

from pathlib import Path
from collections import Counter, defaultdict

import numpy as np
from scipy.sparse import csr_matrix, save_npz


# ============================================================
# CONFIGURATION
# ============================================================

INPUT_DIR = Path(
    "data/processed/fragments_1000bp"
)

OUTPUT_DIR = Path(
    "data/processed/kmer_features"
)

K_VALUES = [3, 4, 5, 6, 7]

CLASSES = {
    "chromosome": 0,
    "plasmid": 1,
    "phage": 2
}

EXPECTED_COUNTS = {
    "train": 6180,
    "test": 1143
}


# Nucleotide encoding:
# A = 0, C = 1, G = 2, T = 3

BASE_LOOKUP = np.full(256, 255, dtype=np.uint8)

BASE_LOOKUP[ord("A")] = 0
BASE_LOOKUP[ord("C")] = 1
BASE_LOOKUP[ord("G")] = 2
BASE_LOOKUP[ord("T")] = 3


# ============================================================
# FASTA READER
# ============================================================

def read_fasta(path):

    header = None
    parts = []

    with path.open(encoding="utf-8") as f:

        for line in f:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if header is not None:

                    yield header.split()[0], "".join(parts).upper()

                header = line[1:]
                parts = []

            else:

                parts.append(line)

        if header is not None:

            yield header.split()[0], "".join(parts).upper()


# ============================================================
# LOAD FRAGMENT METADATA
# ============================================================

def load_metadata():

    path = INPUT_DIR / "fragment_manifest.tsv"

    if not path.exists():
        raise FileNotFoundError(path)

    with path.open(
        encoding="utf-8-sig",
        newline=""
    ) as f:

        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)

    metadata = {}

    required = {
        "fragment_id",
        "sample_id",
        "class",
        "host_species",
        "group_id",
        "split",
        "length_bp"
    }

    if not required.issubset(reader.fieldnames or []):
        raise ValueError("Hiányzó manifest-oszlopok.")

    for row in rows:

        fragment_id = row["fragment_id"]

        if fragment_id in metadata:
            raise ValueError(
                f"Duplikált fragment ID: {fragment_id}"
            )

        if row["class"] not in CLASSES:
            raise ValueError(
                f"Ismeretlen osztály: {row['class']}"
            )

        if row["split"] not in EXPECTED_COUNTS:
            raise ValueError(
                f"Ismeretlen split: {row['split']}"
            )

        metadata[fragment_id] = row

    if len(metadata) != 7323:
        raise ValueError(
            f"7323 fragmentum helyett {len(metadata)} található."
        )

    return metadata


# ============================================================
# ENCODE K-MERS
# ============================================================

def encode_kmers(sequence, k):
    """
    Return unique k-mer indices and normalized frequencies.

    Feature order follows lexicographical A,C,G,T ordering.
    """

    encoded_bases = np.frombuffer(
        sequence.encode("ascii"),
        dtype=np.uint8
    )

    bases = BASE_LOOKUP[encoded_bases]

    if np.any(bases > 3):
        raise ValueError(
            "Érvénytelen bázist tartalmazó fragmentum."
        )

    positions = len(sequence) - k + 1

    encoded_kmers = np.zeros(
        positions,
        dtype=np.uint32
    )

    # Rolling 2-bit encoding.

    for offset in range(k):

        encoded_kmers = (
            (encoded_kmers << 2)
            | bases[offset:offset + positions].astype(
                np.uint32
            )
        )

    unique_indices, counts = np.unique(
        encoded_kmers,
        return_counts=True
    )

    frequencies = (
        counts.astype(np.float32) / positions
    )

    return (
        unique_indices.astype(np.int32),
        frequencies
    )


# ============================================================
# BUILD SPARSE FEATURE MATRIX
# ============================================================

def build_matrix(sequences, k):

    all_indices = []
    all_data = []

    indptr = [0]

    for index, sequence in enumerate(sequences):

        kmers, frequencies = encode_kmers(
            sequence,
            k
        )

        all_indices.append(kmers)
        all_data.append(frequencies)

        indptr.append(
            indptr[-1] + len(kmers)
        )

        if (index + 1) % 1000 == 0:

            print(
                f"    Feldolgozva: {index + 1}/"
                f"{len(sequences)}"
            )

    indices = np.concatenate(all_indices)
    data = np.concatenate(all_data)

    matrix = csr_matrix(
        (
            data,
            indices,
            np.asarray(indptr, dtype=np.int64)
        ),
        shape=(
            len(sequences),
            4 ** k
        ),
        dtype=np.float32
    )

    # Every fragment must have normalized frequencies.

    row_sums = np.asarray(
        matrix.sum(axis=1)
    ).ravel()

    if not np.allclose(
        row_sums,
        1.0,
        atol=1e-6
    ):
        raise ValueError(
            f"Hibás frekvencianormalizálás k={k}"
        )

    return matrix


# ============================================================
# SAVE VOCABULARY
# ============================================================

def save_vocabulary(k):

    path = OUTPUT_DIR / f"k{k}_vocabulary.tsv"

    with path.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as f:

        writer = csv.writer(
            f,
            delimiter="\t"
        )

        writer.writerow([
            "feature_index",
            "kmer"
        ])

        for index, letters in enumerate(
            itertools.product(
                "ACGT",
                repeat=k
            )
        ):

            writer.writerow([
                index,
                "".join(letters)
            ])

    return path


# ============================================================
# SAVE METADATA
# ============================================================

def save_split_metadata(records, split):

    path = OUTPUT_DIR / f"{split}_metadata.tsv"

    fields = [
        "row_index",
        "fragment_id",
        "sample_id",
        "class",
        "class_label",
        "host_species",
        "source_accession",
        "group_id",
        "group_method",
        "window_index",
        "start_0based",
        "end_0based_exclusive",
        "length_bp"
    ]

    with path.open(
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

        for row_index, record in enumerate(records):

            row = record["metadata"]

            output = {
                "row_index": row_index,
                "fragment_id": record["fragment_id"],
                "sample_id": row["sample_id"],
                "class": row["class"],
                "class_label": CLASSES[row["class"]],
                "host_species": row["host_species"],
                "source_accession": row["source_accession"],
                "group_id": row["group_id"],
                "group_method": row["group_method"],
                "window_index": row["window_index"],
                "start_0based": row["start_0based"],
                "end_0based_exclusive": row["end_0based_exclusive"],
                "length_bp": row["length_bp"]
            }

            writer.writerow(output)

    return path


# ============================================================
# MAIN
# ============================================================

def main():

    print("=" * 75)
    print("DNS K-MER FREKVENCIAMÁTRIXOK ELŐÁLLÍTÁSA")
    print("=" * 75)

    if not INPUT_DIR.exists():
        raise FileNotFoundError(INPUT_DIR)

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    metadata = load_metadata()

    print("Metadata-rekordok:", len(metadata))

    records_by_split = {
        "train": [],
        "test": []
    }

    seen = set()

    # --------------------------------------------------------
    # LOAD FRAGMENTS
    # --------------------------------------------------------

    for split in ["train", "test"]:

        fasta_path = (
            INPUT_DIR
            / f"{split}_fragments.fasta"
        )

        print(f"\nFASTA betöltése: {fasta_path}")

        if not fasta_path.exists():
            raise FileNotFoundError(fasta_path)

        for fragment_id, sequence in read_fasta(fasta_path):

            if fragment_id not in metadata:
                raise ValueError(
                    f"Ismeretlen fragment ID: {fragment_id}"
                )

            if fragment_id in seen:
                raise ValueError(
                    f"Duplikált fragment ID: {fragment_id}"
                )

            row = metadata[fragment_id]

            if row["split"] != split:
                raise ValueError(
                    f"Train/test eltérés: {fragment_id}"
                )

            if len(sequence) != 1000:
                raise ValueError(
                    f"Nem 1000 bp-os fragmentum: {fragment_id}"
                )

            if not set(sequence).issubset(set("ACGT")):
                raise ValueError(
                    f"Érvénytelen DNS-szekvencia: {fragment_id}"
                )

            seen.add(fragment_id)

            records_by_split[split].append({
                "fragment_id": fragment_id,
                "sequence": sequence,
                "metadata": row
            })

        observed = len(records_by_split[split])

        expected = EXPECTED_COUNTS[split]

        if observed != expected:
            raise ValueError(
                f"{split}: {expected} helyett {observed} fragmentum."
            )

    if len(seen) != len(metadata):
        raise ValueError(
            f"Nem minden metadata-rekordhoz tartozik FASTA: "
            f"{len(seen)}/{len(metadata)}"
        )

    # --------------------------------------------------------
    # WRITE CLASS LABEL MAPPING
    # --------------------------------------------------------

    label_path = OUTPUT_DIR / "class_labels.tsv"

    with label_path.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as f:

        writer = csv.writer(f, delimiter="\t")

        writer.writerow(["class", "class_label"])

        for cls, label in CLASSES.items():
            writer.writerow([cls, label])

    # --------------------------------------------------------
    # CHECK CLASS BALANCE
    # --------------------------------------------------------

    print("\nOsztályeloszlás:")

    for split, records in records_by_split.items():

        counts = Counter(
            record["metadata"]["class"]
            for record in records
        )

        print(f"\n{split.upper()}")

        if len(set(counts.values())) != 1:
            raise ValueError(
                f"Nem kiegyensúlyozott osztályeloszlás: {counts}"
            )

        for cls in CLASSES:
            print(f"  {cls}: {counts[cls]}")

    # --------------------------------------------------------
    # SAVE ORDERED METADATA
    # --------------------------------------------------------

    for split, records in records_by_split.items():

        save_split_metadata(
            records,
            split
        )

    # --------------------------------------------------------
    # CREATE K-MER MATRICES
    # --------------------------------------------------------

    summary = []

    for k in K_VALUES:

        print("\n" + "=" * 75)
        print(f"{k}-MER FELDOLGOZÁS")
        print("=" * 75)

        vocabulary_path = save_vocabulary(k)

        print("Feature-dimenzió:", 4 ** k)
        print("Szótár:", vocabulary_path)

        for split in ["train", "test"]:

            records = records_by_split[split]

            sequences = [
                record["sequence"]
                for record in records
            ]

            print(f"\n{split.upper()} mátrix készítése...")

            matrix = build_matrix(
                sequences,
                k
            )

            output_path = (
                OUTPUT_DIR
                / f"{split}_k{k}.npz"
            )

            save_npz(
                output_path,
                matrix,
                compressed=True
            )

            row_sums = np.asarray(
                matrix.sum(axis=1)
            ).ravel()

            summary.append({
                "k": k,
                "split": split,
                "samples": matrix.shape[0],
                "features": matrix.shape[1],
                "nonzero_values": matrix.nnz,
                "density_percent": round(
                    100 * matrix.nnz /
                    (matrix.shape[0] * matrix.shape[1]),
                    6
                ),
                "minimum_row_sum": float(row_sums.min()),
                "maximum_row_sum": float(row_sums.max()),
                "file": str(output_path)
            })

            print("  Mátrix:", matrix.shape)
            print("  Nem nulla értékek:", matrix.nnz)
            print(
                "  Sorösszegek:",
                f"{row_sums.min():.6f} – "
                f"{row_sums.max():.6f}"
            )
            print("  Mentve:", output_path)

    # --------------------------------------------------------
    # SAVE SUMMARY
    # --------------------------------------------------------

    summary_path = (
        OUTPUT_DIR
        / "kmer_feature_summary.tsv"
    )

    with summary_path.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(summary[0].keys()),
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(summary)

    # --------------------------------------------------------
    # FINAL REPORT
    # --------------------------------------------------------

    print("\n" + "=" * 75)
    print("K-MER FELDOLGOZÁS SIKERES")
    print("=" * 75)

    print("Fragmentumok:", len(seen))
    print("K-mer méretek:", K_VALUES)

    print("\nFeature-dimenziók:")

    for k in K_VALUES:
        print(f"  {k}-mer: {4 ** k}")

    print("\nTrain fragmentumok: 6180")
    print("Test fragmentumok: 1143")

    print("\nKimeneti könyvtár:")
    print(OUTPUT_DIR)

    print("\nMinden frekvenciavektor normalizált.")
    print("Minden fragmentum pontosan egyszer szerepel.")
    print("A train/test elkülönítés változatlan.")

    print("\nA feldolgozás befejeződött.")


if __name__ == "__main__":

    try:
        main()

    except Exception as error:

        print(f"\nHIBA: {error}", file=sys.stderr)
        sys.exit(1)
