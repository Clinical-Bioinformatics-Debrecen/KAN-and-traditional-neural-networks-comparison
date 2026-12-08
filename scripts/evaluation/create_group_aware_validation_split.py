
#!/usr/bin/env python3

import csv
import sys

from pathlib import Path
from collections import Counter

import numpy as np

from scipy.sparse import load_npz, save_npz

from sklearn.model_selection import StratifiedGroupKFold


# ============================================================
# BEÁLLÍTÁSOK
# ============================================================

RANDOM_SEED = 549
SELECTED_FOLD = 2
N_SPLITS = 5

K_VALUES = [3, 4, 5, 6, 7]

CLASS_NAMES = [
    "chromosome",
    "plasmid",
    "phage"
]

EXPECTED_TRAIN_GENOMES = 167
EXPECTED_TEST_GENOMES = 42

EXPECTED_VALIDATION_GENOMES = 33
EXPECTED_FIT_GENOMES = 134

EXPECTED_VALIDATION_COUNTS = {
    "chromosome": 406,
    "plasmid": 412,
    "phage": 415
}

KMER_DIR = Path(
    "data/processed/kmer_features"
)

SPLIT_DIR = KMER_DIR / "model_splits"

SAMPLE_MANIFEST = Path(
    "data/metadata/train_test_split_manifest.tsv"
)

TRAIN_FRAGMENT_METADATA = (
    KMER_DIR / "train_metadata.tsv"
)

TEST_FRAGMENT_METADATA = (
    KMER_DIR / "test_metadata.tsv"
)

OUTPUT_MANIFEST = Path(
    "data/metadata/model_train_validation_split.tsv"
)


# ============================================================
# TSV SEGÉDFÜGGVÉNYEK
# ============================================================

def read_tsv(path):

    if not path.is_file():
        raise FileNotFoundError(
            f"Hiányzó fájl: {path}"
        )

    with path.open(
        encoding="utf-8-sig",
        newline=""
    ) as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        fields = reader.fieldnames

        if not fields:
            raise ValueError(
                f"Hiányzó fejléc: {path}"
            )

        rows = list(reader)

    return rows, fields


def write_tsv(path, rows, fields):

    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with path.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(rows)


def write_fragment_metadata(path, rows, fields):

    output = []

    for index, row in enumerate(rows):

        new_row = row.copy()

        new_row["row_index"] = str(index)

        output.append(new_row)

    write_tsv(
        path,
        output,
        fields
    )


def check_row_indices(rows, path):

    for index, row in enumerate(rows):

        if int(row["row_index"]) != index:

            raise ValueError(
                f"Hibás row_index: {path}, sor={index}"
            )


# ============================================================
# 1. MINTASZINTŰ METADATA BETÖLTÉSE
# ============================================================

def load_sample_manifest():

    rows, fields = read_tsv(
        SAMPLE_MANIFEST
    )

    required = {
        "sample_id",
        "class",
        "host_species",
        "group_id",
        "split",
        "include_in_modeling"
    }

    if not required.issubset(fields):

        raise ValueError(
            f"Hiányzó oszlopok: {required - set(fields)}"
        )

    eligible = [
        row for row in rows
        if row["include_in_modeling"].strip().lower() == "yes"
    ]

    train_samples = [
        row for row in eligible
        if row["split"] == "train"
    ]

    test_samples = [
        row for row in eligible
        if row["split"] == "test"
    ]

    if len(train_samples) != EXPECTED_TRAIN_GENOMES:

        raise ValueError(
            f"Várt train genomok: {EXPECTED_TRAIN_GENOMES}, "
            f"kapott: {len(train_samples)}"
        )

    if len(test_samples) != EXPECTED_TEST_GENOMES:

        raise ValueError(
            f"Várt test genomok: {EXPECTED_TEST_GENOMES}, "
            f"kapott: {len(test_samples)}"
        )

    sample_ids = [
        row["sample_id"] for row in eligible
    ]

    if len(sample_ids) != len(set(sample_ids)):

        raise ValueError(
            "Ismétlődő sample_id az eredeti manifestben."
        )

    return rows, fields, train_samples, test_samples


# ============================================================
# 2. A RÖGZÍTETT VALIDÁCIÓS FOLD KIVÁLASZTÁSA
# ============================================================

def select_validation_fold(train_samples):

    y = np.array([
        row["class"] + "|" + row["host_species"]
        for row in train_samples
    ])

    groups = np.array([
        row["class"] + "|" + row["group_id"]
        for row in train_samples
    ])

    X = np.zeros(
        (len(train_samples), 1),
        dtype=np.float32
    )

    splitter = StratifiedGroupKFold(
        n_splits=N_SPLITS,
        shuffle=True,
        random_state=RANDOM_SEED
    )

    selected = None

    for fold_number, (train_idx, val_idx) in enumerate(
        splitter.split(X, y, groups),
        start=1
    ):

        if fold_number == SELECTED_FOLD:

            selected = (
                train_idx,
                val_idx
            )

            break

    if selected is None:

        raise RuntimeError(
            "A kiválasztott fold nem található."
        )

    train_idx, val_idx = selected

    fit_samples = [
        train_samples[i]
        for i in train_idx
    ]

    validation_samples = [
        train_samples[i]
        for i in val_idx
    ]

    if len(fit_samples) != EXPECTED_FIT_GENOMES:
        raise ValueError(
            f"Várt fit genomok: {EXPECTED_FIT_GENOMES}, "
            f"kapott: {len(fit_samples)}"
        )

    if len(validation_samples) != EXPECTED_VALIDATION_GENOMES:
        raise ValueError(
            f"Várt validation genomok: "
            f"{EXPECTED_VALIDATION_GENOMES}, "
            f"kapott: {len(validation_samples)}"
        )

    fit_ids = {
        row["sample_id"]
        for row in fit_samples
    }

    validation_ids = {
        row["sample_id"]
        for row in validation_samples
    }

    if fit_ids & validation_ids:
        raise ValueError(
            "Átfedés a fit train és validation minták között."
        )

    return fit_samples, validation_samples


# ============================================================
# 3. GENETIKAI CSOPORTOK ELLENŐRZÉSE
# ============================================================

def check_group_integrity(
    fit_samples,
    validation_samples,
    test_samples
):

    fit_groups = {
        (row["class"], row["group_id"])
        for row in fit_samples
    }

    validation_groups = {
        (row["class"], row["group_id"])
        for row in validation_samples
    }

    test_groups = {
        (row["class"], row["group_id"])
        for row in test_samples
    }

    if fit_groups & validation_groups:

        raise ValueError(
            "Genetikai csoportátfedés a fit train és validation között."
        )

    if (fit_groups | validation_groups) & test_groups:

        raise ValueError(
            "Genetikai csoportátfedés a test és training között."
        )

    print(
        "Minden genetikai csoport elkülönítve maradt."
    )


# ============================================================
# 4. FRAGMENTUM-METADATA BETÖLTÉSE
# ============================================================

def load_fragment_metadata():

    train_rows, train_fields = read_tsv(
        TRAIN_FRAGMENT_METADATA
    )

    test_rows, test_fields = read_tsv(
        TEST_FRAGMENT_METADATA
    )

    check_row_indices(
        train_rows,
        TRAIN_FRAGMENT_METADATA
    )

    check_row_indices(
        test_rows,
        TEST_FRAGMENT_METADATA
    )

    for row in train_rows + test_rows:

        if int(row["length_bp"]) != 1000:

            raise ValueError(
                f"Nem 1000 bp-os fragmentum: "
                f"{row.get('fragment_id', 'unknown')}"
            )

    return (
        train_rows,
        train_fields,
        test_rows,
        test_fields
    )


# ============================================================
# 5. FRAGMENTUMOK HOZZÁRENDELÉSE
# ============================================================

def assign_fragments(
    train_rows,
    fit_ids,
    validation_ids
):

    fit_indices = []
    validation_indices = []

    fit_fragments = []
    validation_fragments = []

    for index, row in enumerate(train_rows):

        sample_id = row["sample_id"]

        if sample_id in fit_ids:

            fit_indices.append(index)
            fit_fragments.append(row)

        elif sample_id in validation_ids:

            validation_indices.append(index)
            validation_fragments.append(row)

        else:

            raise ValueError(
                f"Ismeretlen sample_id: {sample_id}"
            )

    if len(fit_fragments) + len(validation_fragments) != len(train_rows):

        raise ValueError(
            "Nem minden eredeti train fragmentum került besorolásra."
        )

    if set(fit_ids) & set(validation_ids):

        raise ValueError(
            "Sample ID átfedés."
        )

    return (
        fit_indices,
        validation_indices,
        fit_fragments,
        validation_fragments
    )


# ============================================================
# 6. MÁTRIXOK ELLENŐRZÉSE
# ============================================================

def validate_matrix(matrix, name, k):

    if matrix.shape[0] == 0:

        raise ValueError(
            f"Üres mátrix: {name}, k={k}"
        )

    if matrix.shape[1] != 4 ** k:

        raise ValueError(
            f"Hibás feature-dimenzió: {name}, k={k}"
        )

    row_sums = np.asarray(
        matrix.sum(axis=1)
    ).ravel()

    if not np.allclose(
        row_sums,
        1.0,
        atol=1e-6
    ):

        raise ValueError(
            f"Hibás frekvencianormalizálás: {name}, k={k}"
        )


# ============================================================
# 7. MÁTRIXOK FELOSZTÁSA ÉS MENTÉSE
# ============================================================

def split_kmer_matrices(
    fit_indices,
    validation_indices,
    fit_fragments,
    validation_fragments,
    test_fragments
):

    SPLIT_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    for k in K_VALUES:

        print(f"\n{k}-MER MÁTRIXOK")

        source_train = load_npz(
            KMER_DIR / f"train_k{k}.npz"
        ).tocsr()

        source_test = load_npz(
            KMER_DIR / f"test_k{k}.npz"
        ).tocsr()

        validate_matrix(
            source_train,
            "original_train",
            k
        )

        validate_matrix(
            source_test,
            "original_test",
            k
        )

        if source_train.shape[0] != len(fit_fragments) + len(validation_fragments):

            raise ValueError(
                f"Train mátrix/metadata eltérés: k={k}"
            )

        if source_test.shape[0] != len(test_fragments):

            raise ValueError(
                f"Test mátrix/metadata eltérés: k={k}"
            )

        fit_matrix = source_train[
            fit_indices,
            :
        ].tocsr()

        validation_matrix = source_train[
            validation_indices,
            :
        ].tocsr()

        test_matrix = source_test.tocsr()

        validate_matrix(
            fit_matrix,
            "fit_train",
            k
        )

        validate_matrix(
            validation_matrix,
            "validation",
            k
        )

        validate_matrix(
            test_matrix,
            "test",
            k
        )

        save_npz(
            SPLIT_DIR / f"fit_train_k{k}.npz",
            fit_matrix,
            compressed=True
        )

        save_npz(
            SPLIT_DIR / f"validation_k{k}.npz",
            validation_matrix,
            compressed=True
        )

        save_npz(
            SPLIT_DIR / f"test_k{k}.npz",
            test_matrix,
            compressed=True
        )

        print(
            "  Fit train:",
            fit_matrix.shape
        )

        print(
            "  Validation:",
            validation_matrix.shape
        )

        print(
            "  Test:",
            test_matrix.shape
        )


# ============================================================
# 8. MINTASZINTŰ MANIFEST ELŐÁLLÍTÁSA
# ============================================================

def create_sample_manifest(
    all_rows,
    fields,
    fit_ids,
    validation_ids
):

    output_rows = []

    for row in all_rows:

        new_row = row.copy()

        eligible = (
            row["include_in_modeling"].strip().lower() == "yes"
        )

        if not eligible:

            new_row["model_split"] = "excluded_duplicate"

        elif row["split"] == "train":

            sample_id = row["sample_id"]

            if sample_id in fit_ids:

                new_row["model_split"] = "fit_train"

            elif sample_id in validation_ids:

                new_row["model_split"] = "validation"

            else:

                raise ValueError(
                    f"Nem besorolt minta: {sample_id}"
                )

        elif row["split"] == "test":

            new_row["model_split"] = "test"

        else:

            raise ValueError(
                f"Ismeretlen eredeti split: {row['split']}"
            )

        new_row["validation_seed"] = str(RANDOM_SEED)

        new_row["validation_fold"] = str(SELECTED_FOLD)

        output_rows.append(new_row)

    output_fields = [
        field for field in fields
        if field not in {
            "model_split",
            "validation_seed",
            "validation_fold"
        }
    ] + [
        "model_split",
        "validation_seed",
        "validation_fold"
    ]

    write_tsv(
        OUTPUT_MANIFEST,
        output_rows,
        output_fields
    )

    return output_rows


# ============================================================
# 9. FŐ PROGRAM
# ============================================================

def main():

    print("=" * 75)
    print("GENETIKAI CSOPORTOK ALAPJÁN TÖRTÉNŐ VALIDÁCIÓS FELOSZTÁS")
    print("=" * 75)

    print("Random seed:", RANDOM_SEED)
    print("Kiválasztott fold:", SELECTED_FOLD)

    # --------------------------------------------------------
    # SAMPLE MANIFEST
    # --------------------------------------------------------

    all_rows, fields, train_samples, test_samples = (
        load_sample_manifest()
    )

    print("\nEredeti train genomok:", len(train_samples))
    print("Eredeti test genomok:", len(test_samples))

    # --------------------------------------------------------
    # SELECT FIXED FOLD
    # --------------------------------------------------------

    fit_samples, validation_samples = (
        select_validation_fold(train_samples)
    )

    fit_ids = {
        row["sample_id"]
        for row in fit_samples
    }

    validation_ids = {
        row["sample_id"]
        for row in validation_samples
    }

    test_ids = {
        row["sample_id"]
        for row in test_samples
    }

    print("\nFit train genomok:", len(fit_ids))
    print("Validation genomok:", len(validation_ids))
    print("Test genomok:", len(test_ids))

    # --------------------------------------------------------
    # GROUP INTEGRITY
    # --------------------------------------------------------

    check_group_integrity(
        fit_samples,
        validation_samples,
        test_samples
    )

    # --------------------------------------------------------
    # LOAD FRAGMENT METADATA
    # --------------------------------------------------------

    (
        train_fragments,
        train_fields,
        test_fragments,
        test_fields
    ) = load_fragment_metadata()

    if len(train_fragments) != 6180:

        raise ValueError(
            f"Várt train fragmentum: 6180, "
            f"kapott: {len(train_fragments)}"
        )

    if len(test_fragments) != 1143:

        raise ValueError(
            f"Várt test fragmentum: 1143, "
            f"kapott: {len(test_fragments)}"
        )

    # --------------------------------------------------------
    # ASSIGN FRAGMENTS
    # --------------------------------------------------------

    (
        fit_indices,
        validation_indices,
        fit_fragments,
        validation_fragments
    ) = assign_fragments(
        train_fragments,
        fit_ids,
        validation_ids
    )

    # --------------------------------------------------------
    # CHECK SELECTED FRAGMENT COUNTS
    # --------------------------------------------------------

    validation_counts = Counter(
        row["class"]
        for row in validation_fragments
    )

    print("\nValidációs fragmentumszámok:")

    for cls in CLASS_NAMES:

        print(
            f"  {cls}: {validation_counts[cls]}"
        )

    if dict(validation_counts) != EXPECTED_VALIDATION_COUNTS:

        raise ValueError(
            "A kiválasztott seed/fold nem adta a várt "
            f"eloszlást. Kapott: {dict(validation_counts)}"
        )

    fit_counts = Counter(
        row["class"]
        for row in fit_fragments
    )

    print("\nFit train fragmentumszámok:")

    for cls in CLASS_NAMES:

        print(
            f"  {cls}: {fit_counts[cls]}"
        )

    print("\nÖsszes fragmentum:")

    print("  Fit train:", len(fit_fragments))
    print("  Validation:", len(validation_fragments))
    print("  Test:", len(test_fragments))

    # --------------------------------------------------------
    # SAVE FRAGMENT METADATA
    # --------------------------------------------------------

    write_fragment_metadata(
        SPLIT_DIR / "fit_train_metadata.tsv",
        fit_fragments,
        train_fields
    )

    write_fragment_metadata(
        SPLIT_DIR / "validation_metadata.tsv",
        validation_fragments,
        train_fields
    )

    write_fragment_metadata(
        SPLIT_DIR / "test_metadata.tsv",
        test_fragments,
        test_fields
    )

    # --------------------------------------------------------
    # SPLIT K-MER MATRICES
    # --------------------------------------------------------

    print("\n" + "=" * 75)
    print("K-MER MÁTRIXOK FELOSZTÁSA")
    print("=" * 75)

    split_kmer_matrices(
        fit_indices,
        validation_indices,
        fit_fragments,
        validation_fragments,
        test_fragments
    )

    # --------------------------------------------------------
    # SAVE SAMPLE-LEVEL MANIFEST
    # --------------------------------------------------------

    model_manifest = create_sample_manifest(
        all_rows,
        fields,
        fit_ids,
        validation_ids
    )

    sample_counts = Counter(
        row["model_split"]
        for row in model_manifest
    )

    # --------------------------------------------------------
    # FINAL REPORT
    # --------------------------------------------------------

    print("\n" + "=" * 75)
    print("VÉGLEGES SAMPLE-SZINTŰ FELOSZTÁS")
    print("=" * 75)

    for split_name in [
        "fit_train",
        "validation",
        "test",
        "excluded_duplicate"
    ]:

        print(
            f"{split_name}: {sample_counts[split_name]}"
        )

    print("\n" + "=" * 75)
    print("SIKERES VALIDÁCIÓS FELOSZTÁS")
    print("=" * 75)

    print("Random seed:", RANDOM_SEED)
    print("Kiválasztott fold:", SELECTED_FOLD)

    print(
        "Kimeneti manifest:",
        OUTPUT_MANIFEST
    )

    print(
        "Kimeneti mátrixok:",
        SPLIT_DIR
    )

    print("\nMinden genetikai csoport egyben maradt.")
    print("A testhalmaz változatlan.")
    print("Az eredeti k-mer mátrixok változatlanok.")
    print("Mind az öt k-mer méret feldolgozása sikeres.")

    print("\nAz új felosztás reprodukálható.")


if __name__ == "__main__":

    try:
        main()

    except Exception as error:

        print(
            f"\nHIBA: {error}",
            file=sys.stderr
        )

        sys.exit(1)
