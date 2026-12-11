#!/usr/bin/env python3
"""Create thesis-ready tables and figures from a completed final test run.

This script does NOT train models, load checkpoints, or modify existing result files.
It only reads the final evaluation TSV files and confusion matrices.

Default input:
    results/final_evaluation/run_20261208_210826

Default outputs:
    <run-dir>/tables/
    <run-dir>/figures/
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path
from typing import Dict, List, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


DEFAULT_RUN_DIR = Path(
    "results/final_evaluation/run_20261208_210826"
)
MODEL_ORDER = ["MLP", "KAN"]
K_ORDER = [3, 4, 5, 6, 7]
CLASS_ORDER = ["chromosome", "plasmid", "phage"]

OVERALL_COLUMNS = [
    "model", "k", "configuration", "learning_rate", "weight_decay",
    "best_epoch_validation", "test_samples", "test_chromosome",
    "test_plasmid", "test_phage", "accuracy", "balanced_accuracy",
    "macro_precision", "macro_recall", "macro_f1", "weighted_f1",
    "Fmax_weighted_F1", "macro_roc_auc_ovr", "macro_average_precision",
]
CLASS_COLUMNS = [
    "model", "k", "configuration", "class", "precision", "recall",
    "f1", "support", "roc_auc_ovr", "average_precision",
]


def read_tsv(path: Path) -> List[Dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required file not found: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"No header found in: {path}")
        return list(reader)


def write_tsv(path: Path, rows: Sequence[Dict[str, object]], columns: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(columns),
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in columns})


def as_float(row: Dict[str, str], key: str) -> float:
    try:
        value = float(row[key])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Invalid or missing numeric value '{key}' in row: {row}") from exc
    if not math.isfinite(value):
        raise ValueError(f"Non-finite value '{key}' in row: {row}")
    return value


def sort_model_k(rows: List[Dict[str, str]]) -> List[Dict[str, str]]:
    model_rank = {model: index for index, model in enumerate(MODEL_ORDER)}
    return sorted(
        rows,
        key=lambda row: (
            model_rank.get(row.get("model", ""), 999),
            int(row.get("k", 0)),
        ),
    )


def validate_inputs(overall: List[Dict[str, str]], classes: List[Dict[str, str]]) -> None:
    if len(overall) != 10:
        raise ValueError(f"Expected 10 model/k overall rows, found {len(overall)}")
    if len(classes) != 30:
        raise ValueError(f"Expected 30 class-wise rows, found {len(classes)}")

    expected_pairs = {(model, k) for model in MODEL_ORDER for k in K_ORDER}
    found_pairs = {(row.get("model", "").upper(), int(row.get("k", 0))) for row in overall}
    if found_pairs != expected_pairs:
        missing = sorted(expected_pairs - found_pairs)
        extra = sorted(found_pairs - expected_pairs)
        raise ValueError(f"Unexpected model/k combinations. Missing={missing}; extra={extra}")

    for row in overall:
        required = [
            "accuracy", "balanced_accuracy", "macro_f1", "weighted_f1",
            "macro_roc_auc_ovr", "macro_average_precision",
        ]
        for key in required:
            as_float(row, key)

    for model in MODEL_ORDER:
        for k in K_ORDER:
            model_rows = [r for r in classes if r.get("model", "").upper() == model and int(r.get("k", 0)) == k]
            found_classes = {r.get("class", "").lower() for r in model_rows}
            if found_classes != set(CLASS_ORDER):
                raise ValueError(
                    f"Class rows incomplete for {model} k={k}: {sorted(found_classes)}"
                )


def plot_metric_by_k(rows: List[Dict[str, str]], metric: str, ylabel: str, title: str, output: Path) -> None:
    fig, ax = plt.subplots(figsize=(8.5, 5.2))
    for model in MODEL_ORDER:
        model_rows = sorted(
            [row for row in rows if row["model"].upper() == model],
            key=lambda row: int(row["k"]),
        )
        x = [int(row["k"]) for row in model_rows]
        y = [as_float(row, metric) for row in model_rows]
        ax.plot(x, y, marker="o", linewidth=2, markersize=6, label=model)
    ax.set_xlabel("k-mer length")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.set_xticks(K_ORDER)
    ax.set_ylim(0.0, 1.0)
    ax.grid(True, alpha=0.3)
    ax.legend(title="Model")
    fig.tight_layout()
    fig.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_class_metric_by_k(class_rows: List[Dict[str, str]], metric: str, class_name: str, output: Path) -> None:
    fig, ax = plt.subplots(figsize=(8.5, 5.2))
    subset = [row for row in class_rows if row["class"].lower() == class_name]
    for model in MODEL_ORDER:
        model_rows = sorted(
            [row for row in subset if row["model"].upper() == model],
            key=lambda row: int(row["k"]),
        )
        x = [int(row["k"]) for row in model_rows]
        y = [as_float(row, metric) for row in model_rows]
        ax.plot(x, y, marker="o", linewidth=2, markersize=6, label=model)
    ax.set_xlabel("k-mer length")
    ax.set_ylabel(metric.replace("_", " ").title())
    ax.set_title(f"{class_name.title()} – {metric.replace('_', ' ').title()} by k-mer")
    ax.set_xticks(K_ORDER)
    ax.set_ylim(0.0, 1.0)
    ax.grid(True, alpha=0.3)
    ax.legend(title="Model")
    fig.tight_layout()
    fig.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(fig)


def read_confusion_matrix(path: Path) -> List[List[int]]:
    rows = read_tsv(path)
    matrix: List[List[int]] = []
    for class_name in CLASS_ORDER:
        matching = [row for row in rows if row.get("true_class", "").lower() == class_name]
        if len(matching) != 1:
            raise ValueError(f"Expected exactly one '{class_name}' row in {path}")
        row = matching[0]
        matrix.append([
            int(row[f"predicted_{predicted_class}"])
            for predicted_class in CLASS_ORDER
        ])
    return matrix


def plot_confusion_matrix(matrix: List[List[int]], model: str, k: int, output: Path) -> None:
    fig, ax = plt.subplots(figsize=(6.6, 5.8))
    image = ax.imshow(matrix, interpolation="nearest")
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="Number of fragments")
    ax.set(
        xticks=range(3),
        yticks=range(3),
        xticklabels=[name.title() for name in CLASS_ORDER],
        yticklabels=[name.title() for name in CLASS_ORDER],
        xlabel="Predicted class",
        ylabel="True class",
        title=f"{model} – {k}-mer confusion matrix",
    )
    ax.set_ylim(2.5, -0.5)
    threshold = max(max(row) for row in matrix) / 2.0
    for i in range(3):
        for j in range(3):
            ax.text(
                j, i, str(matrix[i][j]),
                ha="center", va="center",
                color="white" if matrix[i][j] > threshold else "black",
                fontsize=12,
            )
    fig.tight_layout()
    fig.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--run-dir", type=Path, default=DEFAULT_RUN_DIR,
        help="Final evaluation run directory (default: %(default)s)",
    )
    args = parser.parse_args()

    run_dir = args.run_dir
    if not run_dir.is_absolute():
        run_dir = Path.cwd() / run_dir

    overall_path = run_dir / "test_metrics_by_model_and_k.tsv"
    class_path = run_dir / "test_class_metrics.tsv"
    confusion_dir = run_dir / "confusion_matrices"

    overall_rows = sort_model_k(read_tsv(overall_path))
    class_rows = read_tsv(class_path)
    validate_inputs(overall_rows, class_rows)

    figures_dir = run_dir / "figures"
    tables_dir = run_dir / "tables"
    figures_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)

    # Thesis-ready tables, keeping the source metric names explicit.
    write_tsv(
        tables_dir / "test_overall_metrics_for_thesis.tsv",
        overall_rows,
        OVERALL_COLUMNS,
    )
    sorted_class_rows = sorted(
        class_rows,
        key=lambda row: (
            MODEL_ORDER.index(row["model"].upper()),
            int(row["k"]),
            CLASS_ORDER.index(row["class"].lower()),
        ),
    )
    write_tsv(
        tables_dir / "test_class_metrics_for_thesis.tsv",
        sorted_class_rows,
        CLASS_COLUMNS,
    )

    # Primary head-to-head pair: selected using validation Macro-F1,
    # not selected by looking at test results.
    selected_pair = [
        row for row in overall_rows
        if (row["model"].upper(), int(row["k"])) in {("MLP", 7), ("KAN", 3)}
    ]
    if len(selected_pair) != 2:
        raise ValueError("Could not find validation-selected pair: MLP k=7 and KAN k=3")
    write_tsv(
        tables_dir / "validation_selected_model_pair.tsv",
        selected_pair,
        OVERALL_COLUMNS,
    )

    # Overall performance figures across all tested k-mer lengths.
    plot_metric_by_k(
        overall_rows, "macro_f1", "Macro-F1", "Test Macro-F1 by k-mer length",
        figures_dir / "test_macro_f1_by_k.png",
    )
    plot_metric_by_k(
        overall_rows, "macro_roc_auc_ovr", "Macro ROC-AUC (OvR)", "Test ROC-AUC by k-mer length",
        figures_dir / "test_roc_auc_by_k.png",
    )
    plot_metric_by_k(
        overall_rows, "macro_average_precision", "Macro Average Precision", "Test Average Precision by k-mer length",
        figures_dir / "test_average_precision_by_k.png",
    )

    # Class-wise F1 across k-mer sizes, split into one figure per class.
    for class_name in CLASS_ORDER:
        plot_class_metric_by_k(
            class_rows, "f1", class_name,
            figures_dir / f"test_{class_name}_f1_by_k.png",
        )

    # Confusion matrices for all 10 models, including the validation-selected
    # primary comparison pair (MLP 7-mer and KAN 3-mer).
    for model in MODEL_ORDER:
        for k in K_ORDER:
            source = confusion_dir / f"{model.lower()}_k{k}_confusion_matrix.tsv"
            matrix = read_confusion_matrix(source)
            plot_confusion_matrix(
                matrix, model, k,
                figures_dir / f"{model.lower()}_k{k}_confusion_matrix.png",
            )

    # Notes to prevent over-interpretation of Fmax naming and test-based selection.
    notes = tables_dir / "README_interpretation_notes.txt"
    notes.write_text(
        "Final test result export notes\n"
        "==============================\n\n"
        "1. All 10 checkpoints were selected using validation results before the test set was evaluated.\n"
        "2. The primary architecture-level comparison should use the validation-selected pair: MLP k=7 and KAN k=3.\n"
        "   Other k-mer results are reported as descriptive comparisons, not as a basis for retuning or reselection.\n"
        "3. The test set contains equal support for the three classes (381 each). Therefore macro-F1 and\n"
        "   support-weighted F1 are mathematically identical for these test results.\n"
        "4. The source file contains the field 'Fmax_weighted_F1'. This script preserves that source field name,\n"
        "   but does not assert that it is the threshold-optimized Fmax used in every other context. Confirm\n"
        "   the supervisor's intended definition before describing it as classical Fmax in the thesis.\n"
        "5. No training, hyperparameter tuning, checkpoint selection, or changes to original result files occur.\n",
        encoding="utf-8",
    )

    print("=" * 78)
    print("FINAL RESULT TABLES AND FIGURES CREATED")
    print("=" * 78)
    print(f"Input run: {run_dir}")
    print(f"Tables:    {tables_dir}")
    print(f"Figures:   {figures_dir}")
    print("\nFigures created:")
    for path in sorted(figures_dir.glob("*.png")):
        print(f"  {path.name}")
    print("\nTables created:")
    for path in sorted(tables_dir.iterdir()):
        if path.is_file():
            print(f"  {path.name}")
    print("\nOriginal test metrics, checkpoints, and predictions were not modified.")
    print("Primary comparison pair is validation-selected: MLP k=7 vs KAN k=3.")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)
