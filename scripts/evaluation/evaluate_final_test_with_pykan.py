#!/usr/bin/env python3
"""Evaluate the 10 validation-selected MLP/KAN checkpoints on the untouched test set.

The script does not train models and does not select configurations from test results.
It writes a timestamped report under results/final_evaluation/.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import os
import sys
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import torch
from scipy.sparse import load_npz
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    precision_recall_fscore_support,
    roc_auc_score,
)


PROJECT_ROOT = Path.cwd()
ORIGINAL_ROOT = Path(
    os.environ.get(
        "KAN_ORIGINAL_ROOT",
        str(PROJECT_ROOT / "../KAN-and-traditional-neural-networks-comparison")
    )
).resolve()

SPLIT_DIR = PROJECT_ROOT / "data/processed/kmer_features/model_splits"
TEST_METADATA_PATH = SPLIT_DIR / "test_metadata.tsv"
FIT_METADATA_PATH = SPLIT_DIR / "fit_train_metadata.tsv"
VALIDATION_METADATA_PATH = SPLIT_DIR / "validation_metadata.tsv"

# Original validation-selected MLP and Efficient-KAN models.
SELECTION_MANIFEST = (
    ORIGINAL_ROOT
    / "results/hyperparameter_search/run_20261208_201502/best_configuration_by_model_and_k.tsv"
)

MLP_SCRIPT = PROJECT_ROOT / "scripts/evaluation/train_mlp_baseline.py"
KAN_SCRIPT = PROJECT_ROOT / "scripts/evaluation/train_kan_baseline.py"

# PyKAN baseline and its validation-selected checkpoints.
PYKAN_SCRIPT = PROJECT_ROOT / "scripts/evaluation/train_pykan_baseline.py"
PYKAN_RESULTS = (
    PROJECT_ROOT / "results/metrics/models/pykan_validation_results.tsv"
)

# Original Efficient-KAN source, preserved under the MIT license.
VENDOR_ROOT = PROJECT_ROOT / "vendor"

OUTPUT_ROOT = PROJECT_ROOT / "results/final_evaluation"

CLASS_NAMES = ["chromosome", "plasmid", "phage"]
K_VALUES = [3, 4, 5, 6, 7]
BATCH_SIZE = 32


def load_module(module_name: str, script_path: Path):
    """Import a baseline script without executing its main() function."""
    if not script_path.is_file():
        raise FileNotFoundError(f"Baseline script not found: {script_path}")

    spec = importlib.util.spec_from_file_location(module_name, script_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load module from: {script_path}")

    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required TSV file not found: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"TSV has no header: {path}")
        return list(reader)


def write_tsv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None):
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        if not rows:
            raise ValueError(f"Cannot infer columns for empty output: {path}")
        fieldnames = list(rows[0].keys())

    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def extract_labels(metadata: list[dict[str, str]]) -> np.ndarray:
    labels: list[int] = []
    for index, row in enumerate(metadata):
        raw_label = row.get("class_label", "").strip()
        if raw_label:
            try:
                label = int(raw_label)
            except ValueError as exc:
                raise ValueError(
                    f"Invalid class_label at metadata row {index + 2}: {raw_label!r}"
                ) from exc
        else:
            class_name = row.get("class", "").strip().lower()
            if class_name not in CLASS_NAMES:
                raise ValueError(
                    "Metadata must contain class_label or a recognized class column; "
                    f"row {index + 2} has class={class_name!r}"
                )
            label = CLASS_NAMES.index(class_name)

        if label < 0 or label >= len(CLASS_NAMES):
            raise ValueError(f"Out-of-range class label at metadata row {index + 2}: {label}")

        class_name = row.get("class", "").strip().lower()
        if class_name and class_name in CLASS_NAMES:
            expected_label = CLASS_NAMES.index(class_name)
            if label != expected_label:
                raise ValueError(
                    f"class/class_label mismatch at row {index + 2}: "
                    f"{class_name!r} vs {label}"
                )

        labels.append(label)

    return np.asarray(labels, dtype=np.int64)


def verify_group_separation(test_rows: list[dict[str, str]]) -> None:
    """Check that test genetic groups do not overlap fit-train or validation."""
    train_rows = read_tsv(FIT_METADATA_PATH)
    validation_rows = read_tsv(VALIDATION_METADATA_PATH)

    required = "group_id"
    if not test_rows or required not in test_rows[0]:
        print("WARNING: test metadata has no group_id; genetic-group overlap not checked.")
        return
    if (train_rows and required not in train_rows[0]) or (
        validation_rows and required not in validation_rows[0]
    ):
        print("WARNING: training/validation metadata has no group_id; overlap not checked.")
        return

    previous_groups = {
        row[required].strip()
        for row in train_rows + validation_rows
        if row.get(required, "").strip()
    }
    test_groups = {
        row[required].strip()
        for row in test_rows
        if row.get(required, "").strip()
    }
    overlap = sorted(previous_groups.intersection(test_groups))
    if overlap:
        preview = ", ".join(overlap[:10])
        raise ValueError(
            f"Genetic-group overlap between train/validation and test: {preview}"
        )
    print(
        "Genetic-group separation: OK "
        f"(train/validation groups={len(previous_groups)}, test groups={len(test_groups)})"
    )


def load_checkpoint(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"Checkpoint not found: {path}")
    # The checkpoints contain state_dict tensors and basic Python metadata.
    try:
        checkpoint = torch.load(path, map_location="cpu", weights_only=False)
    except TypeError:  # compatibility with older PyTorch versions
        checkpoint = torch.load(path, map_location="cpu")
    if not isinstance(checkpoint, dict) or "model_state_dict" not in checkpoint:
        raise ValueError(f"Unexpected checkpoint format: {path}")
    return checkpoint


def build_model(
    model_name: str,
    k: int,
    checkpoint: dict[str, Any],
    mlp_module,
    kan_module,
    pykan_module,
    device,
):
    """Reconstruct an MLP, Efficient-KAN or original PyKAN checkpoint."""

    input_dim = 4 ** k
    saved_input_dim = int(checkpoint.get("input_dim", input_dim))

    if saved_input_dim != input_dim:
        raise ValueError(
            f"Checkpoint input dimension mismatch for {model_name} k={k}: "
            f"saved={saved_input_dim}, expected={input_dim}"
        )

    if model_name == "mlp":

        if int(checkpoint.get("hidden_1", mlp_module.HIDDEN_1)) != mlp_module.HIDDEN_1:
            raise ValueError("MLP hidden_1 in checkpoint differs from baseline architecture.")

        if int(checkpoint.get("hidden_2", mlp_module.HIDDEN_2)) != mlp_module.HIDDEN_2:
            raise ValueError("MLP hidden_2 in checkpoint differs from baseline architecture.")

        model = mlp_module.MLP(
            input_dim=input_dim,
            num_classes=len(CLASS_NAMES)
        )

    elif model_name == "kan":

        grid_range = checkpoint.get("grid_range")

        if not isinstance(grid_range, (list, tuple)) or len(grid_range) != 2:
            raise ValueError(f"Efficient-KAN checkpoint has invalid grid_range for k={k}")

        expected_grid = int(checkpoint.get("grid_size", kan_module.GRID_SIZE))
        expected_spline = int(checkpoint.get("spline_order", kan_module.SPLINE_ORDER))

        if (
            expected_grid != kan_module.GRID_SIZE
            or expected_spline != kan_module.SPLINE_ORDER
        ):
            raise ValueError(f"Efficient-KAN architecture settings mismatch for k={k}")

        expected_hidden = int(kan_module.KAN_WIDTHS[k])
        saved_hidden = int(checkpoint.get("hidden_dim", expected_hidden))

        if saved_hidden != expected_hidden:
            raise ValueError(
                f"Efficient-KAN hidden width mismatch for k={k}: "
                f"saved={saved_hidden}, expected={expected_hidden}"
            )

        model = kan_module.build_kan(
            k,
            float(grid_range[1])
        )

    elif model_name == "pykan":

        grid_range = checkpoint.get("grid_range")

        if not isinstance(grid_range, (list, tuple)) or len(grid_range) != 2:
            raise ValueError(f"PyKAN checkpoint has invalid grid_range for k={k}")

        expected_grid = int(pykan_module.GRID_SIZE)
        expected_spline = int(pykan_module.SPLINE_ORDER)
        expected_hidden = int(pykan_module.PYKAN_WIDTHS[k])

        if int(checkpoint.get("grid_size", -1)) != expected_grid:
            raise ValueError(f"PyKAN grid size mismatch for k={k}")

        if int(checkpoint.get("spline_order", -1)) != expected_spline:
            raise ValueError(f"PyKAN spline order mismatch for k={k}")

        if int(checkpoint.get("hidden_dim", -1)) != expected_hidden:
            raise ValueError(f"PyKAN hidden width mismatch for k={k}")

        if checkpoint.get("symbolic_enabled") is not False:
            raise ValueError(f"Unexpected PyKAN symbolic_enabled setting for k={k}")

        if checkpoint.get("base_fun") != "silu":
            raise ValueError(f"Unexpected PyKAN base function for k={k}")

        # PyKAN creates an initial checkpoint during construction.
        # Keep that temporary file outside the project.
        with tempfile.TemporaryDirectory(
            prefix=f"pykan_eval_k{k}_"
        ) as init_checkpoint_dir:

            model = pykan_module.KAN(
                width=[
                    input_dim,
                    expected_hidden,
                    len(CLASS_NAMES)
                ],
                grid=expected_grid,
                k=expected_spline,
                base_fun="silu",
                grid_range=[
                    float(grid_range[0]),
                    float(grid_range[1])
                ],
                symbolic_enabled=False,
                save_act=False,
                auto_save=False,
                seed=int(checkpoint.get("seed", pykan_module.SEED)),
                ckpt_path=init_checkpoint_dir,
                device=device,
            )

            # Match the numerical-only training configuration.
            model.speed()

    else:
        raise ValueError(f"Unsupported model: {model_name}")

    model.load_state_dict(
        checkpoint["model_state_dict"],
        strict=True
    )

    model.to(device)
    model.eval()

    return model


def predict_in_batches(model, matrix, device) -> np.ndarray:
    probabilities: list[np.ndarray] = []
    with torch.inference_mode():
        for start in range(0, matrix.shape[0], BATCH_SIZE):
            stop = min(start + BATCH_SIZE, matrix.shape[0])
            dense_batch = matrix[start:stop].toarray().astype(np.float32, copy=False)
            x = torch.from_numpy(dense_batch).to(device)
            logits = model(x)
            probs = torch.softmax(logits, dim=1)
            batch_probs = probs.detach().cpu().numpy()
            if not np.all(np.isfinite(batch_probs)):
                raise ValueError(f"Non-finite model probabilities in rows {start}:{stop}")
            probabilities.append(batch_probs)
            del x, logits, probs

    return np.concatenate(probabilities, axis=0)


def calculate_metrics(y_true: np.ndarray, y_pred: np.ndarray, probabilities: np.ndarray):
    labels = np.arange(len(CLASS_NAMES))
    precision, recall, f1, support = precision_recall_fscore_support(
        y_true, y_pred, labels=labels, zero_division=0
    )

    class_auc: list[float] = []
    class_ap: list[float] = []
    per_class_rows: list[dict[str, Any]] = []

    for index, class_name in enumerate(CLASS_NAMES):
        binary_true = (y_true == index).astype(np.int32)
        class_probability = probabilities[:, index]

        if len(np.unique(binary_true)) < 2:
            auc = float("nan")
            ap = float("nan")
        else:
            auc = float(roc_auc_score(binary_true, class_probability))
            ap = float(average_precision_score(binary_true, class_probability))

        class_auc.append(auc)
        class_ap.append(ap)
        per_class_rows.append({
            "class": class_name,
            "precision": float(precision[index]),
            "recall": float(recall[index]),
            "f1": float(f1[index]),
            "support": int(support[index]),
            "roc_auc_ovr": auc,
            "average_precision": ap,
        })

    macro_f1 = float(f1_score(y_true, y_pred, labels=labels, average="macro", zero_division=0))
    weighted_f1 = float(f1_score(y_true, y_pred, labels=labels, average="weighted", zero_division=0))
    macro_auc = float(np.nanmean(class_auc))
    macro_ap = float(np.nanmean(class_ap))

    overall = {
        "test_samples": int(len(y_true)),
        "test_chromosome": int(np.sum(y_true == 0)),
        "test_plasmid": int(np.sum(y_true == 1)),
        "test_phage": int(np.sum(y_true == 2)),
        "accuracy": float(accuracy_score(y_true, y_pred)),
        "balanced_accuracy": float(balanced_accuracy_score(y_true, y_pred)),
        "macro_precision": float(np.mean(precision)),
        "macro_recall": float(np.mean(recall)),
        "macro_f1": macro_f1,
        "weighted_f1": weighted_f1,
        # Teacher-requested label. This is the weighted F1 at argmax predictions,
        # not a threshold-optimized maximum over a precision-recall curve.
        "Fmax_weighted_F1": weighted_f1,
        "macro_roc_auc_ovr": macro_auc,
        "macro_average_precision": macro_ap,
    }

    return overall, per_class_rows


def main() -> None:
    if Path.cwd() != PROJECT_ROOT:
        raise RuntimeError("Run this script from the PyKAN project root directory.")

    print("=" * 90)
    print("FINAL MLP / EFFICIENT-KAN / PYKAN TEST-SET EVALUATION")
    print("=" * 90)

    required_paths = [
        TEST_METADATA_PATH,
        SELECTION_MANIFEST,
        PYKAN_RESULTS,
        MLP_SCRIPT,
        KAN_SCRIPT,
        PYKAN_SCRIPT,
        VENDOR_ROOT / "efficient_kan" / "__init__.py",
        VENDOR_ROOT / "efficient_kan" / "kan.py",
        VENDOR_ROOT / "efficient_kan" / "LICENSE",
    ]

    for required_path in required_paths:
        if not required_path.is_file():
            raise FileNotFoundError(
                f"Required input file not found: {required_path}"
            )

    # --------------------------------------------------------
    # VALIDATION-BASED MODEL SELECTION
    # --------------------------------------------------------

    legacy_rows = read_tsv(SELECTION_MANIFEST)

    expected_legacy_pairs = {
        (model, k)
        for model in ("mlp", "kan")
        for k in K_VALUES
    }

    actual_legacy_pairs = {
        (row.get("model", "").lower(), int(row["k"]))
        for row in legacy_rows
    }

    if (
        len(legacy_rows) != 10
        or actual_legacy_pairs != expected_legacy_pairs
    ):
        raise ValueError(
            "Original selection manifest must contain exactly one "
            "validation-selected checkpoint for each MLP/Efficient-KAN "
            "and k=3..7 combination."
        )

    pykan_rows = read_tsv(PYKAN_RESULTS)

    pykan_ks = [int(row["k"]) for row in pykan_rows]

    if (
        len(pykan_rows) != len(K_VALUES)
        or set(pykan_ks) != set(K_VALUES)
        or len(set(pykan_ks)) != len(K_VALUES)
    ):
        raise ValueError(
            "PyKAN validation results must contain exactly one row for "
            "each k=3..7."
        )

    selected_rows = []

    # Resolve original MLP and Efficient-KAN checkpoint paths
    # relative to the original project worktree.
    for row in legacy_rows:
        selected = dict(row)
        selected["model"] = row["model"].lower()
        selected["_checkpoint_root"] = str(ORIGINAL_ROOT)

        checkpoint_path = Path(selected["checkpoint"])
        if not checkpoint_path.is_absolute():
            checkpoint_path = ORIGINAL_ROOT / checkpoint_path

        if not checkpoint_path.is_file():
            raise FileNotFoundError(
                f"Selected checkpoint not found: {checkpoint_path}"
            )

        selected["checkpoint"] = str(checkpoint_path.resolve())
        selected_rows.append(selected)

    # PyKAN uses the fixed parameter-matched baseline architecture.
    # Its checkpoint selection is based on validation macro loss.
    for row in pykan_rows:
        selected = dict(row)
        selected["model"] = "pykan"
        selected["_checkpoint_root"] = str(PROJECT_ROOT)

        checkpoint_path = Path(selected["checkpoint"])
        if not checkpoint_path.is_absolute():
            checkpoint_path = PROJECT_ROOT / checkpoint_path

        if not checkpoint_path.is_file():
            raise FileNotFoundError(
                f"PyKAN checkpoint not found: {checkpoint_path}"
            )

        selected["checkpoint"] = str(checkpoint_path.resolve())
        selected["configuration"] = "parameter_matched_baseline"
        selected["learning_rate"] = selected.get("learning_rate") or "0.001"
        selected["weight_decay"] = selected.get("weight_decay") or "0.0001"

        selected_rows.append(selected)

    expected_all_pairs = {
        (model, k)
        for model in ("mlp", "kan", "pykan")
        for k in K_VALUES
    }

    actual_all_pairs = {
        (row["model"], int(row["k"]))
        for row in selected_rows
    }

    if (
        len(selected_rows) != 15
        or actual_all_pairs != expected_all_pairs
    ):
        raise ValueError(
            "Expected exactly 15 selected checkpoints: "
            "MLP, Efficient-KAN and PyKAN × k=3..7."
        )

    print("Validation-selected checkpoints:", len(selected_rows))
    print("MLP: 5 | Efficient-KAN: 5 | PyKAN: 5")

    for model_name in ("mlp", "kan", "pykan"):
        count = sum(row["model"] == model_name for row in selected_rows)
        print(f"  {model_name}: {count}")

    # --------------------------------------------------------
    # LOAD MODEL DEFINITIONS
    # --------------------------------------------------------

    # The original Efficient-KAN source is used from the vendored
    # copy. No package installation or PyTorch upgrade is needed.
    sys.path.insert(0, str(VENDOR_ROOT))
    sys.path.insert(0, str(PROJECT_ROOT))

    mlp_module = load_module(
        "_project_mlp_baseline",
        MLP_SCRIPT
    )

    kan_module = load_module(
        "_project_efficient_kan_baseline",
        KAN_SCRIPT
    )

    pykan_module = load_module(
        "_project_pykan_baseline",
        PYKAN_SCRIPT
    )

    # --------------------------------------------------------
    # TEST SET
    # --------------------------------------------------------

    test_metadata = read_tsv(TEST_METADATA_PATH)
    y_true = extract_labels(test_metadata)

    if len(test_metadata) != len(y_true):
        raise ValueError("Test metadata label count mismatch.")

    verify_group_separation(test_metadata)

    device = torch.device(
        "cuda" if torch.cuda.is_available() else "cpu"
    )

    print("Device:", device)

    if device.type == "cuda":
        print("GPU:", torch.cuda.get_device_name(0))

    print("Test fragments:", len(test_metadata))
    print(
        "Test class distribution:",
        {
            name: int(np.sum(y_true == i))
            for i, name in enumerate(CLASS_NAMES)
        }
    )

    # --------------------------------------------------------
    # OUTPUT DIRECTORIES
    # --------------------------------------------------------

    run_stamp = datetime.now().strftime("run_%Y%m%d_%H%M%S")
    output_dir = OUTPUT_ROOT / run_stamp

    predictions_dir = output_dir / "predictions"
    confusion_dir = output_dir / "confusion_matrices"

    predictions_dir.mkdir(parents=True, exist_ok=False)
    confusion_dir.mkdir(parents=True, exist_ok=True)

    # Preserve the exact checkpoint selection and resolved paths.
    selection_export = [
        {
            key: value
            for key, value in row.items()
            if not key.startswith("_")
        }
        for row in selected_rows
    ]

    selection_columns = []
    for row in selection_export:
        for key in row:
            if key not in selection_columns:
                selection_columns.append(key)

    write_tsv(
        output_dir / "combined_validation_selection_manifest.tsv",
        selection_export,
        selection_columns
    )

    overall_rows: list[dict[str, Any]] = []
    class_rows: list[dict[str, Any]] = []
    execution_rows: list[dict[str, Any]] = []

    model_labels = {
        "mlp": "MLP",
        "kan": "Efficient-KAN",
        "pykan": "PyKAN",
    }

    model_order = {
        "mlp": 0,
        "kan": 1,
        "pykan": 2,
    }

    for selected in sorted(
        selected_rows,
        key=lambda row: (
            model_order[row["model"]],
            int(row["k"])
        )
    ):
        model_name = selected["model"]
        model_label = model_labels[model_name]
        k = int(selected["k"])
        checkpoint_path = Path(selected["checkpoint"])

        matrix_path = SPLIT_DIR / f"test_k{k}.npz"

        if not matrix_path.is_file():
            raise FileNotFoundError(
                f"Test matrix not found: {matrix_path}"
            )

        print("\n" + "-" * 90)
        print(
            f"Evaluating {model_label} | k={k} | "
            f"{selected.get('configuration', 'n/a')}"
        )
        print("Checkpoint:", checkpoint_path)

        matrix = load_npz(matrix_path).tocsr().astype(np.float32)

        if matrix.shape[0] != len(test_metadata):
            raise ValueError(
                f"Test matrix/metadata row mismatch for k={k}: "
                f"{matrix.shape[0]} vs {len(test_metadata)}"
            )

        if matrix.shape[1] != 4 ** k:
            raise ValueError(
                f"Invalid feature dimension for k={k}: "
                f"{matrix.shape[1]} vs {4 ** k}"
            )

        if not np.all(np.isfinite(matrix.data)):
            raise ValueError(
                f"Non-finite values in test matrix: {matrix_path}"
            )

        checkpoint = load_checkpoint(checkpoint_path)

        model = build_model(
            model_name,
            k,
            checkpoint,
            mlp_module,
            kan_module,
            pykan_module,
            device
        )

        probabilities = predict_in_batches(
            model,
            matrix,
            device
        )

        if probabilities.shape != (
            len(test_metadata),
            len(CLASS_NAMES)
        ):
            raise ValueError(
                f"Unexpected probability shape for {model_name} "
                f"k={k}: {probabilities.shape}"
            )

        if (
            np.any(probabilities < -1e-6)
            or np.any(probabilities > 1 + 1e-6)
        ):
            raise ValueError(
                f"Probabilities outside [0, 1] for {model_name} k={k}"
            )

        if not np.allclose(
            probabilities.sum(axis=1),
            1.0,
            atol=1e-4
        ):
            raise ValueError(
                f"Probability rows do not sum to 1 for {model_name} k={k}"
            )

        y_pred = probabilities.argmax(axis=1).astype(np.int64)

        metrics, per_class = calculate_metrics(
            y_true,
            y_pred,
            probabilities
        )

        row: dict[str, Any] = {
            "model": model_label,
            "k": k,
            "configuration": selected.get("configuration", ""),
            "learning_rate": selected.get("learning_rate", ""),
            "weight_decay": selected.get("weight_decay", ""),
            "checkpoint": str(checkpoint_path),
            "best_epoch_validation": selected.get("best_epoch", ""),
            **metrics,
        }

        overall_rows.append(row)

        for class_metric in per_class:
            class_rows.append({
                "model": model_label,
                "k": k,
                "configuration": selected.get("configuration", ""),
                **class_metric,
            })

        confusion = confusion_matrix(
            y_true,
            y_pred,
            labels=np.arange(len(CLASS_NAMES))
        )

        confusion_rows = []

        for i, class_name in enumerate(CLASS_NAMES):
            confusion_rows.append({
                "true_class": class_name,
                **{
                    f"predicted_{CLASS_NAMES[j]}": int(confusion[i, j])
                    for j in range(len(CLASS_NAMES))
                },
            })

        write_tsv(
            confusion_dir / f"{model_name}_k{k}_confusion_matrix.tsv",
            confusion_rows
        )

        prediction_rows: list[dict[str, Any]] = []

        for i, metadata_row in enumerate(test_metadata):
            prediction_row: dict[str, Any] = {
                "fragment_id": metadata_row.get("fragment_id", ""),
                "sample_id": metadata_row.get("sample_id", ""),
                "group_id": metadata_row.get("group_id", ""),
                "true_class": CLASS_NAMES[int(y_true[i])],
                "predicted_class": CLASS_NAMES[int(y_pred[i])],
            }

            for class_index, class_name in enumerate(CLASS_NAMES):
                prediction_row[f"prob_{class_name}"] = float(
                    probabilities[i, class_index]
                )

            prediction_rows.append(prediction_row)

        write_tsv(
            predictions_dir / f"{model_name}_k{k}_test_predictions.tsv",
            prediction_rows
        )

        print(
            f"{model_label} {k}-mer | "
            f"Accuracy={metrics['accuracy']:.4f} | "
            f"Macro-F1={metrics['macro_f1']:.4f} | "
            f"Weighted-F1/Fmax={metrics['Fmax_weighted_F1']:.4f} | "
            f"ROC-AUC={metrics['macro_roc_auc_ovr']:.4f} | "
            f"Macro-AP={metrics['macro_average_precision']:.4f}"
        )

        execution_rows.append({
            "model": model_label,
            "k": k,
            "checkpoint_exists": "YES",
            "test_matrix": str(matrix_path),
            "test_rows": int(matrix.shape[0]),
            "test_features": int(matrix.shape[1]),
            "prediction_file": str(
                predictions_dir / f"{model_name}_k{k}_test_predictions.tsv"
            ),
        })

        del model, checkpoint, matrix, probabilities, y_pred

        if device.type == "cuda":
            torch.cuda.empty_cache()

    # --------------------------------------------------------
    # SAVE FINAL METRICS
    # --------------------------------------------------------

    metric_columns = [
        "model", "k", "configuration", "learning_rate", "weight_decay",
        "checkpoint", "best_epoch_validation", "test_samples",
        "test_chromosome", "test_plasmid", "test_phage", "accuracy",
        "balanced_accuracy", "macro_precision", "macro_recall", "macro_f1",
        "weighted_f1", "Fmax_weighted_F1", "macro_roc_auc_ovr",
        "macro_average_precision",
    ]

    write_tsv(
        output_dir / "test_metrics_by_model_and_k.tsv",
        overall_rows,
        metric_columns
    )

    write_tsv(
        output_dir / "test_class_metrics.tsv",
        class_rows
    )

    write_tsv(
        output_dir / "evaluation_manifest.tsv",
        execution_rows
    )

    metadata = {
        "evaluation": "final independent test-set evaluation",
        "created_at": datetime.now().isoformat(timespec="seconds"),
        "test_metadata": str(TEST_METADATA_PATH),
        "selection_sources": {
            "mlp_and_efficient_kan": str(SELECTION_MANIFEST),
            "pykan": str(PYKAN_RESULTS),
        },
        "number_of_checkpoints": len(selected_rows),
        "models": ["MLP", "Efficient-KAN", "PyKAN"],
        "k_values": K_VALUES,
        "batch_size": BATCH_SIZE,
        "device": str(device),
        "class_order": CLASS_NAMES,
        "pykan_selection_protocol": (
            "Parameter-matched baseline architecture; one configuration "
            "per k; checkpoint selected by validation macro loss."
        ),
        "fmax_definition": (
            "Reported as the teacher-requested weighted F1-score computed "
            "from argmax labels; no threshold optimization on the test set "
            "was performed."
        ),
        "test_set_used_for_model_selection": False,
    }

    (output_dir / "evaluation_metadata.json").write_text(
        json.dumps(metadata, indent=2),
        encoding="utf-8"
    )

    print("\n" + "=" * 90)
    print("FINAL TEST EVALUATION COMPLETED")
    print("=" * 90)
    print("Overall metrics:", output_dir / "test_metrics_by_model_and_k.tsv")
    print("Class metrics:", output_dir / "test_class_metrics.tsv")
    print("Predictions:", predictions_dir)
    print("Confusion matrices:", confusion_dir)
    print("Selection manifest:", output_dir / "combined_validation_selection_manifest.tsv")
    print("Evaluation manifest:", output_dir / "evaluation_manifest.tsv")
    print("\\nAll 15 validation-selected checkpoints were evaluated.")
    print("The test set was not used to select or tune models.")
    print("Do not use these test results for further hyperparameter tuning.")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"\nERROR: {error}", file=sys.stderr)
        raise
