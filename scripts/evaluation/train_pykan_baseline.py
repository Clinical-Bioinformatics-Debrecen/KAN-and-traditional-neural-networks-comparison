
#!/usr/bin/env python3

import csv
import json
import random
import sys
import time
import tempfile

from pathlib import Path
from copy import deepcopy
from collections import Counter

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

from scipy.sparse import load_npz

from kan import KAN

from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    roc_auc_score,
    average_precision_score,
    classification_report,
    confusion_matrix
)


# ============================================================
# CONFIGURATION
# ============================================================

DATA_DIR = Path(
    "data/processed/kmer_features/model_splits"
)

FIT_METADATA = DATA_DIR / "fit_train_metadata.tsv"
VAL_METADATA = DATA_DIR / "validation_metadata.tsv"

MODEL_DIR = Path(
    "results/models/pykan"
)

METRIC_DIR = Path(
    "results/metrics/models"
)

PREDICTION_DIR = Path(
    "results/predictions/pykan"
)

K_VALUES = [3, 4, 5, 6, 7]

# Hidden widths chosen to approximately match
# the parameter counts of the MLP models.

# Hidden widths selected to approximately match MLP parameter counts.
PYKAN_WIDTHS = {
    3: 18,
    4: 11,
    5: 10,
    6: 9,
    7: 9
}

CLASS_NAMES = [
    "chromosome",
    "plasmid",
    "phage"
]

SEED = 42

# Conservative starting batch size for 6 GB GPU.

BATCH_SIZE = 32

MAX_EPOCHS = 100
PATIENCE = 12

LEARNING_RATE = 0.001
WEIGHT_DECAY = 0.0001

GRID_SIZE = 5
SPLINE_ORDER = 3

GRID_MARGIN_FACTOR = 1.05

MIN_DELTA = 0.0001


# ============================================================
# DEVICE
# ============================================================

DEVICE = torch.device(
    "cuda" if torch.cuda.is_available() else "cpu"
)

print("=" * 75)
print("PyKAN TANÍTÁSI RENDSZER")
print("=" * 75)

print("Device:", DEVICE)

if DEVICE.type == "cuda":

    print(
        "GPU:",
        torch.cuda.get_device_name(0)
    )


# ============================================================
# REPRODUCIBILITY
# ============================================================

def set_seed(seed):

    random.seed(seed)
    np.random.seed(seed)

    torch.manual_seed(seed)

    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)

    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False


# ============================================================
# METADATA
# ============================================================

def read_metadata(path):

    if not path.exists():
        raise FileNotFoundError(path)

    with path.open(
        encoding="utf-8-sig",
        newline=""
    ) as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        rows = list(reader)

    if not rows:
        raise ValueError(f"Empty metadata: {path}")

    for index, row in enumerate(rows):

        if int(row["row_index"]) != index:
            raise ValueError(
                f"Invalid row index: {path}, {index}"
            )

        if int(row["length_bp"]) != 1000:
            raise ValueError(
                f"Invalid fragment length: {row['fragment_id']}"
            )

    return rows


# ============================================================
# GROUP LEAKAGE CHECK
# ============================================================

def check_groups(fit_rows, val_rows):

    fit_groups = {
        (row["class"], row["group_id"])
        for row in fit_rows
    }

    val_groups = {
        (row["class"], row["group_id"])
        for row in val_rows
    }

    overlap = fit_groups & val_groups

    if overlap:
        raise ValueError(
            f"Genetic group leakage detected: {overlap}"
        )

    print("No genetic group overlap.")


# ============================================================
# KAN ARCHITECTURE
# ============================================================

def build_pykan(k, grid_range):

    input_dim = 4 ** k
    hidden_dim = PYKAN_WIDTHS[k]

    # PyKAN writes an initial checkpoint during construction,
    # even when auto_save=False. Use a temporary directory
    # to prevent unrelated checkpoint files in the project.

    with tempfile.TemporaryDirectory(
        prefix=f"pykan_init_k{k}_"
    ) as init_ckpt_dir:

        model = KAN(
            width=[input_dim, hidden_dim, 3],
            grid=GRID_SIZE,
            k=SPLINE_ORDER,
            base_fun="silu",
            grid_range=grid_range,
            symbolic_enabled=False,
            save_act=False,
            auto_save=False,
            seed=SEED,
            ckpt_path=init_ckpt_dir,
            device=DEVICE
        )

        # Use the numerical speed mode for the custom
        # PyTorch training loop.
        model.speed()

    return model


# ============================================================
# CLASS WEIGHTS
# ============================================================

def calculate_class_weights(labels):

    counts = np.bincount(
        labels,
        minlength=3
    )

    if np.any(counts == 0):
        raise ValueError(
            f"Missing training class: {counts}"
        )

    weights = (
        len(labels) /
        (3.0 * counts)
    )

    print("\nClass weights:")

    for name, count, weight in zip(
        CLASS_NAMES,
        counts,
        weights
    ):

        print(
            f"  {name}: n={count}, weight={weight:.4f}"
        )

    return torch.tensor(
        weights,
        dtype=torch.float32,
        device=DEVICE
    )


# ============================================================
# MINI-BATCH CREATION
# ============================================================

def get_batch(matrix, labels, indices):

    batch_matrix = matrix[indices].toarray()

    x = torch.from_numpy(
        np.asarray(
            batch_matrix,
            dtype=np.float32
        )
    ).to(DEVICE)

    y = torch.from_numpy(
        labels[indices].astype(np.int64)
    ).to(DEVICE)

    return x, y


# ============================================================
# EVALUATION
# ============================================================

def evaluate(model, matrix, labels):

    model.eval()

    all_logits = []
    all_losses = []

    with torch.no_grad():

        for start in range(
            0,
            matrix.shape[0],
            BATCH_SIZE
        ):

            indices = np.arange(
                start,
                min(
                    start + BATCH_SIZE,
                    matrix.shape[0]
                )
            )

            x, y = get_batch(
                matrix,
                labels,
                indices
            )

            logits = model(x)

            losses = F.cross_entropy(
                logits,
                y,
                reduction="none"
            )

            all_logits.append(
                logits.cpu().numpy()
            )

            all_losses.append(
                losses.cpu().numpy()
            )

    logits = np.concatenate(all_logits)

    losses = np.concatenate(all_losses)

    probabilities = torch.softmax(
        torch.from_numpy(logits),
        dim=1
    ).numpy()

    predictions = probabilities.argmax(axis=1)

    # Equal contribution from each class
    # when selecting the best checkpoint.

    class_losses = []

    for cls in range(3):

        mask = labels == cls

        if not np.any(mask):
            raise ValueError(
                f"Missing validation class: {cls}"
            )

        class_losses.append(
            losses[mask].mean()
        )

    macro_loss = float(
        np.mean(class_losses)
    )

    one_hot = np.eye(3)[labels]

    metrics = {

        "macro_loss": macro_loss,

        "accuracy": accuracy_score(
            labels,
            predictions
        ),

        "balanced_accuracy": balanced_accuracy_score(
            labels,
            predictions
        ),

        "macro_precision": precision_score(
            labels,
            predictions,
            average="macro",
            zero_division=0
        ),

        "macro_recall": recall_score(
            labels,
            predictions,
            average="macro",
            zero_division=0
        ),

        "macro_f1": f1_score(
            labels,
            predictions,
            average="macro",
            zero_division=0
        ),

        "weighted_f1": f1_score(
            labels,
            predictions,
            average="weighted",
            zero_division=0
        ),

        "macro_roc_auc": roc_auc_score(
            labels,
            probabilities,
            multi_class="ovr",
            average="macro"
        ),

        "macro_pr_auc": average_precision_score(
            one_hot,
            probabilities,
            average="macro"
        )
    }

    return metrics, predictions, probabilities


# ============================================================
# SAVE PREDICTIONS
# ============================================================

def save_predictions(
    path,
    metadata,
    labels,
    predictions,
    probabilities
):

    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    fields = [
        "fragment_id",
        "sample_id",
        "class",
        "group_id",
        "true_label",
        "predicted_label",
        "prob_chromosome",
        "prob_plasmid",
        "prob_phage"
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

        for i, row in enumerate(metadata):

            writer.writerow({

                "fragment_id": row["fragment_id"],

                "sample_id": row["sample_id"],

                "class": row["class"],

                "group_id": row["group_id"],

                "true_label": labels[i],

                "predicted_label": predictions[i],

                "prob_chromosome": probabilities[i, 0],

                "prob_plasmid": probabilities[i, 1],

                "prob_phage": probabilities[i, 2]

            })


# ============================================================
# SAVE CLASS METRICS
# ============================================================

def save_class_metrics(path, labels, predictions, k):

    report = classification_report(
        labels,
        predictions,
        labels=[0, 1, 2],
        target_names=CLASS_NAMES,
        output_dict=True,
        zero_division=0
    )

    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    fields = [
        "k",
        "class",
        "precision",
        "recall",
        "f1_score",
        "support"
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

        for cls in CLASS_NAMES:

            writer.writerow({

                "k": k,
                "class": cls,

                "precision": report[cls]["precision"],

                "recall": report[cls]["recall"],

                "f1_score": report[cls]["f1-score"],

                "support": report[cls]["support"]

            })

    return report


# ============================================================
# TRAIN ONE K-MER MODEL
# ============================================================

def train_one_k(k, fit_metadata, val_metadata):

    print("\n" + "=" * 75)
    print(f"PyKAN - {k}-MER TRAINING")
    print("=" * 75)

    set_seed(SEED)

    # --------------------------------------------------------
    # LOAD SPARSE MATRICES
    # --------------------------------------------------------

    X_fit = load_npz(
        DATA_DIR / f"fit_train_k{k}.npz"
    ).tocsr().astype(np.float32)

    X_val = load_npz(
        DATA_DIR / f"validation_k{k}.npz"
    ).tocsr().astype(np.float32)

    y_fit = np.array([
        int(row["class_label"])
        for row in fit_metadata
    ])

    y_val = np.array([
        int(row["class_label"])
        for row in val_metadata
    ])

    if X_fit.shape[0] != len(y_fit):
        raise ValueError("Fit matrix/metadata mismatch.")

    if X_val.shape[0] != len(y_val):
        raise ValueError("Validation matrix/metadata mismatch.")

    if X_fit.shape[1] != 4 ** k:
        raise ValueError("Invalid feature dimension.")

    print("Fit train:", X_fit.shape)
    print("Validation:", X_val.shape)

    # --------------------------------------------------------
    # FIT-TRAIN-DERIVED PYKAN GRID RANGE
    # --------------------------------------------------------

    # Determine the grid exclusively from fit-train features.
    # Validation and test data must not influence initialization.

    grid_upper = max(
        float(X_fit.max()) * GRID_MARGIN_FACTOR,
        1e-6
    )

    grid_range = [0.0, grid_upper]

    print("PyKAN grid range:", grid_range)

    # --------------------------------------------------------
    # BUILD MODEL
    # --------------------------------------------------------

    model = build_pykan(k, grid_range)

    parameters = sum(
        p.numel()
        for p in model.parameters()
        if p.requires_grad
    )

    print("PyKAN hidden width:", PYKAN_WIDTHS[k])
    print("Trainable parameters:", parameters)

    # --------------------------------------------------------
    # CLASS WEIGHTS
    # --------------------------------------------------------

    class_weights = calculate_class_weights(
        y_fit
    )

    criterion = nn.CrossEntropyLoss(
        weight=class_weights
    )

    optimizer = torch.optim.AdamW(
        model.parameters(),
        lr=LEARNING_RATE,
        weight_decay=WEIGHT_DECAY
    )

    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(
        optimizer,
        mode="min",
        factor=0.5,
        patience=4,
        min_lr=1e-5
    )

    # --------------------------------------------------------
    # OUTPUT DIRECTORIES
    # --------------------------------------------------------

    MODEL_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    METRIC_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    PREDICTION_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    # --------------------------------------------------------
    # TRAINING
    # --------------------------------------------------------

    rng = np.random.default_rng(SEED)

    best_loss = float("inf")
    best_epoch = 0
    best_state = None

    patience_counter = 0

    history = []

    if DEVICE.type == "cuda":
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()

    start_time = time.perf_counter()

    for epoch in range(1, MAX_EPOCHS + 1):

        model.train()

        permutation = rng.permutation(
            X_fit.shape[0]
        )

        epoch_loss = 0.0
        processed = 0

        for start in range(
            0,
            len(permutation),
            BATCH_SIZE
        ):

            indices = permutation[
                start:start + BATCH_SIZE
            ]

            x, y = get_batch(
                X_fit,
                y_fit,
                indices
            )

            optimizer.zero_grad(
                set_to_none=True
            )

            logits = model(x)

            loss = criterion(
                logits,
                y
            )

            loss.backward()

            nn.utils.clip_grad_norm_(
                model.parameters(),
                max_norm=1.0
            )

            optimizer.step()

            epoch_loss += (
                loss.item() * len(indices)
            )

            processed += len(indices)

        train_loss = epoch_loss / processed

        # No gradient updates during validation.

        val_metrics, _, _ = evaluate(
            model,
            X_val,
            y_val
        )

        val_loss = val_metrics["macro_loss"]

        scheduler.step(val_loss)

        history.append({

            "model": "PyKAN",

            "k": k,

            "epoch": epoch,

            "train_loss": train_loss,

            "validation_macro_loss": val_loss,

            "validation_accuracy": val_metrics["accuracy"],

            "validation_macro_f1": val_metrics["macro_f1"],

            "validation_macro_roc_auc": val_metrics["macro_roc_auc"],

            "learning_rate": optimizer.param_groups[0]["lr"]

        })

        improved = (
            val_loss < best_loss - MIN_DELTA
        )

        if improved:

            best_loss = val_loss

            best_epoch = epoch

            best_state = deepcopy(
                model.state_dict()
            )

            patience_counter = 0

        else:

            patience_counter += 1

        if epoch == 1 or epoch % 5 == 0:

            print(
                f"Epoch {epoch:03d} | "
                f"train loss={train_loss:.4f} | "
                f"val macro loss={val_loss:.4f} | "
                f"val macro F1={val_metrics['macro_f1']:.4f} | "
                f"LR={optimizer.param_groups[0]['lr']:.6f}"
            )

        if patience_counter >= PATIENCE:

            print(
                f"\nEarly stopping: {epoch}. epoch"
            )

            break

    elapsed = time.perf_counter() - start_time

    peak_memory_mb = 0.0

    if DEVICE.type == "cuda":

        peak_memory_mb = (
            torch.cuda.max_memory_allocated()
            / 1024**2
        )

    # --------------------------------------------------------
    # RESTORE BEST MODEL
    # --------------------------------------------------------

    if best_state is None:
        raise RuntimeError(
            f"No best checkpoint: k={k}"
        )

    model.load_state_dict(best_state)

    # --------------------------------------------------------
    # FINAL VALIDATION
    # --------------------------------------------------------

    val_metrics, predictions, probabilities = evaluate(
        model,
        X_val,
        y_val
    )

    print("\nBest epoch:", best_epoch)

    print(
        "Validation accuracy:",
        round(val_metrics["accuracy"], 4)
    )

    print(
        "Validation balanced accuracy:",
        round(val_metrics["balanced_accuracy"], 4)
    )

    print(
        "Validation macro F1:",
        round(val_metrics["macro_f1"], 4)
    )

    print(
        "Validation ROC-AUC:",
        round(val_metrics["macro_roc_auc"], 4)
    )

    print(
        "Training time:",
        round(elapsed, 2),
        "seconds"
    )

    print(
        "Peak GPU memory:",
        round(peak_memory_mb, 2),
        "MB"
    )

    # --------------------------------------------------------
    # SAVE MODEL
    # --------------------------------------------------------

    checkpoint = {

        "model_state_dict": model.state_dict(),

        "k": k,

        "input_dim": 4 ** k,

        "hidden_dim": PYKAN_WIDTHS[k],

        "grid_size": GRID_SIZE,

        "spline_order": SPLINE_ORDER,

        "base_fun": "silu",

        "grid_range": grid_range,

        "symbolic_enabled": False,

        "save_act": False,

        "speed_mode": True,

        "class_names": CLASS_NAMES,

        "best_epoch": best_epoch,

        "seed": SEED

    }

    checkpoint_path = (
        MODEL_DIR / f"pykan_k{k}_best.pt"
    )

    torch.save(
        checkpoint,
        checkpoint_path
    )

    # --------------------------------------------------------
    # SAVE PREDICTIONS
    # --------------------------------------------------------

    save_predictions(
        PREDICTION_DIR / f"validation_k{k}.tsv",
        val_metadata,
        y_val,
        predictions,
        probabilities
    )

    # --------------------------------------------------------
    # SAVE CLASS METRICS
    # --------------------------------------------------------

    save_class_metrics(
        METRIC_DIR / f"pykan_class_metrics_k{k}.tsv",
        y_val,
        predictions,
        k
    )

    # --------------------------------------------------------
    # SAVE CONFUSION MATRIX
    # --------------------------------------------------------

    cm = confusion_matrix(
        y_val,
        predictions,
        labels=[0, 1, 2]
    )

    with (
        METRIC_DIR / f"pykan_confusion_matrix_k{k}.tsv"
    ).open(
        "w",
        encoding="utf-8",
        newline=""
    ) as f:

        writer = csv.writer(
            f,
            delimiter="\t"
        )

        writer.writerow([
            "true_class",
            *CLASS_NAMES
        ])

        for i, cls in enumerate(CLASS_NAMES):

            writer.writerow([
                cls,
                *cm[i].tolist()
            ])

    return {

        "model": "PyKAN",

        "k": k,

        "input_features": 4 ** k,

        "hidden_dim": PYKAN_WIDTHS[k],

        "parameters": parameters,

        "grid_size": GRID_SIZE,

        "spline_order": SPLINE_ORDER,

        "grid_range": grid_range,

        "batch_size": BATCH_SIZE,

        "best_epoch": best_epoch,

        "train_samples": len(y_fit),

        "validation_samples": len(y_val),

        "validation_accuracy": val_metrics["accuracy"],

        "validation_balanced_accuracy": val_metrics["balanced_accuracy"],

        "validation_macro_precision": val_metrics["macro_precision"],

        "validation_macro_recall": val_metrics["macro_recall"],

        "validation_macro_f1": val_metrics["macro_f1"],

        "validation_weighted_f1": val_metrics["weighted_f1"],

        "validation_macro_roc_auc": val_metrics["macro_roc_auc"],

        "validation_macro_pr_auc": val_metrics["macro_pr_auc"],

        "validation_macro_loss": val_metrics["macro_loss"],

        "training_time_seconds": elapsed,

        "peak_gpu_memory_mb": peak_memory_mb,

        "checkpoint": str(checkpoint_path)

    }, history


# ============================================================
# MAIN
# ============================================================

def main():

    fit_metadata = read_metadata(
        FIT_METADATA
    )

    val_metadata = read_metadata(
        VAL_METADATA
    )

    check_groups(
        fit_metadata,
        val_metadata
    )

    print("\nFit train fragments:", len(fit_metadata))
    print("Validation fragments:", len(val_metadata))

    print("\nFit train class distribution:")

    print(
        Counter(row["class"] for row in fit_metadata)
    )

    print("\nValidation class distribution:")

    print(
        Counter(row["class"] for row in val_metadata)
    )

    results = []
    all_history = []

    for k in K_VALUES:

        result, history = train_one_k(
            k,
            fit_metadata,
            val_metadata
        )

        results.append(result)
        all_history.extend(history)

    # --------------------------------------------------------
    # SAVE RESULTS
    # --------------------------------------------------------

    METRIC_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    results_path = (
        METRIC_DIR / "pykan_validation_results.tsv"
    )

    with results_path.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(results[0].keys()),
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(results)

    history_path = (
        METRIC_DIR / "pykan_training_history.tsv"
    )

    with history_path.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=list(all_history[0].keys()),
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(all_history)

    # --------------------------------------------------------
    # SAVE CONFIGURATION
    # --------------------------------------------------------

    config_path = MODEL_DIR / "pykan_config.json"

    with config_path.open(
        "w",
        encoding="utf-8"
    ) as f:

        json.dump({

            "architecture": {
                str(k): [
                    4 ** k,
                    PYKAN_WIDTHS[k],
                    3
                ]
                for k in K_VALUES
            },

            "grid_size": GRID_SIZE,

            "spline_order": SPLINE_ORDER,

            "base_fun": "silu",

            "symbolic_enabled": False,

            "save_act": False,

            "speed_mode": True,

            "auto_save": False,

            "optimizer": "AdamW",

            "learning_rate": LEARNING_RATE,

            "weight_decay": WEIGHT_DECAY,

            "batch_size": BATCH_SIZE,

            "maximum_epochs": MAX_EPOCHS,

            "early_stopping_patience": PATIENCE,

            "random_seed": SEED,

            "device": str(DEVICE),

            "validation_selection": "macro_class_loss",

            "extra_pykan_regularization": "not applied",

            "grid_range": "derived from fit-train maximum with 5% margin",

            "grid_margin_factor": GRID_MARGIN_FACTOR

        }, f, indent=4)

    # --------------------------------------------------------
    # FINAL REPORT
    # --------------------------------------------------------

    print("\n" + "=" * 85)
    print("PyKAN KÍSÉRLETEK BEFEJEZŐDTEK")
    print("=" * 85)

    print(
        f"{'k':<6}"
        f"{'Accuracy':<12}"
        f"{'Macro F1':<12}"
        f"{'Bal. Acc':<12}"
        f"{'ROC-AUC':<12}"
        f"{'Epoch':<8}"
    )

    for result in results:

        print(
            f"{result['k']:<6}"
            f"{result['validation_accuracy']:<12.4f}"
            f"{result['validation_macro_f1']:<12.4f}"
            f"{result['validation_balanced_accuracy']:<12.4f}"
            f"{result['validation_macro_roc_auc']:<12.4f}"
            f"{result['best_epoch']:<8}"
        )

    print("\nResults:", results_path)

    print("History:", history_path)

    print("Models:", MODEL_DIR)

    print("\nTest dataset was not used.")
    print("All checkpoints were selected using validation data.")


if __name__ == "__main__":

    try:
        main()

    except Exception as error:

        print(
            f"\nHIBA: {error}",
            file=sys.stderr
        )

        raise
