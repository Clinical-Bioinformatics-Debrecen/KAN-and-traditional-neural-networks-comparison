#!/usr/bin/env python3
"""Run a small, reproducible LR/weight-decay search for the MLP and KAN baselines.

Uses the existing train_one_k() implementations without modifying the baseline
scripts. All new artifacts are written below a timestamped results directory.
The test split is never loaded or evaluated.
"""

import csv
import gc
import importlib.util
import json
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path.cwd()
SCRIPT_DIR = ROOT / "scripts" / "evaluation"
METRIC_DIR = ROOT / "results" / "metrics" / "models"

K_VALUES = [3, 4, 5, 6, 7]
CLASSES = ["chromosome", "plasmid", "phage"]

# The baseline (lr=0.001, wd=0.0001) already exists and is not retrained.
CONFIGS = [
    {"name": "lr_5e-4_wd_1e-4", "learning_rate": 0.0005, "weight_decay": 0.0001},
    {"name": "lr_1e-3_wd_1e-3", "learning_rate": 0.001, "weight_decay": 0.001},
    {"name": "lr_5e-4_wd_1e-3", "learning_rate": 0.0005, "weight_decay": 0.001},
]


def load_module(name: str, path: Path):
    if not path.is_file():
        raise FileNotFoundError(f"Baseline training script not found: {path}")
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load module from {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def read_tsv(path: Path):
    if not path.is_file():
        raise FileNotFoundError(f"Required TSV not found: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows):
    if not rows:
        raise ValueError(f"No rows to write: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    # Keep column order based on first appearance across the rows.
    fields = []
    seen = set()
    for row in rows:
        for key in row:
            if key not in seen:
                seen.add(key)
                fields.append(key)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def probability_metrics(prediction_file: Path):
    rows = read_tsv(prediction_file)
    if not rows:
        raise ValueError(f"Prediction file is empty: {prediction_file}")
    if "class" not in rows[0]:
        raise ValueError(f"Missing 'class' column in {prediction_file}")

    y_true = np.asarray([row["class"] for row in rows])
    scores = np.asarray(
        [[float(row[f"prob_{cls}"]) for cls in CLASSES] for row in rows],
        dtype=float,
    )
    if not np.isfinite(scores).all() or (scores < 0).any() or (scores > 1).any():
        raise ValueError(f"Invalid class probabilities in {prediction_file}")
    if not np.allclose(scores.sum(axis=1), 1.0, atol=1e-4):
        raise ValueError(f"Class probabilities do not sum to 1 in {prediction_file}")

    aucs, aps = [], []
    for index, cls in enumerate(CLASSES):
        y_binary = (y_true == cls).astype(int)
        if y_binary.min() == y_binary.max():
            raise ValueError(f"Validation data has no positive/negative examples for {cls}")
        aucs.append(roc_auc_score(y_binary, scores[:, index]))
        aps.append(average_precision_score(y_binary, scores[:, index]))
    return float(np.mean(aucs)), float(np.mean(aps))


def add_baseline_rows(model_name: str, module, comparison_lookup):
    path = METRIC_DIR / f"{model_name}_validation_results.tsv"
    rows = read_tsv(path)
    normalized = []
    for source in rows:
        row = dict(source)
        k = str(row["k"])
        row.update({
            "model": model_name,
            "configuration": "baseline",
            "learning_rate": module.LEARNING_RATE,
            "weight_decay": module.WEIGHT_DECAY,
        })
        metrics = comparison_lookup.get((model_name, k), {})
        row["validation_macro_roc_auc"] = metrics.get("ROC_AUC", row.get("validation_macro_roc_auc", ""))
        row["validation_macro_pr_auc"] = metrics.get(
            "PR_AUC_average_precision", row.get("validation_macro_pr_auc", "")
        )
        normalized.append(row)
    return normalized


def run_model(model_name: str, module, run_dir: Path):
    print("\n" + "=" * 78)
    print(f"STARTING {model_name.upper()} HYPERPARAMETER SEARCH")
    print("=" * 78)

    fit_metadata = module.read_metadata(module.FIT_METADATA)
    val_metadata = module.read_metadata(module.VAL_METADATA)
    module.check_groups(fit_metadata, val_metadata)

    all_rows = []

    for config in CONFIGS:
        print("\n" + "-" * 78)
        print(f"{model_name.upper()} | {config['name']}")
        print(f"Learning rate: {config['learning_rate']} | Weight decay: {config['weight_decay']}")
        print("-" * 78)

        config_dir = run_dir / model_name / config["name"]
        if config_dir.exists() and any(config_dir.iterdir()):
            raise FileExistsError(f"Output directory is not empty: {config_dir}")

        module.LEARNING_RATE = config["learning_rate"]
        module.WEIGHT_DECAY = config["weight_decay"]
        module.MODEL_DIR = config_dir / "models"
        module.METRIC_DIR = config_dir / "metrics"
        module.PREDICTION_DIR = config_dir / "predictions"

        result_rows = []
        history_rows = []

        for k in K_VALUES:
            result, history = module.train_one_k(k, fit_metadata, val_metadata)
            row = dict(result)
            row.update({
                "model": model_name,
                "configuration": config["name"],
                "learning_rate": config["learning_rate"],
                "weight_decay": config["weight_decay"],
            })

            prediction_file = module.PREDICTION_DIR / f"validation_k{k}.tsv"
            macro_auc, macro_ap = probability_metrics(prediction_file)
            row["validation_macro_roc_auc"] = macro_auc
            row["validation_macro_pr_auc"] = macro_ap
            result_rows.append(row)
            all_rows.append(row)

            for history_row in history:
                item = dict(history_row)
                item.update({
                    "model": model_name,
                    "configuration": config["name"],
                    "learning_rate_config": config["learning_rate"],
                    "weight_decay_config": config["weight_decay"],
                })
                history_rows.append(item)

            print(
                f"{model_name.upper()} {k}-mer | "
                f"Macro-F1={float(row['validation_macro_f1']):.4f} | "
                f"ROC-AUC={macro_auc:.4f} | AP={macro_ap:.4f} | "
                f"best epoch={row['best_epoch']}"
            )

            # Release cached GPU allocations between k-mer runs.
            gc.collect()
            if module.torch.cuda.is_available():
                module.torch.cuda.empty_cache()

        write_tsv(config_dir / "validation_results.tsv", result_rows)
        write_tsv(config_dir / "training_history.tsv", history_rows)

        config_record = {
            "model": model_name,
            "configuration": config["name"],
            "learning_rate": config["learning_rate"],
            "weight_decay": config["weight_decay"],
            "batch_size": module.BATCH_SIZE,
            "maximum_epochs": module.MAX_EPOCHS,
            "early_stopping_patience": module.PATIENCE,
            "seed": getattr(module, "INPUT_SEED", getattr(module, "SEED", None)),
            "k_values": K_VALUES,
            "checkpoint_selection": "minimum validation macro loss (unchanged baseline logic)",
            "hyperparameter_comparison_metric": "validation macro F1",
            "test_set_used": False,
        }
        with (config_dir / "config.json").open("w", encoding="utf-8") as handle:
            json.dump(config_record, handle, indent=2)

        print(f"Saved: {config_dir}")

    return all_rows


def main():
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    run_dir = ROOT / "results" / "hyperparameter_search" / f"run_{timestamp}"
    run_dir.mkdir(parents=True, exist_ok=False)

    print("=" * 78)
    print("MLP + KAN HYPERPARAMETER SEARCH")
    print("=" * 78)
    print("Output directory:", run_dir)
    print("New configurations per model:", len(CONFIGS))
    print("K-mer values:", K_VALUES)
    print("New training runs:", len(CONFIGS) * len(K_VALUES) * 2)
    print("Test data will not be loaded or used.")

    # Load baseline probability metrics generated in the previous evaluation step.
    probability_file = METRIC_DIR / "mlp_kan_probability_comparison.tsv"
    comparison_lookup = {}
    if probability_file.is_file():
        for row in read_tsv(probability_file):
            if row.get("scope") == "macro":
                comparison_lookup[(row["model"], str(row["k"]))] = row

    mlp_module = load_module("mlp_baseline_for_search", SCRIPT_DIR / "train_mlp_baseline.py")
    kan_module = load_module("kan_baseline_for_search", SCRIPT_DIR / "train_kan_baseline.py")

    combined = []
    combined.extend(add_baseline_rows("mlp", mlp_module, comparison_lookup))
    combined.extend(add_baseline_rows("kan", kan_module, comparison_lookup))

    combined.extend(run_model("mlp", mlp_module, run_dir))
    combined.extend(run_model("kan", kan_module, run_dir))

    # Store checkpoint paths relative to the repository root.
    # This makes generated manifests portable across machines.
    project_root = ROOT.resolve()

    for row in combined:
        raw_checkpoint = row.get("checkpoint", "").strip()
        if not raw_checkpoint:
            raise ValueError(
                f"Missing checkpoint path for {row.get('model')} k={row.get('k')}"
            )

        checkpoint_path = Path(raw_checkpoint)
        if not checkpoint_path.is_absolute():
            checkpoint_path = project_root / checkpoint_path

        checkpoint_path = checkpoint_path.resolve()

        try:
            relative_checkpoint = checkpoint_path.relative_to(project_root)
        except ValueError as exc:
            raise ValueError(
                f"Checkpoint is outside the project root: {checkpoint_path}"
            ) from exc

        if not checkpoint_path.is_file():
            raise FileNotFoundError(
                f"Selected checkpoint does not exist: {checkpoint_path}"
            )

        row["checkpoint"] = relative_checkpoint.as_posix()

    write_tsv(run_dir / "hyperparameter_search_all_results.tsv", combined)

    # Select the best configuration separately for each model and k-mer size.
    best_by_model_k = {}
    for row in combined:
        key = (row["model"], str(row["k"]))
        score = float(row["validation_macro_f1"])
        if key not in best_by_model_k or score > float(best_by_model_k[key]["validation_macro_f1"]):
            best_by_model_k[key] = row
    best_rows = [best_by_model_k[key] for key in sorted(best_by_model_k)]
    write_tsv(run_dir / "best_configuration_by_model_and_k.tsv", best_rows)

    best_by_model = {}
    for row in combined:
        key = row["model"]
        score = float(row["validation_macro_f1"])
        if key not in best_by_model or score > float(best_by_model[key]["validation_macro_f1"]):
            best_by_model[key] = row
    write_tsv(run_dir / "best_configuration_overall_by_model.tsv", [best_by_model[k] for k in sorted(best_by_model)])

    print("\n" + "=" * 78)
    print("HYPERPARAMETER SEARCH COMPLETED")
    print("=" * 78)
    print("All results:", run_dir / "hyperparameter_search_all_results.tsv")
    print("Best per model and k:", run_dir / "best_configuration_by_model_and_k.tsv")
    print("Best overall per model:", run_dir / "best_configuration_overall_by_model.tsv")
    print("\nBest overall configurations (selected by validation Macro-F1):")
    for model_name in sorted(best_by_model):
        row = best_by_model[model_name]
        print(
            f"{model_name.upper()}: config={row['configuration']}, k={row['k']}, "
            f"Macro-F1={float(row['validation_macro_f1']):.4f}, "
            f"ROC-AUC={float(row.get('validation_macro_roc_auc') or 0):.4f}, "
            f"AP={float(row.get('validation_macro_pr_auc') or 0):.4f}"
        )
    print("\nThe test set was not used.")


if __name__ == "__main__":
    main()
