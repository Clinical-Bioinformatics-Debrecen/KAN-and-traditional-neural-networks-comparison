# Reproducible MLP/KAN Training and Final Test Evaluation

## Purpose

This document describes the reproducible workflow from genomic
fragment generation to the independent final test evaluation of
MLP and KAN models.

Model selection is performed using validation data only.
The independent test set is not used for hyperparameter selection,
checkpoint selection, or model tuning.

All commands must be executed from the repository root.

## 1. Balanced fragment generation

Script:

    scripts/evaluation/create_balanced_fragments.py

Command:

    python scripts/evaluation/create_balanced_fragments.py

Inputs:

- data/metadata/train_test_split_manifest.tsv
- FASTA files referenced by the manifest

The script requires 209 eligible modeling samples and uses the
genetic group assignments and original train/test labels.

Fragment generation settings:

- Fragment length: 1,000 bp
- Maximum candidate fragments per genome: 60
- Random seed: 42
- Non-overlapping windows
- Only canonical A, C, G and T sequences are retained
- Fragment allocation is balanced across original genomes
- Genetic groups are checked for train/test separation

The random generator is initialized separately for each sample
using the global seed and sample identifier.

Output directory:

    data/processed/fragments_1000bp/

Main outputs:

- train_fragments.fasta
- test_fragments.fasta
- fragment_manifest.tsv
- fragment_summary.tsv

## 2. K-mer feature generation

Script:

    scripts/evaluation/create_kmer_features.py

Command:

    python scripts/evaluation/create_kmer_features.py

Inputs:

- data/processed/fragments_1000bp/train_fragments.fasta
- data/processed/fragments_1000bp/test_fragments.fasta
- data/processed/fragments_1000bp/fragment_manifest.tsv

The script validates fragment identifiers, sequence lengths,
DNA alphabet, metadata consistency and train/test assignments.

It generates normalized k-mer frequency features for k=3, 4, 5, 6
and 7. The expected dataset contains 6,180 training fragments and
1,143 test fragments.

Output directory:

    data/processed/kmer_features/

Main outputs:

- train_metadata.tsv
- test_metadata.tsv
- class_labels.tsv
- k3_vocabulary.tsv through k7_vocabulary.tsv
- train_k3.npz through train_k7.npz
- test_k3.npz through test_k7.npz
- kmer_feature_summary.tsv

## 3. Group-aware fit/validation/test split

Script:

    scripts/evaluation/create_group_aware_validation_split.py

Command:

    python scripts/evaluation/create_group_aware_validation_split.py

Inputs:

- data/metadata/train_test_split_manifest.tsv
- data/processed/kmer_features/train_metadata.tsv
- data/processed/kmer_features/test_metadata.tsv
- data/processed/kmer_features/train_k3.npz through train_k7.npz
- data/processed/kmer_features/test_k3.npz through test_k7.npz

The script splits the original training samples into fit-training
and validation partitions while preserving genetic group integrity.
The independent test partition is carried forward unchanged.

The selected random seed and validation fold are defined in the
script and recorded in the sample-level output manifest.

Outputs:

    data/metadata/model_train_validation_split.tsv

    data/processed/kmer_features/model_splits/

The split directory contains:

- fit_train_metadata.tsv
- validation_metadata.tsv
- test_metadata.tsv
- fit_train_k3.npz through fit_train_k7.npz
- validation_k3.npz through validation_k7.npz
- test_k3.npz through test_k7.npz

The output manifest records the model split, validation seed and
selected validation fold for each sample.

## 4. MLP/KAN hyperparameter search

Script:

    scripts/evaluation/run_hyperparameter_search.py

Command:

    python scripts/evaluation/run_hyperparameter_search.py

The search uses the fit-training and validation partitions.
The MLP and KAN baseline implementations provide the training
functions and check that genetic groups are not shared between
fit-training and validation data.

Inputs include:

- data/processed/kmer_features/model_splits/fit_train_metadata.tsv
- data/processed/kmer_features/model_splits/validation_metadata.tsv
- Fit-training and validation k-mer matrices
- Existing baseline validation metrics under results/metrics/models/

The search evaluates the predefined learning-rate and weight-decay
configurations for both model families and k-mer sizes 3 through 7.

Checkpoint selection within a configuration follows the existing
validation macro-loss early-stopping logic.
Hyperparameter configurations are compared using validation
Macro-F1.

The test partition is not loaded or used by the search.

Each execution creates a timestamped directory:

    results/hyperparameter_search/run_YYYYMMDD_HHMMSS/

Important outputs include:

- hyperparameter_search_all_results.tsv
- best_configuration_by_model_and_k.tsv
- best_configuration_overall_by_model.tsv
- Configuration-specific checkpoints
- Validation results and training histories
- config.json files

Checkpoint paths in generated result manifests are stored relative
to the repository root. Checkpoints must remain available at the
paths recorded in the manifest.

## 5. Fixed selection manifest for the reported evaluation

The repository includes a fixed selection manifest and the
corresponding selected checkpoint files:

    results/final_test_selection/best_configuration_by_model_and_k.tsv

    results/final_test_selection/checkpoints/

The manifest contains exactly ten selections: one MLP and one KAN
checkpoint for each k-mer size from 3 to 7.

The checkpoint paths are relative to the repository root.

This fixed manifest preserves the selected configurations used
for the reported final evaluation. It allows that specific
evaluation to be reproduced without repeating model training.

## 6. Independent final test evaluation

Script:

    scripts/evaluation/evaluate_final_test.py

Run from the repository root.

To use the fixed, version-controlled selection manifest:

    python scripts/evaluation/evaluate_final_test.py

To specify a manifest generated by a particular hyperparameter
search run:

    python scripts/evaluation/evaluate_final_test.py --selection-manifest results/hyperparameter_search/run_YYYYMMDD_HHMMSS/best_configuration_by_model_and_k.tsv

The --selection-manifest argument accepts an absolute path or a
path relative to the repository root.

Required inputs:

- data/processed/kmer_features/model_splits/test_metadata.tsv
- data/processed/kmer_features/model_splits/test_k3.npz through test_k7.npz
- The ten checkpoint files referenced by the selection manifest
- scripts/evaluation/train_mlp_baseline.py
- scripts/evaluation/train_kan_baseline.py

The script validates that the manifest contains exactly one
selection for every MLP/KAN and k=3..7 combination.

Each execution creates a timestamped directory:

    results/final_evaluation/run_YYYYMMDD_HHMMSS/

Outputs include:

- test_metrics_by_model_and_k.tsv
- test_class_metrics.tsv
- evaluation_manifest.tsv
- evaluation_metadata.json
- predictions/
- confusion_matrices/

The evaluation metadata records the selection manifest used and
confirms that the test set was not used for model selection.

## 7. Reproducibility notes

To reproduce the reported final evaluation, use the fixed
selection manifest and its corresponding checkpoint files.

To perform a new model-selection run, execute the fragment
generation, feature generation, group-aware validation split,
and hyperparameter search steps in order. Then pass the newly
generated selection manifest to the final evaluation script.

A new hyperparameter search may select different configurations.
Its output is a distinct model-selection run.

Final test results must not be used for further model tuning.
