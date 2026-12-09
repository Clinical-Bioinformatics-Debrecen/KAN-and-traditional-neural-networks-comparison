# PyKAN Implementation and Final Model Comparison

## Objective

This project compares three model families for genomic sequence
classification: Multilayer Perceptron (MLP), Efficient-KAN and original
PyKAN. The three classes are chromosome, plasmid and bacteriophage.

Input representations are normalized k-mer frequency vectors for
k = 3, 4, 5, 6 and 7.

## Data and evaluation

All models used the same feature matrices and data splits.

| Subset | Fragments |
|---|---:|
| Fit-train | 4,947 |
| Validation | 1,233 |
| Independent test | 1,143 |

The independent test set contains 381 fragments per class.
Genetic-group separation was verified: 152 train/validation groups
and 40 test groups, with no overlap.

| k-mer | Input features |
|---|---:|
| 3-mer | 64 |
| 4-mer | 256 |
| 5-mer | 1,024 |
| 6-mer | 4,096 |
| 7-mer | 16,384 |

## PyKAN architecture

Package: `pykan==0.2.8`

Each model uses architecture `[4**k, hidden_width, 3]`.

| k-mer | Hidden width | Trainable parameters |
|---|---:|---:|
| 3-mer | 18 | 16,884 |
| 4-mer | 11 | 39,886 |
| 5-mer | 10 | 143,780 |
| 6-mer | 9 | 516,474 |
| 7-mer | 9 | 2,064,762 |

Hidden widths were selected to approximately match the MLP parameter
counts. This controls model size approximately, but does not imply
identical model capacity or regularization.

PyKAN settings:
- Grid size: 5
- Spline order: 3
- Base function: SiLU
- Symbolic branch disabled
- Activation storage disabled
- Numerical speed mode enabled
- Automatic checkpoint saving disabled

The grid interval for each k-mer was derived only from the fit-train
feature maximum, with a 5% margin. Validation and test data were not
used to determine the grid range.

## Training configuration

| Setting | Value |
|---|---:|
| Optimizer | AdamW |
| Learning rate | 0.001 |
| Weight decay | 0.0001 |
| Batch size | 32 |
| Maximum epochs | 100 |
| Early-stopping patience | 12 |
| Random seed | 42 |
| Gradient clipping | 1.0 |
| Checkpoint selection | Validation macro loss |

Class weights were calculated from fit-train labels. The learning-rate
scheduler was ReduceLROnPlateau.

## PyKAN validation results

| k-mer | Accuracy | Macro F1 | Balanced accuracy | Macro ROC-AUC |
|---|---:|---:|---:|---:|
| 3-mer | 0.6180 | 0.6133 | 0.6190 | 0.7829 |
| 4-mer | 0.5929 | 0.5930 | 0.5930 | 0.7585 |
| 5-mer | 0.6018 | 0.6007 | 0.6024 | 0.7776 |
| 6-mer | 0.5977 | 0.5972 | 0.5981 | 0.7747 |
| 7-mer | 0.5458 | 0.5427 | 0.5468 | 0.7427 |

Best epochs for k = 3, 4, 5, 6 and 7 were 11, 12, 28, 32 and 94.

## Final independent test results

All 15 validation-selected checkpoints were evaluated on the same
independent test set.

| Model | k-mer | Accuracy | Macro F1 | ROC-AUC | Macro AP |
|---|---:|---:|---:|---:|---:|
| MLP | 3 | 0.6352 | 0.6347 | 0.7814 | 0.6690 |
| MLP | 4 | 0.6457 | 0.6450 | 0.8099 | 0.7016 |
| MLP | 5 | 0.6212 | 0.6202 | 0.7930 | 0.6763 |
| MLP | 6 | 0.6299 | 0.6279 | 0.7933 | 0.6910 |
| MLP | 7 | 0.6535 | 0.6520 | 0.8309 | 0.7372 |
| Efficient-KAN | 3 | 0.6308 | 0.6286 | 0.7931 | 0.6933 |
| Efficient-KAN | 4 | 0.6115 | 0.6095 | 0.7842 | 0.6559 |
| Efficient-KAN | 5 | 0.6273 | 0.6265 | 0.7942 | 0.6808 |
| Efficient-KAN | 6 | 0.6299 | 0.6291 | 0.8107 | 0.7080 |
| Efficient-KAN | 7 | 0.6203 | 0.6194 | 0.8030 | 0.6955 |
| PyKAN | 3 | 0.6080 | 0.6041 | 0.7851 | 0.6763 |
| PyKAN | 4 | 0.6080 | 0.6072 | 0.7747 | 0.6446 |
| PyKAN | 5 | 0.6150 | 0.6132 | 0.7969 | 0.6825 |
| PyKAN | 6 | 0.6404 | 0.6400 | 0.8123 | 0.7103 |
| PyKAN | 7 | 0.5879 | 0.5855 | 0.7653 | 0.6390 |

The strongest MLP test result was obtained with 7-mer features
(Macro F1 = 0.6520). The strongest Efficient-KAN result was obtained
with 6-mer features (Macro F1 = 0.6291). The strongest PyKAN result
was obtained with 6-mer features (Macro F1 = 0.6400).

These are descriptive test results. They must not be used for
post-hoc model selection or additional hyperparameter tuning.

## Interpretation and limitations

The best-performing k-mer representation differs between model
families. MLP performed best with 7-mer features, while PyKAN performed
best with 6-mer features. PyKAN was competitive, but its performance
decreased at 7-mer; phage recognition was particularly challenging.

Parameter-count matching does not imply equivalent model capacity.
The results describe the evaluated configurations and single random
seed; they do not establish that one architecture is universally
superior.

## Reproducibility

This upload includes source code, environment requirements and result
summaries. Large generated artifacts are intentionally excluded:
- Model checkpoints (`.pt`)
- Sparse feature matrices (`.npz`)
- Raw FASTA data
- Fragment-level prediction files

To rerun training or final evaluation, the corresponding feature
matrices and checkpoint files must be made available at the paths
expected by the scripts.

The final evaluator uses the original MLP and Efficient-KAN validation
selection manifest and checkpoints. Set `KAN_ORIGINAL_ROOT` if the
original worktree is not located next to the PyKAN worktree.

## Environment

Tested with Python 3.11.18, PyTorch 2.2.2+cu121, NumPy 1.26.4,
pandas 2.2.3, PyKAN 0.2.8 and an NVIDIA GeForce RTX 3050 6 GB Laptop GPU.

Install PyTorch separately with a compatible platform build.
For the tested CUDA 12.1 build:

`python -m pip install torch==2.2.2 --index-url https://download.pytorch.org/whl/cu121`

Then install the remaining packages:

`python -m pip install -r requirements-pykan.txt`

Efficient-KAN 0.1.0 is included under `vendor/efficient_kan/`
with its original MIT license and copyright notice.
