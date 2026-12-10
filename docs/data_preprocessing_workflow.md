# Group-aware preprocessing workflow

## 1. Purpose

This workflow creates a unified genetic group assignment manifest
and a group-aware train/test split for three genomic sequence classes:

- Bacterial chromosomes
- Plasmids
- Bacteriophages

The central entry point is:

`python scripts/run_group_aware_preprocessing.py`

It executes four processing steps in a predefined order.

## 2. Prerequisites

Run all commands from the repository root.

The workflow requires Python 3 and uses the Python standard library.

The following input files must be available:

| Input | Purpose |
|---|---|
| results/metrics/plasmids/plasmid_mash_pairs.tsv | Raw pairwise Mash comparisons |
| data/metadata/plasmids/plasmid_fasta_download_manifest.tsv | Plasmid metadata |
| data/metadata/combined_sequence_manifest.tsv | Combined sequence metadata |
| data/metadata/phages/phage_representatives_votu_mapping.tsv | Phage vOTU mapping |
| results/metrics/{species}_representative_10_provisional.tsv | Chromosome representatives |

Seven bacterial species are included in the chromosome representative files.

The raw Mash dataset contains 2,415 pairwise comparisons
among 70 representative plasmids (70 choose 2).

**Important:** The workflow uses the existing version-controlled
Mash pairwise results. It does not regenerate the original Mash
measurements or execute the Mash command-line program.

## 3. Execution order

### Step 1: Annotate pairwise Mash results

Script:

`scripts/evaluation/analyze_plasmid_mash.py`

Inputs:
- Raw pairwise Mash results
- Plasmid FASTA download manifest

Output:

`results/metrics/plasmids/plasmid_mash_pairs_annotated.tsv`

The script associates plasmid accessions with their host species.

### Step 2: Create plasmid similarity groups

Script:

`scripts/evaluation/create_plasmid_groups.py`

Shared implementation:

`scripts/evaluation/plasmid_grouping.py`

Input:

`results/metrics/plasmids/plasmid_mash_pairs_annotated.tsv`

Grouping criteria:
- Mash distance <= 0.05
- P-value <= 0.01

The algorithm uses connected components of an undirected
similarity graph.

This allows transitive grouping: A and C can belong to
the same component through B even if the direct A-C
comparison does not meet the thresholds.

The output also records whether all pairwise comparisons
within a component satisfy both thresholds.

Output:

`results/metrics/plasmids/plasmid_mash_groups_005.tsv`

Current dataset: 70 plasmids assigned to 54 components.


### Step 3: Build the unified genetic group manifest

Script:

`scripts/evaluation/build_group_assignment_manifest.py`

Inputs:
- `data/metadata/combined_sequence_manifest.tsv`
- Seven chromosome representative files in `results/metrics/`
- `results/metrics/plasmids/plasmid_mash_groups_005.tsv`
- `data/metadata/phages/phage_representatives_votu_mapping.tsv`

The script assigns a genetic group to every sequence:

| Sequence class | Grouping method |
|---|---|
| Chromosomes | ANI 99.5% clusters |
| Plasmids | Mash connected components |
| Bacteriophages | vOTU assignments |

The resulting manifest contains 210 original records.
It adds the following fields:

- `group_id`: genetic group identifier
- `group_method`: method used to assign the group
- `include_in_modeling`: whether the record is included in modeling
- `duplicate_of`: accession of the retained record for a known duplicate

The previously identified duplicate plasmid pair is handled explicitly:
`NZ_CP062773.1` is excluded from modeling and
`NZ_CP062741.1` is retained.

Output:

`data/metadata/sequence_group_assignments.tsv`

### Step 4: Create a group-aware train/test split

Script:

`scripts/evaluation/create_group_aware_train_test_split.py`

Input:

`data/metadata/sequence_group_assignments.tsv`

The split is performed independently for each sequence class.
All members of a genetic group are assigned to the same partition.
The algorithm selects complete groups while targeting an 80:20
train/test ratio and balancing the test set across host species.

The random seeds are:

| Sequence class | Random seed |
|---|---:|
| Chromosome | 42 |
| Plasmid | 43 |
| Phage | 44 |

The output manifest adds:

- `split`: train, test, or excluded_duplicate
- `split_seed`: actual seed used for the sequence class
- `test_fraction`: target test fraction (0.20)

The script validates that no genetic group is shared between
the train and test partitions.

Output:

`data/metadata/train_test_split_manifest.tsv`

Current dataset results:
- 167 training records
- 42 test records
- 1 excluded duplicate
- 210 original records in total

All genetic groups remain intact across the train/test split.


## 4. Running the workflow

Run commands from the repository root.

List the workflow steps:

    python scripts/run_group_aware_preprocessing.py --list-steps

Check required input files:

    python scripts/run_group_aware_preprocessing.py --check

Execute the complete workflow:

    python scripts/run_group_aware_preprocessing.py

The runner executes the four steps in order and stops if a step
fails or an expected output file is not created.

## 5. Tests

Run the unit tests:

    python -m unittest discover -s tests -v

The 10 tests cover Mash thresholds, transitive grouping,
incomplete and duplicate comparisons, train/test group integrity,
class-specific group identifiers, and excluded duplicate handling.

All 10 tests passed during the current validation run.

## 6. Reproducibility notes

The workflow uses existing upstream inputs for chromosome ANI
clusters, phage vOTU assignments, and raw pairwise Mash results.
It does not regenerate these upstream analyses.

The workflow creates the annotated Mash results, plasmid groups,
unified group assignment manifest, and group-aware train/test
split manifest.

The original FASTA and metadata input files are not modified.
