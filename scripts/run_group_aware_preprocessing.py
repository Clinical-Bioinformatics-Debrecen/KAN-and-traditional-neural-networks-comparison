#!/usr/bin/env python3
"""Run the reproducible group-aware preprocessing workflow."""

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

SPECIES = (
    "abaumannii", "ecloacae", "ecoli", "efaecium",
    "kpneumoniae", "paeruginosa", "saureus",
)

REQUIRED_INPUTS = [
    ("results/metrics/plasmids/plasmid_mash_pairs.tsv", "Raw Mash pairwise results"),
    ("data/metadata/plasmids/plasmid_fasta_download_manifest.tsv", "Plasmid metadata"),
    ("data/metadata/combined_sequence_manifest.tsv", "Combined sequence manifest"),
    ("data/metadata/phages/phage_representatives_votu_mapping.tsv", "Phage vOTU mapping"),
] + [
    (f"results/metrics/{species}_representative_10_provisional.tsv",
     f"Chromosome representatives: {species}")
    for species in SPECIES
]

STEPS = [
    (
        "Mash pair annotation",
        "scripts/evaluation/analyze_plasmid_mash.py",
        "results/metrics/plasmids/plasmid_mash_pairs_annotated.tsv",
    ),
    (
        "Plasmid connected-component grouping",
        "scripts/evaluation/create_plasmid_groups.py",
        "results/metrics/plasmids/plasmid_mash_groups_005.tsv",
    ),
    (
        "Unified genetic group manifest",
        "scripts/evaluation/build_group_assignment_manifest.py",
        "data/metadata/sequence_group_assignments.tsv",
    ),
    (
        "Group-aware train/test split",
        "scripts/evaluation/create_group_aware_train_test_split.py",
        "data/metadata/train_test_split_manifest.tsv",
    ),
]


def check_prerequisites(root=ROOT):
    """Return all required input files that are missing."""
    return [
        (relative, description)
        for relative, description in REQUIRED_INPUTS
        if not (root / relative).is_file()
    ]


def run_workflow(root=ROOT):
    """Check inputs and execute all workflow steps in order."""
    missing = check_prerequisites(root)

    if missing:
        print("Hiányzó előfeltételek:", file=sys.stderr)
        for relative, description in missing:
            print(f"  {relative} — {description}", file=sys.stderr)
        return 1

    print("Minden előfeltétel rendelkezésre áll.")

    for index, (label, script, output) in enumerate(STEPS, start=1):
        script_path = root / script
        print(f"\n[{index}/{len(STEPS)}] {label}", flush=True)

        subprocess.run(
            [sys.executable, str(script_path)],
            cwd=root,
            check=True,
        )

        if not (root / output).is_file():
            raise RuntimeError(f"A várt kimenet nem jött létre: {output}")

        print(f"Kimenet ellenőrizve: {output}")

    print("\nA teljes csoporttudatos preprocessing workflow sikeres.")
    return 0


def main():
    parser = argparse.ArgumentParser(
        description="Mash-based genetic grouping and group-aware train/test workflow."
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Check required inputs without running any processing step.",
    )
    parser.add_argument(
        "--list-steps",
        action="store_true",
        help="List workflow steps and required external inputs.",
    )
    args = parser.parse_args()

    if args.list_steps:
        print("Required inputs:")
        for relative, description in REQUIRED_INPUTS:
            print(f"  {relative} — {description}")
        print("\nExecution order:")
        for index, (label, script, output) in enumerate(STEPS, start=1):
            print(f"  {index}. {label}: {script} -> {output}")
        return 0

    if args.check:
        missing = check_prerequisites()
        if missing:
            print("Missing prerequisites:")
            for relative, description in missing:
                print(f"  MISSING: {relative} — {description}")
            return 1

        print("All required input files are present.")
        return 0

    return run_workflow()


if __name__ == "__main__":
    try:
        sys.exit(main())
    except subprocess.CalledProcessError as error:
        print(
            f"Workflow step failed with exit code {error.returncode}.",
            file=sys.stderr,
        )
        sys.exit(error.returncode)
    except Exception as error:
        print(f"Workflow error: {error}", file=sys.stderr)
        sys.exit(1)
