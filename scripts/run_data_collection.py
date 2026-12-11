#!/usr/bin/env python3
"""Run the chromosome, plasmid and phage data-collection workflow.

Run from the repository root:
    python3 scripts/run_data_collection.py --check
    python3 scripts/run_data_collection.py --dry-run
    python3 scripts/run_data_collection.py --include-downloads

Completed steps are skipped when their expected outputs are present. Network
steps require the explicit --include-downloads flag if they need to run.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Callable

ROOT = Path(__file__).resolve().parents[1]
LOG_DIR = ROOT / "logs" / "data_collection"
STATUS_FILE = LOG_DIR / "workflow_status.json"

SPECIES = (
    "abaumannii",
    "ecloacae",
    "ecoli",
    "efaecium",
    "kpneumoniae",
    "paeruginosa",
    "saureus",
)
ACCESSION_FILES = {
    "abaumannii": Path("data/metadata/abaumannii_accessions.txt"),
    "ecloacae": Path("data/metadata/ecloacae_accessions.txt"),
    "ecoli": Path("data/metadata/ecoli_accessions_100.txt"),
    "efaecium": Path("data/metadata/efaecium_accessions.txt"),
    "kpneumoniae": Path("data/metadata/kpneumoniae_accessions.txt"),
    "paeruginosa": Path("data/metadata/paeruginosa_accessions.txt"),
    "saureus": Path("data/metadata/saureus_accessions.txt"),
}


def p(value: str) -> Path:
    return Path(value)


@dataclass
class Step:
    step_id: str
    title: str
    script: Path | None
    args: tuple[str, ...]
    inputs: tuple[Path, ...]
    outputs: tuple[Path, ...]
    network: bool = False
    custom_complete: Callable[[], bool] | None = None

    def command(self) -> list[str]:
        if self.script is None:
            return []
        return [sys.executable, str(self.script), *self.args]


def resolve_phage_downloader() -> Path:
    candidates = [
        ROOT / "scripts/download/download_phages.py",
        ROOT / "download_phages.py",
    ]
    for candidate in candidates:
        if candidate.is_file():
            return candidate.relative_to(ROOT)
    return candidates[0].relative_to(ROOT)


def accession_lines(path: Path) -> list[str]:
    """Read a simple accession-per-line list, ignoring blanks/comments/header."""
    if not path.is_file():
        return []
    values: list[str] = []
    for raw in path.read_text(encoding="utf-8-sig").splitlines():
        value = raw.strip()
        if not value or value.startswith("#"):
            continue
        value = value.split("\t", 1)[0].strip()
        if value.lower() in {"accession", "assembly_accession", "accessions"}:
            continue
        values.append(value)
    return values


def fasta_record_count(path: Path) -> int:
    if not path.is_file():
        return -1
    with path.open(encoding="utf-8") as handle:
        return sum(1 for line in handle if line.startswith(">"))


def tsv_record_count(path: Path) -> int:
    if not path.is_file():
        return -1
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return sum(1 for _ in csv.DictReader(handle, delimiter="\t"))


def chromosome_download_complete(slug: str) -> bool:
    # If the final combined chromosome dataset is valid, there is no reason to
    # repeat an upstream download merely because raw intermediates are absent.
    combined_fasta = ROOT / "data/processed/chromosomes/chromosomes_70.fasta"
    combined_manifest = ROOT / "data/metadata/chromosomes/chromosomes_70_manifest.tsv"
    if fasta_record_count(combined_fasta) == 70 and tsv_record_count(combined_manifest) == 70:
        return True

    accession_file = ROOT / ACCESSION_FILES[slug]
    summary = ROOT / f"data/metadata/{slug}_chromosome_extraction_summary.tsv"
    output_dir = ROOT / f"data/processed/chromosomes/{slug}"
    accessions = accession_lines(accession_file)
    if not summary.is_file() or not output_dir.is_dir() or not accessions:
        return False
    expected = [output_dir / f"{acc}_chromosomes.fna" for acc in accessions]
    # The extraction directory is considered complete only when every listed
    # assembly has its expected chromosome FASTA.
    return all(path.is_file() and path.stat().st_size > 0 for path in expected)


def phage_download_complete() -> bool:
    manifest = ROOT / "data/metadata/phages/phage_download_manifest.tsv"
    fasta_dir = ROOT / "data/raw/phages/fasta"

    if (
        not manifest.is_file()
        or manifest.stat().st_size == 0
        or not fasta_dir.is_dir()
    ):
        return False

    valid_fastas = [
        path
        for path in fasta_dir.glob("*.fasta")
        if path.is_file() and path.stat().st_size > 0
    ]

    return len(valid_fastas) >= 70

def build_steps() -> list[Step]:
    steps: list[Step] = []
    chromosome_script = p("scripts/download/download_and_extract_chromosomes.py")
    for slug in SPECIES:
        accession_file = ACCESSION_FILES[slug]
        summary = p(f"data/metadata/{slug}_chromosome_extraction_summary.tsv")
        steps.append(Step(
            step_id=f"chromosome-download-{slug}",
            title=f"Chromosome assemblies download and extraction: {slug}",
            script=chromosome_script,
            args=("--accessions", str(accession_file), "--species", slug),
            inputs=(accession_file,),
            outputs=(summary,),
            network=True,
            custom_complete=lambda slug=slug: chromosome_download_complete(slug),
        ))

    steps.append(Step(
        step_id="chromosome-combine",
        title="Combine the 70 selected chromosome sequences",
        script=p("scripts/download/combine_selected_chromosomes.py"),
        args=(),
        inputs=tuple(p(f"results/metrics/{slug}_representative_10_provisional.tsv") for slug in SPECIES),
        outputs=(
            p("data/processed/chromosomes/chromosomes_70.fasta"),
            p("data/metadata/chromosomes/chromosomes_70_manifest.tsv"),
        ),
    ))

    steps.append(Step(
        step_id="plasmid-download",
        title="Download and validate 70 plasmid sequences",
        script=p("scripts/download/download_plasmid_fastas.py"),
        args=(),
        inputs=(p("data/metadata/plasmids/plasmid_representatives_10_provisional.tsv"),),
        outputs=(
            p("data/processed/plasmids/plasmids_70.fasta"),
            p("data/metadata/plasmids/plasmid_fasta_download_manifest.tsv"),
        ),
        network=True,
    ))

    phage_meta = p("data/raw/phages/all_phage_meta_data_v2.tsv")
    phage_dir = p("data/metadata/phages")
    steps.extend([
        Step(
            step_id="phage-filter",
            title="Filter PhageScope metadata for the seven host species",
            script=p("scripts/preprocessing/filter_phage_metadata.py"),
            args=(), inputs=(phage_meta,),
            outputs=(phage_dir / "phage_candidates_7species.tsv", phage_dir / "phage_filter_report.txt"),
        ),
        Step(
            step_id="phage-deduplicate",
            title="Deduplicate phage candidates and preserve conflicts",
            script=p("scripts/preprocessing/deduplicate_phage_candidates.py"),
            args=(), inputs=(phage_dir / "phage_candidates_7species.tsv",),
            outputs=(phage_dir / "phage_candidates_deduplicated_7species.tsv", phage_dir / "phage_cross_target_host_review.tsv"),
        ),
        Step(
            step_id="phage-single-target",
            title="Set aside multi-host phages and prepare single-target candidates",
            script=p("scripts/preprocessing/prepare_single_target_phage_candidates.py"),
            args=(),
            inputs=(phage_dir / "phage_candidates_deduplicated_7species.tsv", phage_dir / "phage_cross_target_host_review.tsv"),
            outputs=(phage_dir / "phage_candidates_single_target_7species.tsv", phage_dir / "phage_candidates_multi_target_excluded.tsv"),
        ),
        Step(
            step_id="phage-select",
            title="Select ten phage representatives per host species",
            script=p("scripts/preprocessing/select_representative_phages.py"),
            args=(), inputs=(phage_dir / "phage_candidates_single_target_7species.tsv",),
            outputs=(phage_dir / "phage_representatives_10_provisional.tsv", phage_dir / "phage_representative_selection_report.txt"),
        ),
        Step(
            step_id="phage-votu-join",
            title="Join selected phages to the PhageScope vOTU membership table",
            script=p("scripts/preprocessing/join_phages_with_votu.py"),
            args=(),
            inputs=(phage_dir / "phage_representatives_10_provisional.tsv", p("data/raw/phages/phagescope_votu_members.tsv.gz")),
            outputs=(phage_dir / "phage_representatives_votu_mapping.tsv", phage_dir / "phage_votu_join_report.txt"),
        ),
        Step(
            step_id="phage-manifest",
            title="Create/check the reproducible 70-record phage download manifest",
            script=p("scripts/preprocessing/prepare_phage_download_manifest.py"),
            args=(), inputs=(phage_dir / "phage_representatives_votu_mapping.tsv",),
            outputs=(phage_dir / "phage_download_manifest.tsv",),
        ),
        Step(
            step_id="phage-download",
            title="Download the 70 selected individual phage FASTA files",
            script=resolve_phage_downloader(),
            args=(), inputs=(phage_dir / "phage_download_manifest.tsv",),
            outputs=(phage_dir / "phage_download_manifest.tsv",),
            network=True,
            custom_complete=phage_download_complete,
        ),
        Step(
            step_id="phage-combine",
            title="Validate individual phage FASTAs and create/check phages_70.fasta",
            script=p("scripts/download/combine_selected_phages.py"),
            args=(),
            inputs=(phage_dir / "phage_download_manifest.tsv",),
            outputs=(p("data/processed/phages/phages_70.fasta"),),
        ),
        Step(
            step_id="combined-metadata",
            title="Build and validate the combined 210-sequence metadata manifest",
            script=p("scripts/download/prepare_combined_metadata.py"),
            args=(),
            inputs=(
                p("data/metadata/chromosomes/chromosomes_70_manifest.tsv"),
                p("data/metadata/plasmids/plasmid_fasta_download_manifest.tsv"),
                phage_dir / "phage_download_manifest.tsv",
                phage_dir / "phage_representatives_votu_mapping.tsv",
                p("data/processed/chromosomes/chromosomes_70.fasta"),
                p("data/processed/plasmids/plasmids_70.fasta"),
                p("data/processed/phages/phages_70.fasta"),
            ),
            outputs=(p("data/metadata/combined_sequence_manifest.tsv"),),
        ),
    ])
    return steps


def outputs_complete(step: Step) -> bool:
    if step.custom_complete is not None:
        return step.custom_complete()
    if step.step_id == "chromosome-combine":
        return (
            fasta_record_count(ROOT / "data/processed/chromosomes/chromosomes_70.fasta") == 70
            and tsv_record_count(ROOT / "data/metadata/chromosomes/chromosomes_70_manifest.tsv") == 70
        )
    if step.step_id == "plasmid-download":
        return (
            fasta_record_count(ROOT / "data/processed/plasmids/plasmids_70.fasta") == 70
            and tsv_record_count(ROOT / "data/metadata/plasmids/plasmid_fasta_download_manifest.tsv") == 70
        )
    if step.step_id == "phage-manifest":
        return tsv_record_count(ROOT / "data/metadata/phages/phage_download_manifest.tsv") == 70
    if step.step_id == "phage-combine":
        return fasta_record_count(ROOT / "data/processed/phages/phages_70.fasta") == 70
    if step.step_id == "combined-metadata":
        return tsv_record_count(ROOT / "data/metadata/combined_sequence_manifest.tsv") == 210
    return bool(step.outputs) and all((ROOT / path).is_file() and (ROOT / path).stat().st_size > 0 for path in step.outputs)


def module_available(name: str) -> bool:
    try:
        return importlib.util.find_spec(name) is not None
    except (ImportError, ValueError):
        return False


def check_chromosome_downloader_dependencies() -> list[str]:
    """Check the external NCBI Datasets CLI used by chromosome downloads."""
    missing = []
    if shutil.which("datasets") is None:
        missing.append("NCBI Datasets command-line tool: datasets")
    return missing


def check_phage_downloader_dependencies() -> list[str]:
    missing = []
    if not module_available("httpx2"):
        missing.append("Python package: httpx2")
    if not module_available("mcp"):
        missing.append("Python package: mcp")
    if not os.environ.get("PHAGEAGENT_MCP_TOKEN"):
        missing.append("environment variable: PHAGEAGENT_MCP_TOKEN")
    return missing


def producer_map(steps: list[Step]) -> dict[Path, str]:
    result: dict[Path, str] = {}
    for step in steps:
        for output in step.outputs:
            result.setdefault(output, step.step_id)
    return result


def preflight(
    steps: list[Step],
    start_index: int,
    include_downloads: bool,
    retry_first: bool,
    force: bool,
) -> list[str]:
    errors: list[str] = []
    producers = producer_map(steps)
    validate_existing_steps = {"phage-manifest", "phage-combine"}
    print("DATA-COLLECTION WORKFLOW PREFLIGHT")
    print("=" * 72)
    for index, step in enumerate(steps):
        if index < start_index:
            print(f"[BEFORE START] {step.step_id}")
            continue
        script_ok = step.script is None or (ROOT / step.script).is_file()
        complete = outputs_complete(step)
        retry_this = retry_first and index == start_index
        will_rerun = force or retry_this
        validate_existing = complete and step.step_id in validate_existing_steps and not will_rerun
        if validate_existing:
            state = "COMPLETE (will validate)"
        elif complete and will_rerun:
            state = "COMPLETE (will rerun)"
        elif complete:
            state = "COMPLETE (will skip)"
        else:
            state = "PENDING"
        print(f"\n{step.step_id}: {state}")
        if complete and not validate_existing and not will_rerun:
            continue
        if not script_ok:
            msg = f"Missing script: {step.script}"
            print(f"  ERROR: {msg}")
            errors.append(f"{step.step_id}: {msg}")
        for input_path in step.inputs:
            full_path = ROOT / input_path
            if full_path.is_file():
                continue
            producer = producers.get(input_path)
            producer_index = next(
                (i for i, candidate in enumerate(steps) if candidate.step_id == producer),
                None,
            ) if producer else None
            if producer_index is not None and start_index <= producer_index < index:
                print(f"  WAITING: {input_path} (created by earlier step: {producer})")
            elif producer_index is not None and producer_index < start_index:
                msg = (
                    f"Missing input: {input_path}; it is produced by {producer}, "
                    f"which is before the selected resume point. Resume from --from-step {producer}."
                )
                print(f"  ERROR: {msg}")
                errors.append(f"{step.step_id}: {msg}")
            else:
                msg = f"Missing input: {input_path}"
                print(f"  ERROR: {msg}")
                errors.append(f"{step.step_id}: {msg}")
        if not complete and step.network and not include_downloads:
            print("  NOTE: network step will not run without --include-downloads")
        if (not complete or will_rerun) and step.step_id.startswith("chromosome-download-"):
            missing = check_chromosome_downloader_dependencies()
            for item in missing:
                print(f"  DEPENDENCY: {item}")
            if missing and include_downloads:
                errors.extend(f"{step.step_id}: dependency missing: {item}" for item in missing)
        if (not complete or will_rerun) and step.step_id == "phage-download":
            missing = check_phage_downloader_dependencies()
            for item in missing:
                print(f"  DEPENDENCY: {item}")
            if missing and include_downloads:
                errors.extend(f"{step.step_id}: dependency missing: {item}" for item in missing)
    print("\n" + "=" * 72)
    if errors:
        print(f"Preflight found {len(errors)} blocking issue(s).")
    else:
        print("Preflight passed: no blocking file or script issues found.")
    return errors


def write_status(data: dict) -> None:
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    temp = STATUS_FILE.with_suffix(".json.tmp")
    temp.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    temp.replace(STATUS_FILE)


def run_command(step: Step, log_handle) -> int:
    command = step.command()
    print("\nCOMMAND:", " ".join(command), flush=True)
    log_handle.write("\n$ " + " ".join(command) + "\n")
    log_handle.flush()
    process = subprocess.Popen(
        command,
        cwd=ROOT,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
        bufsize=1,
    )
    assert process.stdout is not None
    for line in process.stdout:
        print(line, end="", flush=True)
        log_handle.write(line)
        log_handle.flush()
    return process.wait()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Orchestrate the genome/plasmid/phage data-collection workflow.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="Run preflight checks only; do not modify files.")
    mode.add_argument("--dry-run", action="store_true", help="Show which steps would run; do not modify files.")
    parser.add_argument("--list-steps", action="store_true", help="List available workflow step IDs.")
    parser.add_argument("--from-step", help="Resume from this step ID; earlier steps are not run.")
    parser.add_argument("--include-downloads", action="store_true", help="Allow missing network download steps to run.")
    parser.add_argument("--force", action="store_true", help="Re-run steps from --from-step onward, even if outputs exist.")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    steps = build_steps()
    if args.list_steps:
        for step in steps:
            print(f"{step.step_id:28} {step.title}")
        return 0

    step_ids = [step.step_id for step in steps]
    if args.from_step:
        if args.from_step not in step_ids:
            print("ERROR: Unknown --from-step value. Use --list-steps.", file=sys.stderr)
            return 2
        start_index = step_ids.index(args.from_step)
    else:
        start_index = 0

    # Refuse to re-run network stages accidentally when forcing outputs.
    if args.force and not args.include_downloads:
        print("ERROR: --force also needs --include-downloads to protect against accidental re-downloads.", file=sys.stderr)
        return 2
    if args.force:
        for step in steps[start_index:]:
            if step.step_id == "phage-combine":
                step.args = ("--overwrite",)

    retry_first = bool(args.from_step)
    issues = preflight(steps, start_index, args.include_downloads, retry_first, args.force)
    if args.check:
        return 1 if issues else 0
    if args.dry_run:
        for index, step in enumerate(steps[start_index:], start_index):
            retry_this = retry_first and index == start_index
            if outputs_complete(step) and not args.force and step.step_id in {"phage-manifest", "phage-combine"}:
                print(f"CHECK {step.step_id}: {sys.executable} {step.script} --check")
            elif outputs_complete(step) and not args.force and not retry_this:
                print(f"SKIP  {step.step_id} (outputs already exist)")
            elif step.network and not args.include_downloads:
                print(f"BLOCK {step.step_id} (requires --include-downloads)")
            else:
                print(f"RUN   {step.step_id}: {' '.join(step.command())}")
        return 1 if issues else 0

    # Validate that any missing prerequisites are not already known blockers.
    if issues:
        first_error = issues[0]
        failed_step = first_error.split(":", 1)[0]
        started_at = datetime.now().astimezone().isoformat(timespec="seconds")
        preflight_status = {
            "started_at": started_at,
            "project_root": str(ROOT),
            "python": sys.executable,
            "from_step": args.from_step or steps[0].step_id,
            "status": "preflight_failed",
            "failed_step": failed_step,
            "preflight_errors": issues,
            "steps": [
                {"step": issue.split(":", 1)[0], "status": "preflight_failed", "message": issue.split(":", 1)[1].strip()}
                for issue in issues
            ],
        }
        write_status(preflight_status)
        print(
            "Workflow not started because preflight failed. "
            "The failed step and issues were saved to logs/data_collection/workflow_status.json. "
            "Fix the issues above and resume with --from-step.",
            file=sys.stderr,
        )
        return 1

    LOG_DIR.mkdir(parents=True, exist_ok=True)
    timestamp = datetime.now().astimezone().isoformat(timespec="seconds")
    log_path = LOG_DIR / f"workflow_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"
    status = {
        "started_at": timestamp,
        "project_root": str(ROOT),
        "python": sys.executable,
        "from_step": args.from_step or steps[0].step_id,
        "steps": [],
        "status": "running",
    }

    with log_path.open("w", encoding="utf-8") as log_handle:
        log_handle.write(f"Started: {timestamp}\nRoot: {ROOT}\n\n")
        for step_index, step in enumerate(steps[start_index:], start_index):
            retry_this = retry_first and step_index == start_index
            validate_existing = step.step_id in {"phage-manifest", "phage-combine"} and outputs_complete(step) and not args.force
            if outputs_complete(step) and not args.force and not validate_existing and not retry_this:
                print(f"\n[SKIP] {step.step_id}: outputs already exist and are non-empty.")
                status["steps"].append({"step": step.step_id, "status": "skipped", "reason": "outputs_exist"})
                write_status(status)
                continue
            if validate_existing:
                step.args = ("--check",)
            if step.network and not args.include_downloads:
                message = "Network step is pending; rerun with --include-downloads after reviewing the plan."
                print(f"\n[BLOCKED] {step.step_id}: {message}", file=sys.stderr)
                status["steps"].append({"step": step.step_id, "status": "blocked", "message": message})
                status["status"] = "blocked"
                write_status(status)
                return 1
            missing_inputs = [str(x) for x in step.inputs if not (ROOT / x).is_file()]
            if missing_inputs:
                message = "Missing input(s): " + ", ".join(missing_inputs)
                print(f"\n[FAILED] {step.step_id}: {message}", file=sys.stderr)
                status["steps"].append({"step": step.step_id, "status": "failed", "message": message})
                status["status"] = "failed"
                status["failed_step"] = step.step_id
                write_status(status)
                return 1
            if step.step_id == "phage-download":
                missing = check_phage_downloader_dependencies()
                if missing:
                    message = "Missing phage downloader requirements: " + ", ".join(missing)
                    print(f"\n[FAILED] {step.step_id}: {message}", file=sys.stderr)
                    status["steps"].append({"step": step.step_id, "status": "failed", "message": message})
                    status["status"] = "failed"
                    status["failed_step"] = step.step_id
                    write_status(status)
                    return 1
            print(f"\n{'=' * 72}\n[START] {step.step_id}: {step.title}\n{'=' * 72}", flush=True)
            try:
                return_code = run_command(step, log_handle)
            except OSError as error:
                message = f"Could not start command: {error}"
                print(f"\n[FAILED] {step.step_id}: {message}", file=sys.stderr)
                log_handle.write(f"\n[LAUNCH ERROR] {message}\n")
                status["steps"].append({"step": step.step_id, "status": "failed", "message": message})
                status["status"] = "failed"
                status["failed_step"] = step.step_id
                status["log_file"] = str(log_path.relative_to(ROOT))
                write_status(status)
                return 1
            if return_code != 0:
                message = f"Command exited with return code {return_code}."
                print(f"\n[FAILED] {step.step_id}: {message}", file=sys.stderr)
                status["steps"].append({"step": step.step_id, "status": "failed", "return_code": return_code})
                status["status"] = "failed"
                status["failed_step"] = step.step_id
                status["log_file"] = str(log_path.relative_to(ROOT))
                write_status(status)
                return return_code or 1
            if not outputs_complete(step):
                message = "The command returned success, but one or more expected outputs are missing or empty."
                print(f"\n[FAILED] {step.step_id}: {message}", file=sys.stderr)
                status["steps"].append({"step": step.step_id, "status": "failed", "message": message})
                status["status"] = "failed"
                status["failed_step"] = step.step_id
                status["log_file"] = str(log_path.relative_to(ROOT))
                write_status(status)
                return 1
            status["steps"].append({"step": step.step_id, "status": "completed"})
            write_status(status)
            print(f"[OK] {step.step_id}")

    status["status"] = "completed"
    status["finished_at"] = datetime.now().astimezone().isoformat(timespec="seconds")
    status["log_file"] = str(log_path.relative_to(ROOT))
    write_status(status)
    print("\nWORKFLOW COMPLETED")
    print(f"Log: {log_path.relative_to(ROOT)}")
    print(f"Status: {STATUS_FILE.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
