"""Unit tests for the central data-collection workflow.

Run from the repository root with:
    python3 -m unittest discover -s tests -v

All tests use temporary directories and mocks. They do not download data,
contact external services, or modify project datasets.
"""
from __future__ import annotations

import contextlib
import csv
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPOSITORY_ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

import run_data_collection as workflow  # noqa: E402


class WorkflowTestCase(unittest.TestCase):
    def setUp(self) -> None:
        self.temp_dir = tempfile.TemporaryDirectory()
        self.root = Path(self.temp_dir.name)
        self.root_patch = patch.object(workflow, "ROOT", self.root)
        self.log_dir_patch = patch.object(workflow, "LOG_DIR", self.root / "logs" / "data_collection")
        self.status_file_patch = patch.object(
            workflow, "STATUS_FILE", self.root / "logs" / "data_collection" / "workflow_status.json"
        )
        self.root_patch.start()
        self.log_dir_patch.start()
        self.status_file_patch.start()

    def tearDown(self) -> None:
        self.status_file_patch.stop()
        self.log_dir_patch.stop()
        self.root_patch.stop()
        self.temp_dir.cleanup()

    def write_fasta(self, relative_path: str, records: int = 1) -> Path:
        path = self.root / relative_path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("".join(f">seq_{i}\nACGT\n" for i in range(records)), encoding="utf-8")
        return path

    def write_tsv(self, relative_path: str, rows: int = 1) -> Path:
        path = self.root / relative_path
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["id", "value"])
            writer.writerows((f"id_{i}", f"value_{i}") for i in range(rows))
        return path

    def make_script(self, relative_path: str = "scripts/dummy.py") -> Path:
        path = self.root / relative_path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("print('test')\n", encoding="utf-8")
        return path


class ParsingAndOutputTests(WorkflowTestCase):
    def test_accession_lines_ignores_comments_blanks_and_header(self) -> None:
        path = self.root / "accessions.txt"
        path.write_text(
            "# downloaded list\naccession\n\nGCA_000001.1\tcomment\nGCF_000002.1\n",
            encoding="utf-8",
        )
        self.assertEqual(
            workflow.accession_lines(path),
            ["GCA_000001.1", "GCF_000002.1"],
        )

    def test_missing_accession_file_returns_empty_list(self) -> None:
        self.assertEqual(workflow.accession_lines(self.root / "missing.txt"), [])

    def test_fasta_and_tsv_record_counts(self) -> None:
        fasta = self.write_fasta("data/test.fasta", records=3)
        tsv = self.write_tsv("data/test.tsv", rows=4)
        self.assertEqual(workflow.fasta_record_count(fasta), 3)
        self.assertEqual(workflow.tsv_record_count(tsv), 4)

    def test_missing_record_count_inputs_return_minus_one(self) -> None:
        missing = self.root / "missing.file"
        self.assertEqual(workflow.fasta_record_count(missing), -1)
        self.assertEqual(workflow.tsv_record_count(missing), -1)

    def test_phage_download_requires_manifest_and_70_fasta_files(self) -> None:
        manifest = self.root / "data/metadata/phages/phage_download_manifest.tsv"
        manifest.parent.mkdir(parents=True)
        manifest.write_text("Phage_ID\n", encoding="utf-8")
        fasta_dir = self.root / "data/raw/phages/fasta"
        fasta_dir.mkdir(parents=True)
        for index in range(69):
            (fasta_dir / f"phage_{index}.fasta").write_text(">id\nACGT\n", encoding="utf-8")
        self.assertFalse(workflow.phage_download_complete())
        (fasta_dir / "phage_69.fasta").write_text(">id\nACGT\n", encoding="utf-8")
        self.assertTrue(workflow.phage_download_complete())

    def test_phage_download_does_not_count_empty_fasta_files(self) -> None:
        manifest = self.root / "data/metadata/phages/phage_download_manifest.tsv"
        manifest.parent.mkdir(parents=True)
        manifest.write_text("Phage_ID\n", encoding="utf-8")
        fasta_dir = self.root / "data/raw/phages/fasta"
        fasta_dir.mkdir(parents=True)
        for index in range(70):
            (fasta_dir / f"phage_{index}.fasta").write_text("", encoding="utf-8")
        self.assertFalse(workflow.phage_download_complete())


class WorkflowDefinitionTests(WorkflowTestCase):
    def test_build_steps_contains_expected_order_and_species(self) -> None:
        steps = workflow.build_steps()
        ids = [step.step_id for step in steps]
        expected_start = [f"chromosome-download-{slug}" for slug in workflow.SPECIES]
        self.assertEqual(ids[:7], expected_start)
        self.assertEqual(ids[7:], [
            "chromosome-combine",
            "plasmid-download",
            "phage-filter",
            "phage-deduplicate",
            "phage-single-target",
            "phage-select",
            "phage-votu-join",
            "phage-manifest",
            "phage-download",
            "phage-combine",
            "combined-metadata",
        ])
        self.assertEqual(len(ids), 18)

    def test_chromosome_combine_uses_representative_tsv_inputs(self) -> None:
        step = next(
            step for step in workflow.build_steps()
            if step.step_id == "chromosome-combine"
        )
        expected = tuple(
            Path(f"results/metrics/{slug}_representative_10_provisional.tsv")
            for slug in workflow.SPECIES
        )
        self.assertEqual(step.inputs, expected)

    def test_phage_downloader_resolves_repository_root_copy(self) -> None:
        path = self.root / "download_phages.py"
        path.write_text("# dummy\n", encoding="utf-8")
        self.assertEqual(workflow.resolve_phage_downloader(), Path("download_phages.py"))

    def test_outputs_complete_requires_all_declared_outputs(self) -> None:
        first = self.root / "one.txt"
        second = self.root / "two.txt"
        first.write_text("ok", encoding="utf-8")
        step = workflow.Step(
            step_id="example",
            title="Example",
            script=Path("scripts/dummy.py"),
            args=(),
            inputs=(),
            outputs=(Path("one.txt"), Path("two.txt")),
        )
        self.assertFalse(workflow.outputs_complete(step))
        second.write_text("ok", encoding="utf-8")
        self.assertTrue(workflow.outputs_complete(step))


class DependencyAndPreflightTests(WorkflowTestCase):
    def test_chromosome_dependency_reports_missing_datasets_cli(self) -> None:
        with patch.object(workflow.shutil, "which", return_value=None):
            self.assertEqual(
                workflow.check_chromosome_downloader_dependencies(),
                ["NCBI Datasets command-line tool: datasets"],
            )

    def test_phage_dependencies_report_missing_packages_and_token(self) -> None:
        with patch.object(workflow, "module_available", return_value=False), patch.object(
            workflow.os, "environ", {}
        ):
            missing = workflow.check_phage_downloader_dependencies()
        self.assertIn("Python package: httpx2", missing)
        self.assertIn("Python package: mcp", missing)
        self.assertIn("environment variable: PHAGEAGENT_MCP_TOKEN", missing)

    def test_preflight_reports_missing_unproduced_input(self) -> None:
        script = self.make_script()
        step = workflow.Step(
            step_id="step-one",
            title="Test step",
            script=script.relative_to(self.root),
            args=(),
            inputs=(Path("missing.tsv"),),
            outputs=(Path("output.tsv"),),
        )
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            errors = workflow.preflight([step], 0, False, False, False)
        self.assertTrue(any("step-one: Missing input: missing.tsv" in error for error in errors))

    def test_preflight_explains_when_resume_point_is_too_late(self) -> None:
        script = self.make_script()
        producer = workflow.Step(
            step_id="produce-input",
            title="Producer",
            script=script.relative_to(self.root),
            args=(),
            inputs=(),
            outputs=(Path("generated.tsv"),),
        )
        consumer = workflow.Step(
            step_id="consume-input",
            title="Consumer",
            script=script.relative_to(self.root),
            args=(),
            inputs=(Path("generated.tsv"),),
            outputs=(Path("result.tsv"),),
        )
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            errors = workflow.preflight([producer, consumer], 1, False, False, False)
        self.assertTrue(any("Resume from --from-step produce-input" in error for error in errors))
        self.assertIn("consume-input: Missing input: generated.tsv", "\n".join(errors))

    def test_preflight_checks_datasets_when_network_downloads_are_enabled(self) -> None:
        script = self.make_script()
        step = workflow.Step(
            step_id="chromosome-download-test",
            title="Download test",
            script=script.relative_to(self.root),
            args=(),
            inputs=(),
            outputs=(Path("missing-summary.tsv"),),
            network=True,
        )
        with patch.object(
            workflow, "check_chromosome_downloader_dependencies", return_value=["datasets missing"]
        ), contextlib.redirect_stdout(io.StringIO()):
            errors = workflow.preflight([step], 0, True, False, False)
        self.assertTrue(any("dependency missing: datasets missing" in error for error in errors))

    def test_preflight_checks_dependencies_when_completed_download_is_forced(self) -> None:
        script = self.make_script()
        output_path = Path("existing-summary.tsv")
        (self.root / output_path).write_text("completed\n", encoding="utf-8")
        step = workflow.Step(
            step_id="chromosome-download-test",
            title="Download test",
            script=script.relative_to(self.root),
            args=(),
            inputs=(),
            outputs=(output_path,),
            network=True,
        )
        with patch.object(
            workflow, "check_chromosome_downloader_dependencies", return_value=["datasets missing"]
        ), contextlib.redirect_stdout(io.StringIO()):
            errors = workflow.preflight([step], 0, True, False, True)
        self.assertTrue(any("dependency missing: datasets missing" in error for error in errors))

    def test_preflight_does_not_check_dependencies_for_completed_skipped_download(self) -> None:
        script = self.make_script()
        output_path = Path("existing-summary.tsv")
        (self.root / output_path).write_text("completed\n", encoding="utf-8")
        step = workflow.Step(
            step_id="chromosome-download-test",
            title="Download test",
            script=script.relative_to(self.root),
            args=(),
            inputs=(),
            outputs=(output_path,),
            network=True,
        )
        with patch.object(
            workflow, "check_chromosome_downloader_dependencies"
        ) as dependency_check, contextlib.redirect_stdout(io.StringIO()):
            errors = workflow.preflight([step], 0, False, False, False)
        self.assertEqual(errors, [])
        dependency_check.assert_not_called()

    def test_write_status_creates_json_status_file(self) -> None:
        payload = {"status": "failed", "failed_step": "step-one"}
        workflow.write_status(payload)
        self.assertTrue(workflow.STATUS_FILE.is_file())
        self.assertEqual(json.loads(workflow.STATUS_FILE.read_text(encoding="utf-8")), payload)
        self.assertFalse(workflow.STATUS_FILE.with_suffix(".json.tmp").exists())


if __name__ == "__main__":
    unittest.main()
