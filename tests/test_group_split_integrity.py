import sys
import unittest
from pathlib import Path

EVALUATION_DIR = (
    Path(__file__).resolve().parents[1] / "scripts" / "evaluation"
)
sys.path.insert(0, str(EVALUATION_DIR))

from create_group_aware_train_test_split import validate_group_split_integrity


class GroupSplitIntegrityTests(unittest.TestCase):

    def test_same_group_cannot_be_in_train_and_test(self):
        rows = [
            {"class": "plasmid", "group_id": "P1", "split": "train"},
            {"class": "plasmid", "group_id": "P1", "split": "test"},
        ]

        with self.assertRaisesRegex(ValueError, "Genetikai csoportok megosztása"):
            validate_group_split_integrity(rows)

    def test_complete_groups_in_separate_splits_are_valid(self):
        rows = [
            {"class": "plasmid", "group_id": "P1", "split": "train"},
            {"class": "plasmid", "group_id": "P1", "split": "train"},
            {"class": "plasmid", "group_id": "P2", "split": "test"},
            {"class": "plasmid", "group_id": "P2", "split": "test"},
        ]

        self.assertTrue(validate_group_split_integrity(rows))

    def test_group_ids_are_scoped_by_class(self):
        rows = [
            {"class": "chromosome", "group_id": "G1", "split": "train"},
            {"class": "plasmid", "group_id": "G1", "split": "test"},
        ]

        self.assertTrue(validate_group_split_integrity(rows))

    def test_excluded_duplicate_does_not_trigger_split_error(self):
        rows = [
            {"class": "plasmid", "group_id": "P1", "split": "train"},
            {
                "class": "plasmid",
                "group_id": "P1",
                "split": "excluded_duplicate",
            },
        ]

        self.assertTrue(validate_group_split_integrity(rows))


if __name__ == "__main__":
    unittest.main()
