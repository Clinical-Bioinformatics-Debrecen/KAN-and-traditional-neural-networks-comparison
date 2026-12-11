import sys
import unittest
from pathlib import Path

EVALUATION_DIR = (
    Path(__file__).resolve().parents[1] / "scripts" / "evaluation"
)
sys.path.insert(0, str(EVALUATION_DIR))

from plasmid_grouping import (
    build_connected_components,
    summarize_component,
)


class PlasmidGroupingTests(unittest.TestCase):

    def test_exact_threshold_values_are_included(self):
        hosts = {"A": "species_1", "B": "species_1"}
        pairs = [
            {"a": "A", "b": "B", "distance": 0.05, "pvalue": 0.01}
        ]

        components, lookup = build_connected_components(hosts, pairs)

        self.assertEqual(components, [["A", "B"]])
        self.assertEqual(summarize_component(["A", "B"], lookup), (0.05, True))

    def test_values_above_threshold_are_not_connected(self):
        hosts = {"A": "species_1", "B": "species_1"}
        pairs = [
            {"a": "A", "b": "B", "distance": 0.050001, "pvalue": 0.01}
        ]

        components, _ = build_connected_components(hosts, pairs)

        self.assertEqual(components, [["A"], ["B"]])

    def test_p_value_above_threshold_is_not_connected(self):
        hosts = {"A": "species_1", "B": "species_1"}
        pairs = [
            {"a": "A", "b": "B", "distance": 0.04, "pvalue": 0.010001}
        ]

        components, _ = build_connected_components(hosts, pairs)

        self.assertEqual(components, [["A"], ["B"]])

    def test_transitive_connection_keeps_all_members_together(self):
        hosts = {"A": "species_1", "B": "species_1", "C": "species_1"}
        pairs = [
            {"a": "A", "b": "B", "distance": 0.03, "pvalue": 0.001},
            {"a": "B", "b": "C", "distance": 0.04, "pvalue": 0.001},
            {"a": "A", "b": "C", "distance": 0.08, "pvalue": 0.02},
        ]

        components, lookup = build_connected_components(hosts, pairs)

        self.assertEqual(components, [["A", "B", "C"]])

        maximum_distance, all_pairs_pass = summarize_component(
            components[0], lookup
        )
        self.assertAlmostEqual(maximum_distance, 0.08)
        self.assertFalse(all_pairs_pass)

    def test_missing_pairwise_comparison_is_rejected(self):
        hosts = {"A": "species_1", "B": "species_1", "C": "species_1"}
        pairs = [
            {"a": "A", "b": "B", "distance": 0.03, "pvalue": 0.001}
        ]

        with self.assertRaisesRegex(ValueError, "Incomplete all-vs-all"):
            build_connected_components(hosts, pairs)

    def test_duplicate_pair_is_rejected(self):
        hosts = {"A": "species_1", "B": "species_1"}
        pairs = [
            {"a": "A", "b": "B", "distance": 0.03, "pvalue": 0.001},
            {"a": "B", "b": "A", "distance": 0.04, "pvalue": 0.002},
        ]

        with self.assertRaisesRegex(ValueError, "Duplicate Mash comparison"):
            build_connected_components(hosts, pairs)


if __name__ == "__main__":
    unittest.main()
