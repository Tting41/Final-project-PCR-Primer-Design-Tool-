"""Known-answer and end-to-end tests using synthetic sequences."""

import json
import unittest
from dataclasses import replace

from dna_utils import (
    complementarity_metrics, gc_percent, normalize_dna,
    parse_dna_text, reverse_complement, wallace_tm,
)
from models import DesignConfig
from primer_design import design_primers, penalty_breakdown


class TestDNAUtilities(unittest.TestCase):
    """Validate sequence utilities with manually checkable answers."""

    def test_normalization(self):
        self.assertEqual(normalize_dna(" ac\ngt\t"), "ACGT")

    def test_empty_sequence(self):
        with self.assertRaises(ValueError):
            normalize_dna(" \n ")

    def test_ambiguous_base_is_not_deleted(self):
        with self.assertRaisesRegex(ValueError, "position 3"):
            normalize_dna("ACNT")

    def test_single_fasta(self):
        name, sequence = parse_dna_text(">example\nacg\ntta\n")
        self.assertEqual(name, "example")
        self.assertEqual(sequence, "ACGTTA")

    def test_plain_sequence(self):
        self.assertEqual(parse_dna_text("ACGT"), ("input_sequence", "ACGT"))

    def test_multiple_fasta_records_rejected(self):
        with self.assertRaises(ValueError):
            parse_dna_text(">first\nACGT\n>second\nACGT")

    def test_header_without_sequence_rejected(self):
        with self.assertRaises(ValueError):
            parse_dna_text(">example\n")

    def test_reverse_complement_known_answer(self):
        self.assertEqual(reverse_complement("ATGCC"), "GGCAT")

    def test_reverse_complement_round_trip(self):
        sequence = "ATGCCGTAT"
        self.assertEqual(reverse_complement(reverse_complement(sequence)), sequence)

    def test_gc_known_values(self):
        self.assertEqual(gc_percent("AATT"), 0.0)
        self.assertEqual(gc_percent("GGCC"), 100.0)
        self.assertEqual(gc_percent("AAGC"), 50.0)

    def test_wallace_arithmetic(self):
        self.assertEqual(wallace_tm("AT" * 5 + "GC" * 5), 60.0)

    def test_full_complementarity(self):
        result = complementarity_metrics("AAAA", "TTTT")
        self.assertEqual(result["longest_run"], 4)
        self.assertEqual(result["longest_3prime_run"], 4)

    def test_no_complementarity(self):
        result = complementarity_metrics("AAAA", "AAAA")
        self.assertEqual(result["longest_run"], 0)
        self.assertEqual(result["longest_3prime_run"], 0)

    def test_internal_run_is_not_terminal(self):
        result = complementarity_metrics("ACCCCT", "TGGGGC")
        self.assertEqual(result["longest_run"], 4)
        self.assertEqual(result["longest_3prime_run"], 0)


class TestConfigurationAndScoring(unittest.TestCase):
    """Test parameter validation and explicit numerical penalties."""

    def test_default_configuration(self):
        self.assertEqual(DesignConfig().optimal_length, 20)

    def test_length_outside_teaching_range(self):
        with self.assertRaises(ValueError):
            DesignConfig(max_length=25)

    def test_invalid_gc_range(self):
        with self.assertRaises(ValueError):
            DesignConfig(min_gc=70, max_gc=30)

    def test_nonfinite_value_rejected(self):
        with self.assertRaises(ValueError):
            DesignConfig(max_tm=float("nan"))

    def test_negative_weight_rejected(self):
        with self.assertRaises(ValueError):
            DesignConfig(tm_weight=-1.0)

    def test_known_penalty(self):
        result = penalty_breakdown(18, 56.0, DesignConfig())
        self.assertEqual(result["length_penalty"], 2.0)
        self.assertEqual(result["tm_penalty"], 4.0)
        self.assertEqual(result["total"], 6.0)


class TestFullDesign(unittest.TestCase):
    """Verify complete design behavior and coordinate invariants."""

    def setUp(self):
        self.left = "ACGT" * 15
        self.target = "A" * 60
        self.right = "AGCT" * 15
        self.sequence = self.left + self.target + self.right
        self.config = DesignConfig()

    def run_design(self, config=None):
        return design_primers(self.sequence, 61, 120, config or self.config)

    def test_known_top_pair(self):
        pair = self.run_design()["pairs"][0]
        self.assertEqual(pair["total_penalty"], 0.0)
        self.assertEqual(pair["forward"]["sequence_5to3"], "ACGT" * 5)
        self.assertEqual(pair["reverse"]["sequence_5to3"], "AGCT" * 5)
        self.assertEqual(pair["forward"]["start_1based"], 1)
        self.assertEqual(pair["forward"]["end_1based_inclusive"], 20)
        self.assertEqual(pair["reverse"]["start_1based"], 121)
        self.assertEqual(pair["reverse"]["end_1based_inclusive"], 140)
        self.assertEqual(pair["product_length_bp"], 140)

    def test_reverse_orientation_and_target_coverage(self):
        for pair in self.run_design()["pairs"]:
            forward = pair["forward"]
            reverse = pair["reverse"]
            forward_segment = self.sequence[
                forward["start_1based"] - 1:
                forward["end_1based_inclusive"]
            ]
            reverse_segment = self.sequence[
                reverse["start_1based"] - 1:
                reverse["end_1based_inclusive"]
            ]
            self.assertEqual(forward["sequence_5to3"], forward_segment)
            self.assertEqual(reverse["sequence_5to3"], reverse_complement(reverse_segment))
            self.assertLess(forward["end_1based_inclusive"], 61)
            self.assertGreater(reverse["start_1based"], 120)

    def test_product_and_tm_constraints(self):
        config = replace(
            self.config, min_product=110, max_product=130,
            max_tm_difference=0.0,
        )
        result = self.run_design(config)
        self.assertTrue(result["pairs"])
        for pair in result["pairs"]:
            self.assertGreaterEqual(pair["product_length_bp"], 110)
            self.assertLessEqual(pair["product_length_bp"], 130)
            self.assertEqual(pair["tm_difference_c"], 0.0)

    def test_penalty_order_and_total(self):
        pairs = self.run_design()["pairs"]
        penalties = [pair["total_penalty"] for pair in pairs]
        self.assertEqual(penalties, sorted(penalties))
        for pair in pairs:
            expected = (
                pair["forward"]["penalty"]["total"]
                + pair["reverse"]["penalty"]["total"]
            )
            self.assertEqual(pair["total_penalty"], expected)

    def test_empty_left_flank(self):
        result = design_primers(self.sequence, 1, 60)
        self.assertEqual(result["pairs"], [])
        self.assertTrue(any("Left flank" in item for item in result["messages"]))

    def test_impossible_product_does_not_relax_constraints(self):
        config = replace(self.config, min_product=500, max_product=600)
        result = self.run_design(config)
        self.assertEqual(result["pairs"], [])
        self.assertGreater(result["counts"]["pairs"]["product_rejected"], 0)

    def test_invalid_target(self):
        for start, end in ((0, 60), (80, 40), (1, 181)):
            with self.subTest(start=start, end=end):
                with self.assertRaises(ValueError):
                    design_primers(self.sequence, start, end)

    def test_returned_limit_and_reproducibility(self):
        config = replace(self.config, top_n=3)
        first = self.run_design(config)
        second = self.run_design(config)
        self.assertEqual(len(first["pairs"]), 3)
        self.assertEqual(first, second)

    def test_counts_account_for_all_examined_pairs(self):
        result = self.run_design()
        counts = result["counts"]["pairs"]
        expected = (
            counts["product_rejected"]
            + counts["tm_difference_rejected"]
            + counts["accepted"]
        )
        self.assertEqual(counts["examined"], expected)

    def test_json_serializable(self):
        result = self.run_design()
        decoded = json.loads(json.dumps(result, allow_nan=False))
        self.assertEqual(decoded, result)


if __name__ == "__main__":
    unittest.main()
