"""Tests for the optional converter; all inputs are synthetic."""

import gzip
from pathlib import Path
import tempfile
import unittest

from fastq_to_fasta import convert, extract_record


class TestFastqConversion(unittest.TestCase):
    """Check record selection, validation, and file preservation."""

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        self.source = self.root / "reads.fastq"
        self.source.write_text(
            "@first\nACGT\n+\nIIII\n"
            "@second description\nttgc\n+\nIIII\n",
            encoding="ascii",
        )

    def test_select_second_record(self):
        self.assertEqual(
            extract_record(self.source, 2), ("second description", "TTGC")
        )

    def test_gzip_input(self):
        compressed = self.root / "reads.fastq.gz"
        with gzip.open(compressed, "wt", encoding="ascii") as output:
            output.write(self.source.read_text(encoding="ascii"))
        self.assertEqual(extract_record(compressed, 1), ("first", "ACGT"))

    def test_output_and_input_preservation(self):
        original = self.source.read_bytes()
        output = self.root / "selected.fasta"
        convert(self.source, output, 2)
        self.assertEqual(output.read_text(), ">second description\nTTGC\n")
        self.assertEqual(self.source.read_bytes(), original)

    def test_refuse_existing_output(self):
        output = self.root / "selected.fasta"
        output.write_text("keep me")
        with self.assertRaises(FileExistsError):
            convert(self.source, output, 1)
        self.assertEqual(output.read_text(), "keep me")

    def test_missing_record(self):
        with self.assertRaises(ValueError):
            extract_record(self.source, 3)

    def test_nonpositive_record(self):
        with self.assertRaises(ValueError):
            extract_record(self.source, 0)

    def test_quality_length_mismatch(self):
        self.source.write_text("@bad\nACGT\n+\nIII\n")
        with self.assertRaises(ValueError):
            extract_record(self.source, 1)

    def test_ambiguous_base_not_deleted(self):
        self.source.write_text("@bad\nACNT\n+\nIIII\n")
        with self.assertRaises(ValueError):
            extract_record(self.source, 1)

    def test_incomplete_record(self):
        self.source.write_text("@bad\nACGT\n+\n")
        with self.assertRaises(ValueError):
            extract_record(self.source, 1)

    def test_wrapped_fastq_rejected(self):
        self.source.write_text("@wrapped\nAC\nGT\n+\nIIII\n")
        with self.assertRaises(ValueError):
            extract_record(self.source, 1)


if __name__ == "__main__":
    unittest.main()
