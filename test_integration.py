"""Real-core HTTP integration tests; no backend substitution is used here."""

import csv
import io
import json
from pathlib import Path
from threading import Thread
import unittest
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import urlopen

from app import AppServer, result_target
from demo import synthetic_example


class IntegrationTests(unittest.TestCase):
    """Send real requests through the handler, core, rendering, and exports."""

    def setUp(self):
        self.server = AppServer(("127.0.0.1", 0))
        thread = Thread(target=self.server.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(self.server.server_close)
        self.addCleanup(thread.join)
        self.addCleanup(self.server.shutdown)
        self.base = f"http://127.0.0.1:{self.server.server_port}"

    def submit(self, text, start=61, end=120):
        """Submit browser-form data to the actual HTTP endpoint."""
        data = urlencode({"text": text, "start": start, "end": end}).encode()
        return urlopen(self.base + "/design", data=data, timeout=10)

    def test_real_design_and_all_exports(self):
        """Check a known seeded result throughout the complete workflow."""
        with self.submit(synthetic_example()) as response:
            self.assertEqual(response.status, 200)
            run = response.url
            rendered = response.read().decode()
            self.assertIn("TACCCCGGTAGCAGCGTAT", rendered)
            self.assertIn("Target", rendered)
            self.assertIn("61–120", rendered)
        with urlopen(run + "/json", timeout=10) as response:
            result = json.load(response)
            self.assertEqual(result["counts"]["pairs"]["accepted"], 5678)
            self.assertEqual(result["counts"]["returned"], 5)
            self.assertEqual(result["pairs"][0]["total_penalty"], 1.0)
            self.assertEqual(result["pairs"][0]["product_length_bp"], 137)
            self.assertEqual(result["target"]["start_1based"], 61)
        with urlopen(run + "/csv", timeout=10) as response:
            records = list(csv.DictReader(io.StringIO(response.read().decode())))
            self.assertEqual(len(records), 5)
            self.assertEqual(records[0]["pair.forward.sequence_5to3"],
                             "TACCCCGGTAGCAGCGTAT")
            self.assertEqual(records[0]["pair.product_length_bp"], "137")
        with urlopen(run + "/html?pair=2", timeout=10) as response:
            html = response.read().decode()
            self.assertIn("Pair 2 position map", html)
            self.assertIn("61–120", html)
            self.assertIn('filename="report.html"',
                          response.headers["Content-Disposition"])
            self.assertNotIn('src="http', html)
            self.assertNotIn('href="http', html)

    def test_demo_uses_core_metadata_and_has_target_map(self):
        with urlopen(self.base + "/demo", timeout=10) as response:
            run = response.url
            rendered = response.read().decode()
            self.assertIn("61–120", rendered)
            self.assertIn("Target", rendered)
        with urlopen(run + "/json", timeout=10) as response:
            result = json.load(response)
        self.assertEqual(result["sequence"]["name"],
                         "synthetic_example_not_a_real_gene")
        self.assertEqual(len(result["pairs"]), 5)
        self.assertEqual(result_target(result), (61, 120))

    def test_real_core_invalid_inputs_produce_400(self):
        cases = [
            (">bad\nACNT", 1, 4),
            (synthetic_example(), 1, 181),
            (">first\nACGT\n>second\nACGT", 1, 4),
        ]
        for text, start, end in cases:
            with self.subTest(text=text[:20], start=start, end=end):
                with self.assertRaises(HTTPError) as context:
                    self.submit(text, start, end)
                with context.exception as response:
                    self.assertEqual(response.code, 400)
                    self.assertIn('role="alert"', response.read().decode())

    def test_no_candidates_is_a_valid_run(self):
        with self.submit(synthetic_example(), 1, 60) as response:
            run = response.url
            self.assertIn("No candidate pairs", response.read().decode())
        with urlopen(run + "/json", timeout=10) as response:
            self.assertEqual(json.load(response)["pairs"], [])
        with urlopen(run + "/csv", timeout=10) as response:
            self.assertEqual(list(csv.DictReader(
                io.StringIO(response.read().decode()))), [])
        with urlopen(run + "/html", timeout=10) as response:
            self.assertNotIn("<figure>", response.read().decode())

    def test_fasta_metadata_is_html_escaped(self):
        text = synthetic_example().replace(
            "synthetic_example_not_a_real_gene", "<script>alert(1)</script>"
        )
        # The header is retained in the JSON record but is not executable
        # markup in the rendered table/report.
        with self.submit(text) as response:
            html = response.read().decode()
            self.assertNotIn("<script>alert(1)</script>", html)

    def test_bad_pair_parameter_is_clamped(self):
        with self.submit(synthetic_example()) as response:
            run = response.url
        for query, expected in (("-1", 1), ("999", 5), ("bad", 1)):
            with self.subTest(query=query):
                with urlopen(run + "?pair=" + query, timeout=10) as response:
                    self.assertIn(f"Pair {expected} position map", response.read().decode())

    def test_recent_run_limit(self):
        first = self.server.save({"pairs": []}, None)
        for _ in range(16):
            self.server.save({"pairs": []}, None)
        self.assertEqual(len(self.server.runs), 16)
        with self.assertRaises(HTTPError) as context:
            urlopen(self.base + "/runs/" + first, timeout=10)
        with context.exception as response:
            self.assertEqual(response.code, 404)


class TargetMetadataTests(unittest.TestCase):
    """Ensure the new demo field mapping and old fixtures remain explicit."""

    def test_legacy_target(self):
        self.assertEqual(result_target({"settings": {
            "target_start": 61, "target_end": 120}}), (61, 120))

    def test_missing_or_invalid_target(self):
        self.assertIsNone(result_target({}))
        self.assertIsNone(result_target({"target": {
            "start_1based": True, "end_1based_inclusive": 10}}))

    def test_core_metadata_takes_precedence(self):
        self.assertEqual(result_target({
            "target": {"start_1based": 61, "end_1based_inclusive": 120},
            "settings": {"target_start": 1, "target_end": 2},
        }), (61, 120))


if __name__ == "__main__":
    unittest.main()
