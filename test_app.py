"""Exercise the demo workflow and the documented backend call."""

import csv
import io
import json
import sys
from threading import Thread
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import urlopen

from app import AppServer, ROOT, design
from results import csv_text, position_map, region


class WebTests(unittest.TestCase):
    """Verify pages and downloads using a local HTTP server."""

    def setUp(self):
        """Start an isolated server on a free port."""
        server = AppServer(("127.0.0.1", 0))
        thread = Thread(target=server.serve_forever, daemon=True)
        thread.start()
        self.addCleanup(server.server_close)
        self.addCleanup(thread.join)
        self.addCleanup(server.shutdown)
        self.base = f"http://127.0.0.1:{server.server_port}"

    def test_demo_downloads(self):
        """Open a demo, switch maps, and read all three export formats."""
        # The integrated demo is a frozen, actual core response. It is no
        # longer the original two-row UI-only illustration.
        sample = json.loads((ROOT / "demo_result.json").read_text(encoding="utf-8"))
        expected_reverse = sample["pairs"][1]["reverse"]
        expected_interval = (
            f"{expected_reverse['start_1based']}–"
            f"{expected_reverse['end_1based_inclusive']}"
        )
        with urlopen(self.base + "/demo") as response:
            run = response.url
            self.assertIn("Pair 1 position map", response.read().decode())
        with urlopen(run + "?pair=2") as response:
            self.assertIn(expected_interval, response.read().decode())
        with urlopen(run + "/html?pair=2") as response:
            self.assertIn("attachment", response.headers["Content-Disposition"])
            self.assertIn("Pair 2 position map", response.read().decode())
        with urlopen(run + "/csv") as response:
            self.assertEqual(len(list(csv.DictReader(
                io.StringIO(response.read().decode())
            ))), 5)
        with urlopen(run + "/json") as response:
            self.assertEqual(json.load(response)["counts"]["returned"], 5)

    def test_invalid_target(self):
        """Return HTTP 400 for reversed target coordinates."""
        data = urlencode({"text": "ACGT", "start": 4, "end": 1}).encode()
        with self.assertRaises(HTTPError) as context:
            urlopen(self.base + "/design", data=data)
        with context.exception as response:
            self.assertEqual(response.code, 400)
            self.assertIn("at most target end", response.read().decode())


class ResultTests(unittest.TestCase):
    """Verify backend wiring and edge cases in result formatting."""

    def test_backend_contract(self):
        """Pass the documented keyword arguments and handle empty results."""
        run = {"pairs": [], "messages": ["No candidates"]}
        backend = Mock(return_value=run)
        with patch.dict(sys.modules, {
            "primer_design": SimpleNamespace(design_primers=backend)
        }):
            data = {"text": ["ACGT"], "start": ["1"], "end": ["4"]}
            self.assertEqual(design(data), (run, (1, 4)))
        backend.assert_called_once_with(text="ACGT", target_start=1, target_end=4)

    def test_inclusive_interval(self):
        """Give a one-position interval visible width on the shared scale."""
        first = {"start_1based": 10, "end_1based_inclusive": 10}
        last = {"start_1based": 13, "end_1based_inclusive": 13}
        self.assertIn("margin-left:75.000000%;width:25.000000%",
                      position_map({"forward": first, "reverse": last}, None))
        with self.assertRaises(ValueError):
            region({"start_1based": 3, "end_1based_inclusive": 2})

    def test_csv_formula_handling(self):
        """Keep negative numbers numeric and protect formula-like strings."""
        run = {"pairs": [{"score": -1, "note": "=2+2"}]}
        record = next(csv.DictReader(io.StringIO(csv_text(run))))
        self.assertEqual(record["pair.score"], "-1")
        self.assertEqual(record["pair.note"], "'=2+2")


if __name__ == "__main__":
    unittest.main()
