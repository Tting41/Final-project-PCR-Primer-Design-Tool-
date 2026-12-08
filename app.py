"""Run the local, Python-only web interface for the course project."""

import argparse
from collections import OrderedDict
from http.server import BaseHTTPRequestHandler, HTTPServer
import json
from pathlib import Path
import re
from urllib.parse import parse_qs, urlsplit
from uuid import uuid4

from results import csv_text, details, escape, json_text, position_map, table
from results import validate

ROOT = Path(__file__).resolve().parent
MAX_BODY = 1_000_000
STYLE = (ROOT / "style.css").read_text(encoding="utf-8")


def page(content):
    """Wrap content in the shared responsive layout."""
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>PCR Primer Design Tool</title><style>{STYLE}</style></head>
<body><main><header><p>EN.540.635 · SOFTWARE CARPENTRY</p>
<h1>PCR Primer Design Tool</h1></header>{content}</main></body></html>"""


def home(error=""):
    """Render the input form and the independently runnable demo."""
    alert = f'<p class="error" role="alert">{escape(error)}</p>' if error else ""
    return page(f"""{alert}<section>
<h2>Design input</h2><form action="/design" method="post">
<label for="text">DNA sequence or FASTA</label>
<textarea id="text" name="text" rows="6" required spellcheck="false"></textarea>
<div class="coordinates">
<label>Target start<input type="number" name="start" min="1" required></label>
<label>Target end<input type="number" name="end" min="1" required></label>
</div><p class="note">Coordinates are one-based and inclusive.</p>
<button>Run design</button> <a class="secondary" href="/demo">Open demo</a>
</form></section>""")


def design(fields):
    """Validate form fields and call Tingting's result interface."""
    sequence = fields.get("text", [""])[0].strip()
    if not sequence:
        raise ValueError("Enter a DNA sequence or FASTA record.")
    try:
        start = int(fields.get("start", [""])[0])
        end = int(fields.get("end", [""])[0])
    except ValueError as error:
        raise ValueError("Enter two integer target coordinates.") from error
    if not 1 <= start <= end:
        raise ValueError("Target start must be positive and at most target end.")
    try:
        from primer_design import design_primers
    except ModuleNotFoundError as error:
        if error.name != "primer_design":
            raise
        raise ValueError(
            "Design backend is unavailable. Open the demo to view example results."
        ) from error
    result = design_primers(text=sequence, target_start=start, target_end=end)
    return validate(result), (start, end)


def result_target(result):
    """Read the core's target metadata, with legacy UI-demo support.

    The core returns target.start_1based/end_1based_inclusive. Earlier UI
    fixtures instead placed target_start/target_end inside settings.
    Keep those field names separate: core settings contain search rules,
    not the user's selected target coordinates.
    """
    target = result.get("target", {})
    settings = result.get("settings", {})
    candidates = (
        (target.get("start_1based"), target.get("end_1based_inclusive")),
        (settings.get("target_start"), settings.get("target_end")),
    )
    for start, end in candidates:
        if type(start) is int and type(end) is int and 1 <= start <= end:
            return start, end
    return None


def report(result, target, selected, links=""):
    """Render a comparison table, selected pair map, and run metadata."""
    pairs = result["pairs"]
    chart = position_map(pairs[selected - 1], target) if pairs else ""
    return page(
        f'{links}<section><h2>Candidate comparison</h2>'
        f'<p>{len(pairs)} candidate pair(s)</p>{table(result)}</section>'
        + (f"<section><h2>Pair {selected} position map</h2>{chart}</section>"
           if pairs else "")
        + f"<section><h2>Run details</h2>{details(result)}</section>"
    )


class AppServer(HTTPServer):
    """Keep a bounded set of recent runs in the local server process."""

    def __init__(self, address):
        """Start with an empty run history."""
        super().__init__(address, Handler)
        self.runs = OrderedDict()

    def save(self, result, target):
        """Store an independent run and evict the oldest if needed."""
        key = uuid4().hex
        self.runs[key] = result, target
        if len(self.runs) > 16:
            self.runs.popitem(last=False)
        return key


class Handler(BaseHTTPRequestHandler):
    """Serve forms, result views, and downloadable reports."""

    def send_content(self, content, media="text/html", status=200, filename=None):
        """Write UTF-8 text with its byte count and optional download name."""
        body = content.encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", f"{media}; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        if filename:
            self.send_header("Content-Disposition", f'attachment; filename="{filename}"')
        self.end_headers()
        self.wfile.write(body)

    def redirect(self, key):
        """Redirect a completed form submission to its result page."""
        self.send_response(303)
        self.send_header("Location", f"/runs/{key}")
        self.send_header("Content-Length", "0")
        self.end_headers()

    def do_POST(self):
        """Submit the sequence and surface validation or integration errors."""
        if self.path != "/design":
            self.send_error(404)
            return
        try:
            size = int(self.headers.get("Content-Length", "0"))
            if not 0 < size <= MAX_BODY:
                raise ValueError("Input size is invalid or exceeds 1 MB.")
            fields = parse_qs(self.rfile.read(size).decode("utf-8"))
            result, target = design(fields)
        except ValueError as error:
            self.send_content(home(str(error)), status=400)
            return
        except (KeyError, TypeError, ImportError):
            self.send_content(home("The backend returned an incompatible result "
                                   "or a dependency is missing."), status=502)
            return
        self.redirect(self.server.save(result, target))

    def do_GET(self):
        """Resolve the home screen, demo, or a particular run."""
        request = urlsplit(self.path)
        if request.path == "/":
            self.send_content(home())
            return
        if request.path == "/demo":
            sample = validate(json.loads(
                (ROOT / "demo_result.json").read_text(encoding="utf-8")
            ))
            target = result_target(sample)
            self.redirect(self.server.save(sample, target))
            return
        match = re.fullmatch(r"/runs/([a-f0-9]+)(?:/(csv|json|html))?", request.path)
        if not match or match[1] not in self.server.runs:
            self.send_error(404, "Run unavailable")
            return
        result, target = self.server.runs[match[1]]
        pairs = result["pairs"]
        try:
            selected = int(parse_qs(request.query).get("pair", ["1"])[0])
        except ValueError:
            selected = 1
        selected = min(max(1, selected), max(1, len(pairs)))
        base = f"/runs/{match[1]}"
        if match[2] == "csv":
            self.send_content(csv_text(result), "text/csv", filename="candidates.csv")
        elif match[2] == "json":
            self.send_content(json_text(result), "application/json", filename="run.json")
        elif match[2] == "html":
            self.send_content(report(result, target, selected), filename="report.html")
        else:
            self.send_content(report(result, target, selected,
                                     controls(base, selected, len(pairs))))


def controls(base, selected, count):
    """Render the download actions and a selector for the position map."""
    selector = ""
    if count:
        options = "".join(
            f'<option value="{index}" {"selected" if index == selected else ""}>'
            f'Pair {index}</option>' for index in range(1, count + 1)
        )
        selector = (
            f'<form action="{base}" class="picker"><label>Map candidate '
            f'<select name="pair">{options}</select></label>'
            '<button>View map</button></form>'
        )
    return (
        f'<nav><a href="/">New run</a><a href="{base}/csv">CSV</a>'
        f'<a href="{base}/json">JSON</a>'
        f'<a href="{base}/html?pair={selected}">HTML report</a></nav>{selector}'
    )


def main():
    """Launch on localhost using the selected port."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", default=8000, type=int)
    port = parser.parse_args().port
    with AppServer(("127.0.0.1", port)) as server:
        print(f"Open http://127.0.0.1:{server.server_port}", flush=True)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    main()
