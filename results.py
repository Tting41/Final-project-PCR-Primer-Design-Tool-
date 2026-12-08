"""Validate, display, and export the primer-design result contract."""

import csv
import html
import io
import json


def escape(value):
    """Escape a value for display in HTML."""
    return html.escape(str(value), quote=True)


def region(primer):
    """Return an ordered interval in one-based inclusive coordinates."""
    start = primer["start_1based"]
    end = primer["end_1based_inclusive"]
    if type(start) is not int or type(end) is not int or not 1 <= start <= end:
        raise ValueError("Primer coordinates must be ordered positive integers.")
    return start, end


def validate(result):
    """Check the result fields required for the comparison and map."""
    if not isinstance(result, dict) or not isinstance(result.get("pairs"), list):
        raise ValueError("The result must contain a pairs array.")
    for pair in result["pairs"]:
        for direction in ("forward", "reverse"):
            region(pair[direction])
    return result


def flatten(record, prefix=""):
    """Flatten nested dictionaries into dotted column names."""
    output = {}
    for key, value in record.items():
        name = f"{prefix}.{key}" if prefix else key
        if isinstance(value, dict):
            output.update(flatten(value, name))
        else:
            output[name] = value
    return output


def rows(result):
    """Preserve backend order and expose all returned candidate fields."""
    return [
        {"Pair": index, **flatten(pair, "pair")}
        for index, pair in enumerate(result["pairs"], start=1)
    ]


def csv_text(result):
    """Create spreadsheet-friendly CSV while neutralizing formula strings."""
    records = rows(result)
    columns = list(dict.fromkeys(["Pair", *(k for r in records for k in r)]))
    output = io.StringIO(newline="")
    writer = csv.DictWriter(output, fieldnames=columns)
    writer.writeheader()
    for record in records:
        cleaned = {}
        for key, value in record.items():
            if isinstance(value, str) and value.lstrip().startswith(
                ("=", "+", "-", "@")
            ):
                value = "'" + value
            cleaned[key] = value
        writer.writerow(cleaned)
    return output.getvalue()


def json_text(result):
    """Serialize the full result including messages and run metadata."""
    return json.dumps(result, indent=2, ensure_ascii=False)


def table(result):
    """Render all candidate rows with expandable full field names."""
    records = rows(result)
    if not records:
        return "<p>No candidate pairs were returned.</p>"
    columns = list(dict.fromkeys(k for r in records for k in r))
    headers = "".join(f"<th>{escape(key)}</th>" for key in columns)
    body = "".join(
        "<tr>" + "".join(
            f"<td>{escape(row.get(key, ''))}</td>" for key in columns
        ) + "</tr>"
        for row in records
    )
    return f'<div class="scroll"><table><tr>{headers}</tr>{body}</table></div>'


def position_map(pair, target):
    """Draw the two primer intervals and optional target on one shared scale."""
    forward = region(pair["forward"])
    reverse = region(pair["reverse"])
    tracks = [("Forward →", forward, "forward"),
              ("← Reverse", reverse, "reverse")]
    if target:
        tracks.append(("Target", target, "target"))
    left = min(span[0] for _, span, _ in tracks)
    right = max(span[1] for _, span, _ in tracks)
    scale = right - left + 1
    markup = []
    for label, (start, end), color in tracks:
        offset = 100 * (start - left) / scale
        width = 100 * (end - start + 1) / scale
        markup.append(
            f'<div class="track"><b>{label}</b><span>{start}–{end}</span></div>'
            f'<div class="rail"><div class="{color}" '
            f'style="margin-left:{offset:.6f}%;width:{width:.6f}%"></div></div>'
        )
    return (
        '<figure><figcaption>Template coordinates · one-based and inclusive'
        f'</figcaption>{"".join(markup)}'
        f'<div class="track axis"><span>{left}</span><span>{right}</span></div>'
        '</figure>'
    )


def details(result):
    """Render backend messages, warnings, settings, and filter counts."""
    return "".join(
        f"<details {'open' if key in ('messages', 'warnings') else ''}>"
        f"<summary>{key.title()}</summary>"
        f"<pre>{escape(json_text(result.get(key, {})))}</pre></details>"
        for key in ("messages", "warnings", "settings", "counts")
        if result.get(key)
    )
