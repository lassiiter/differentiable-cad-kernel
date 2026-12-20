"""Isolate a web that reaches an inset corner and clears both straight supports."""
import argparse
import json
import math
from pathlib import Path
import tempfile

from probe_plate_web import header, run
from validate_plate_finishes import GAPS, specs


def corners():
    for s in specs():
        if not s["rounded"] or not s["z"]:
            continue
        for gap in GAPS:
            xy = 4.-(4.-.75-.75-.5-gap)/math.sqrt(2.)
            yield dict(s, corner=4., q=[.75, .75, .5, 0., 0.], xy=[xy, xy]), gap


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for s, gap in corners():
            row = dict(spec=s, gap=gap, pick=None, edits=[], ok=False)
            data["rows"].append(row)
            try:
                run(row, Path(tmp)/"plate.step")
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            print(len(data["rows"]), gap, row["ok"], row.get("error", row.get("direct", "")), flush=True)
    args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
