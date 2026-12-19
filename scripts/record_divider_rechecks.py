"""Check all earlier three-bore results and the separate-window array controls."""

import argparse
import hashlib
import json
from pathlib import Path

from check_staggered_roofs import BUILD
from check_three_bore_base import RESULTS
from record_array_rechecks import sources
from verify_kernel_rechecks import compare, verify


def previous():
    for name, source in sources():
        if name.startswith(("stagger/", "web/")):
            yield name, source
    for name in ("static", "static-reserved", "native", "native-reserved", "controls"):
        yield "arrays/"+name, RESULTS/"array-spacing/arrays"/(name+".json")


def record(folder, dest):
    output = dest/"prior.json"
    records = {}
    for name, source in previous():
        raw = source.read_bytes()
        expected = json.loads(raw)
        header = {k: v for k, v in expected.items() if k in BUILD}
        rec = dict(header=header, source_sha256=hashlib.sha256(raw).hexdigest())
        if "ms" in expected["rows"][0]:
            rec["ms"] = []
        records[name] = compare(folder, name, rec, expected, source, output)
    with output.open("x") as f:
        json.dump(dict(rechecks=records), f, indent=2, allow_nan=False)
        f.write("\n")
    verify(output)
    verify(RESULTS/"bore-arrays/web.json", folder/"web", dest/"web.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    record(args.folder, args.dest)
