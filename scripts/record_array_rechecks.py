"""Compare the previous roof and hole reports. Save only build metadata and timings."""

import argparse
import hashlib
import json
from pathlib import Path

from check_staggered_roofs import BUILD
from check_three_bore_base import RESULTS
from verify_kernel_rechecks import compare, verify


def sources():
    previous = RESULTS/"staggered-roofs"
    for name in ("static", "reserved", "confirmation", "anchors", "guard",
                 "motion", "reserved-motion", "confirmation-motion"):
        yield "stagger/"+name, previous/(name+".json")
    for name in ("after", "spacing"):
        yield "web/"+name, previous/(name+".json")
    yield "bores/paired", RESULTS/"three-bore-base/paired-control.json"
    yield "bores/angles", RESULTS/"diagonal-bores/angles.json"


def record(directory, result, web):
    web = web or directory/"web"
    output = result/"prior.json"
    records = {}
    for name, source in sources():
        data = source.read_bytes()
        report = json.loads(data)
        record = dict(header={k: v for k, v in report.items() if k in BUILD},
                      source_sha256=hashlib.sha256(data).hexdigest())
        if "ms" in report["rows"][0]:
            record["ms"] = []
        folder = web if name.startswith("web/") else directory/Path(name).parent
        records[name] = compare(folder, Path(name).name, record, report, source, output)
    with output.open("x") as f:
        json.dump(dict(rechecks=records), f, indent=2, allow_nan=False)
        f.write("\n")
    verify(output)
    verify(RESULTS/"staggered-roofs/controls.json", web, result/"web.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("result", type=Path)
    parser.add_argument("--web", type=Path)
    args = parser.parse_args()
    record(args.directory, args.result, args.web)
