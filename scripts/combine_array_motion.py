"""Reassemble three disjoint motion outputs in stock, order and resolution sequence."""

import argparse
import json
from pathlib import Path


def combine(folder):
    """Merge the three tool orders in their original stock, order and resolution sequence."""
    data = [json.loads((folder/f"motion-{i}.json").read_bytes()) for i in range(3)]
    rows = []
    for i, report in enumerate(data):
        if report["shard"] != [i, 3]:
            raise ValueError("incorrect motion shard")
        report["shard"] = [0, 1]
        rows.extend(report.pop("rows"))
    if any(q != data[0] for q in data):
        raise ValueError("motion shard headers differ")
    rows.sort(key=lambda q: (q["stock"], q["variant"], q["segments"]))
    with (folder/"motion.json").open("x") as f:
        json.dump(dict(**data[0], rows=rows), f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    combine(parser.parse_args().folder)
