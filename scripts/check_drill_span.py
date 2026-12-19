"""Audit the finite-span screen against cylinder support extrema and independent cuts."""

import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path

from check_bore_study import require
from check_cross_drill import smooth_volume
from probe_drill_span import cases


def check(path, tight, stock_only=False):
    data = json.loads(gzip.open(path).read() if path.suffix == ".gz" else path.read_bytes())
    counts = Counter()
    for expected, row in zip(cases(), data["rows"], strict=True):
        label = tuple(expected.values())
        require(expected.items() <= row.items(), label)
        angle = math.radians(row["tilt"])
        c, m = math.cos(angle), abs(math.sin(angle))
        volume = 400*math.pi-(400*math.pi-smooth_volume(row["y"], 1.5))/c
        require(abs(volume-row["through_volume"]) < 1e-10, label)
        margins = (min(row["z"], 16.-row["z"])-row["extent_z"], row["half"]-row["extent_tool"])
        clipped = row["name"].startswith("clip_")
        long = row["name"] == "long"
        require((min(margins) < 0.) == clipped, label)
        if not long:
            require(abs(abs(min(margins))-.05) < 1e-12, label)
        require((min(row["z"], 16.-row["z"])*c > 5*m+1.5 and row["half"]*c > 5+1.5*m) == long, label)
        ref = row["occt"]
        require(ref["valid"] and ref["max_mm"] < 1e-6, label)
        if clipped:
            require(ref["volume"]-volume > 1e-4 and ref["curves"]["ELLIPSE"] > 0, label)
        else:
            require(ref["ok"] and abs(ref["volume"]/volume-1.) < 1e-8, label)
        for name in ("direct", "capture"):
            item = row[name]
            if clipped or (not long and not tight and not (stock_only and row["name"] == "stock")):
                require("uncertified surface-surface intersection" in item.get("refusal", ""), label)
                counts[row["name"], "refused"] += 1
                continue
            require(item["ok"] and item["valid"] and item["shared"] and item["rings"]["ok"], label)
            require(abs(item["volume"]/volume-1.) < 1e-8 and item["max_mm"] < 1e-6, label)
            if name == "capture":
                require(item["analytic"] and abs(item["mesh_volume"]/volume-1.) < .01, label)
            counts[row["name"], "verified"] += 1
    print("span routes", dict(counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("path", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--stock-only", action="store_true", help="Check the first finite bound diagnostic")
    group.add_argument("--tight", action="store_true", help="Require both tight clearances to pass")
    args = parser.parse_args()
    check(args.path, args.tight, args.stock_only)
