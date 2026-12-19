"""Audit all 14 earlier single-opening reports against the pre-subdivision evidence."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from check_bore_study import require


GROUPS = ["controls", "clearance",
          *("steep/"+s for s in ("regression", "reserved", "dev", "offsets", "confirmation")),
          *("replay/"+s for s in ("dev", "reserved", "transitions", "widths",
                                  "lateral-dev", "lateral-reserved", "lateral-confirmation"))]
LIMITS = {"signed_mm3": 1e-9, "mesh_rel": 1e-12, "gradient": 1e-9, "grad": 1e-9,
          "scaled_grad": 1e-9, "grad_rel": 1e-9, "pose_abs": 1e-9, "normal": 1e-12,
          "velocity": 1e-7, "frozen_position": 1e-7, "frozen_normal": 1e-7,
          "reverse_position": 1e-7, "reverse_normal": 1e-7,
          "reverse_frozen_position": 1e-7, "reverse_frozen_normal": 1e-7}


def compare(old, new, path, counts, maxima):
    key = path[-1]
    if isinstance(old, dict):
        require(isinstance(new, dict) and old.keys() == new.keys(), path)
        for k, v in old.items():
            compare(v, new[k], (*path, k), counts, maxima)
    elif isinstance(old, list):
        require(isinstance(new, list), path)
        for a, b in zip(old, new, strict=True):
            compare(a, b, path, counts, maxima)
    elif key in ("vertices", "triangles"):
        require(new == old + (384 if key == "vertices" else 768), path)
        counts[key] += 1
    elif old != new:
        require(key in LIMITS and abs(new-old) < LIMITS[key], (path, old, new))
        maxima[key] = max(maxima[key], abs(new-old))


def check(directory):
    baseline = Path(__file__).resolve().parents[1]/"docs/results/bore-diagonals"
    sources = json.loads((baseline/"regressions.json").read_text())["rechecks"]
    counts, maxima = Counter(), Counter()
    for group in GROUPS:
        record = sources[group]
        raw = (baseline/record["source"]).read_bytes()
        require(hashlib.sha256(raw).hexdigest() == record["source_sha256"], group)
        old = json.loads(raw)
        new = json.loads((directory/(group+".json")).read_text())
        before, after = old.pop("rows"), new.pop("rows")
        for k in record["header"]:
            old[k] = new[k]
        require(old == new, group)
        changed = 0
        for i, (a, b) in enumerate(zip(before, after, strict=True)):
            # Only curved circular walls gain a row. The flat control
            # already had both height segments in the original capture.
            if a["circle"] and not (group == "controls" and a["x"][1] == 0):
                compare(a, b, (group, i), counts, maxima)
            else:
                require(a == b, (group, i))
            changed += int(a != b)
        print(group, changed, "of", len(before), "changed")
        counts.update(changed=changed, total=len(before))
    print(dict(counts))
    print("Maximum absolute changes", dict(maxima))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    check(parser.parse_args().directory)
