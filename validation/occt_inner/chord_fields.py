"""Material grid for the major segment and split seam controls."""
import json
from pathlib import Path
import sys

import numpy as np

from arc_material import SEG, LIMITS, SEED, differential
from mixed import program
from mixed_fields import grid
from models import environment, serialize
from operations import attempt


def run(x, kind, keep_split):
    def sample(z):
        h, r, a, c = z
        return grid([h, r, a, 0.], c, split=(keep_split and kind == "split_chord"))
    return differential(program(kind, x), x, sample)


if __name__ == "__main__":
    keep_split = "--keep-split" in sys.argv[2:]
    data = dict(environment=environment(), seed=SEED, segments=SEG, limits=LIMITS, cases=[],
                separate_patches=keep_split,
                parameters=["height", "fillet", "disk radius", "chord x"])
    for c in [3.5, -4.5, -9.5]:
        x = np.array([15., 2.5, 12., c])
        for kind in ["chord", "split_chord"]:
            row = attempt(lambda: run(x, kind, keep_split))
            row.update(x=x, kind=kind)
            data["cases"].append(row)
            print(c, kind, row["ok"], row.get("exception", ""), row.get("vertices"), row.get("analytic"),
                  row.get("unique"), row.get("max_mm"), row.get("max_normal"), flush=True)
            Path(sys.argv[1]).write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(q["ok"] for q in data["cases"])))
