"""Bracket circular fillet collisions in millimeters and retain both outcomes."""
import json
from pathlib import Path
import sys

import numpy as np
import torch

from bores import reference, program, trial
from models import environment, SCRATCH, serialize
from operations import attempt


def check(case, gap):
    # The unfilleted plate has valid, disjoint through holes on both sides
    # of each threshold. Positive gaps are between the offset boundaries.
    kind = dict(flat="plate", curved="disk", other_bore="pair", caps="plate")[case]
    z = np.array([12., 1.5, 4., -7., 0.])
    if case == "flat":
        z[3] = -24+4+3+gap
    elif case == "curved":
        z[3] = -20+4+3+gap
    elif case == "other_bore":
        z[3:] = [11-4-3.5-3-gap, -4.]
    elif case == "caps":
        z[0] = 3+gap
    row = dict(case=case, gap=gap, kind=kind, x=z)
    if gap > 0.:
        row["validation"] = attempt(lambda: trial(kind, z, 128))
        row["ok"] = row["validation"]["ok"]
        return row
    def solid():
        s = reference(kind, z)
        return dict(ok=True, volume=s.Volume(), area=s.Area())
    row["occt"] = attempt(solid)
    p = program(kind, z)
    def mesh():
        v, f, _ = p(torch.tensor(z), circle_segments=128)
        return dict(ok=True, vertices=len(v), triangles=len(f))
    def step():
        p.export_step(z, SCRATCH/"bore_limit.step")
        return dict(ok=True)
    row["mesh"] = attempt(mesh)
    row["step"] = attempt(step)
    # This is a refusal gate, distinct from agreement with OCCT. A
    # successful OCCT blend at zero clearance warrants separate review.
    row["ok"] = all("CadBuildError" in row[k].get("exception", "") for k in ["step", "mesh"])
    return row


if __name__ == "__main__":
    data = dict(environment=environment(), cases=[], segments=128)
    for k in ["flat", "curved", "other_bore", "caps"]:
        for gap in [.1, 0., -.1]:
            row = check(k, gap)
            print(k, gap, row["ok"], row.get("occt", {}).get("ok"),
                  row.get("validation", {}).get("exception", ""), flush=True)
            data["cases"].append(row)
            Path(sys.argv[1]).write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))
