"""Check cylinder wall subdivision on either side of a flat graph roof."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess

import torch
import dcad._dcad
from validate_opening_replay import measure, replay, valid
from validate_paired_squares import cases, model
from validate_roof_cuts import model as single


def check(row):
    x = next(cases(False))
    if row["tools"] == "C":
        p = single(x[:8]+x[-2:], True)
    else:
        p = model(x, reverse=row["tools"] == "SC", disk=0)
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    y = t.clone()
    y[1] += row["lift_mm"]
    a, b = [p.forward_with_normals(u, circle_segments=24, height_segments=row["height_segments"],
                                   mesh_dtype=t.dtype, retain_handle=True) for u in (t, y)]
    row.update(flat=measure(*a[:4]), curved=measure(*b[:4]),
               forward=replay(a, b, y, "control"), reverse=replay(b, a, t, "control"))
    return (valid(row["flat"]) and valid(row["curved"])
            and all(row[d]["same_signature"] and row[d]["ok"] for d in ("forward", "reverse")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(dcad._dcad.__file__).read_bytes()).hexdigest(), rows=[])
    for tools, height, lift in itertools.product(("C", "CS", "SC"), (1, 2, 4), (-1e-5, 1e-5)):
        row = dict(tools=tools, height_segments=height, lift_mm=lift, ok=False)
        try:
            row["ok"] = check(row)
        except Exception as exc:
            row["error"] = repr(exc)[:400]
        report["rows"].append(row)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(tools, height, lift, row["ok"], row.get("error", ""), flush=True)
