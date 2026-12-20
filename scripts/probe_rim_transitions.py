"""Additional diagnostics at exact decision boundaries for two circular cuts."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess

import torch

import solidgrad._solidgrad
from validate_diagonal_bores import pair
from validate_opening_replay import measure, replay, valid
from validate_paired_squares import model


def inspect(row):
    x = row["x"]
    p = model(x, reverse=row["reverse"], disk="both")
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    a, b = t.clone(), t.clone()
    if row["edit"] == "radius":
        a[10] -= 5e-6
        b[10] += 5e-6
    else:
        b[-1] += 1e-5

    def sample(u):
        return p.forward_with_normals(u, circle_segments=24, mesh_dtype=u.dtype, retain_handle=True)

    first, second = sample(a), sample(b)
    row.update(start=measure(*first[:4]), end=measure(*second[:4]),
               forward=replay(first, second, b, "control"), backward=replay(second, first, a, "control"))
    row["valid"] = all(valid(r) for r in (row["start"], row["end"])) and all(
        "mesh" in row[k] and valid(row[k]["mesh"]) for k in ("forward", "backward"))
    row["same_layout"] = all(row[k]["same_signature"] and row[k]["same_indices"]
                             for k in ("forward", "backward"))
    row["aligned"] = row["same_layout"] and row["forward"]["ok"] and row["backward"]["ok"]


def run(output, kernel_revision=None):
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    if kernel_revision:
        report["kernel_revision"] = kernel_revision
    sizes = (("control", .6), ("rounding", 38.5/64), ("grid", .5))
    for (case, radius), angle, reverse, edit in itertools.product(
            sizes, (45, -45), (False, True), ("radius", "pose")):
        row = dict(case=case, angle=angle, reverse=reverse, edit=edit,
                   x=[8., 2., 2., 2., 2., *pair(.0005, angle, (2., radius)), 24., -37.])
        try:
            inspect(row)
        except Exception as exc:
            row["error"] = repr(exc)[:400]
        report["rows"].append(row)
        print(case, angle, reverse, edit, row.get("valid"), row.get("aligned"), row.get("error", ""), flush=True)
        output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--kernel-revision", help="commit of a separately built extension")
    args = parser.parse_args()
    run(args.output, args.kernel_revision)
