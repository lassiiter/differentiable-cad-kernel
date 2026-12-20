"""Move the third tool on the eight spacing controls without reaching the clearance limit."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess

import torch

import solidgrad._solidgrad
from validate_opening_replay import measure, replay, valid
from validate_three_bores import model


def edits(case, n):
    p = model(case["x"], case["order"])
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=n, mesh_dtype=t.dtype, retain_handle=True)

    base = sample(t)
    for i, step in itertools.product((11, 12, 13), (5e-6, -5e-6, 1e-6, -1e-6)):
        u = t.clone()
        u[i] += step
        row = dict(parameter=i, step_mm=step, ok=False)
        try:
            fresh = sample(u)
            row.update(fresh=measure(*fresh[:4]), replay=replay(base, fresh, u, "control"),
                       same_layout=base[-1].handle.same_mesh_layout(fresh[-1].handle))
            row["ok"] = (valid(row["fresh"]) and row["same_layout"] and row["replay"]["same_signature"]
                         and row["replay"]["ok"])
        except Exception as exc:
            row["error"] = repr(exc)[:400]
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("spacing", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    for case, n in itertools.product(json.loads(args.spacing.read_text())["rows"], (24, 48)):
        row = dict(x=case["x"], order=case["order"], segments=n, ok=False)
        try:
            row["edits"] = list(edits(case, n))
            row["ok"] = len(row["edits"]) == 12 and all(e["ok"] for e in row["edits"])
        except Exception as exc:
            row["error"] = repr(exc)[:400]
        report["rows"].append(row)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(case["x"][11:13], n, sum(e["ok"] for e in row.get("edits", [])), flush=True)
    raise SystemExit(int(len(report["rows"]) != 16 or not all(r["ok"] for r in report["rows"])))
