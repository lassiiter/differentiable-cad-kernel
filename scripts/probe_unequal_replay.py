"""Separate fresh index changes, frozen correspondence failures and smooth probes."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import torch

import dcad._dcad
from validate_loft_motion import vectors
from validate_opening_replay import measure, valid
from validate_paired_squares import model


def check(case):
    p = model(case["x"], case["reverse"], disk="both")
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=24, mesh_dtype=u.dtype, retain_handle=True)

    v, f, n, a, _, meta = sample(t)
    for delta in (1e-5, 5e-6):
        for i, d in enumerate(torch.eye(len(t), dtype=t.dtype)):
            for sign in (1, -1):
                edit = t + sign*delta*d
                row = dict(delta=sign*delta, parameter=i)
                try:
                    z, g, m, b, _, info = sample(edit)
                    row.update(fresh=valid(measure(z, g, m, b)),
                               signature=info.signature == meta.signature, faces=torch.equal(f, g),
                               corners=torch.equal(a, b), counts=[len(z), len(m)])
                except Exception as exc:
                    row["fresh_error"] = repr(exc)[:320]
                try:
                    q = vectors(meta.handle.evaluate_frozen_f64_bytes(edit.tolist()))
                    h = vectors(meta.handle.evaluate_frozen_normals_f64_bytes(edit.tolist()))
                    row.update(frozen=valid(measure(q, f, h, a)))
                    if row.get("faces") and row.get("corners"):
                        row.update(position_mm=float((z-q).abs().max()), normal=float((m-h).abs().max()))
                except Exception as exc:
                    row["replay_error"] = repr(exc)[:320]
                yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    output = parser.parse_args().output
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(dcad._dcad.__file__).read_bytes()).hexdigest(), rows=[])
    cases = json.loads((output.parent/"unequal-motion.json").read_text())["rows"]
    if len(cases) != 6:
        raise ValueError("run probe_unequal_motion.py first")
    for case in cases:
        rows = list(check(case))
        report["rows"].append(dict(x=case["x"], reverse=case["reverse"], angle_deg=case["angle_deg"], edits=rows))
        output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(case["angle_deg"], case["reverse"],
              Counter((r.get("fresh"), r.get("faces"), r.get("frozen")) for r in rows), flush=True)
