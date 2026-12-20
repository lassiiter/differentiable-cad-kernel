"""Probe local reuse and unsupported second cuts on a marked graph roof."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import tempfile

import torch

import solidgrad._solidgrad
from validate_paired_squares import cases, model, reference
from validate_spline_exchange import compare
from validate_opening_replay import measure, valid


def probe(x, name, path, disk=None, reverse=False):
    p = model(x, reverse, shallow=name == "shallow", disk=disk)
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    row = dict(name=name, x=x)
    if disk is not None:
        row.update(disk=disk, reverse=reverse)

    def sample(u, n):
        return p.forward_with_normals(u, circle_segments=n, mesh_dtype=u.dtype, retain_handle=True)

    try:
        a = sample(t, 24)
        row["24"] = measure(*a[:4])
        row["48"] = measure(*sample(t, 48)[:4])
        row["valid"] = all(valid(row[k]) for k in ("24", "48"))
    except Exception as exc:
        row["build_error"] = repr(exc)[:400]
    try:
        step = p.export_step(x, path)
        if name not in ("touch", "overlap", "shallow"):
            row["step"] = compare(step, *reference(x, disk))
        else:
            row["unexpected_step"] = True
    except Exception as exc:
        row["step_error"] = repr(exc)[:400]
    if name == "control" and "valid" in row:
        row["replay"] = {}
        for edit, shift in (("local", 1e-5), ("crossing", -3.5)):
            y = x.copy()
            y[8] += shift
            for key, fn in (("positions", a[-1].handle.evaluate_frozen_f64_bytes),
                            ("normals", a[-1].handle.evaluate_frozen_normals_f64_bytes)):
                try:
                    fn(y)
                    state = "returned"
                except Exception as exc:
                    state = repr(exc)[:400]
                row["replay"][edit+"_"+key] = state
    return row


def web_sweep(output, report):
    """Measure admission by resolution. Keep every refusal and failed check."""
    for gap in (2e-5, 5e-5, 1e-4, 2e-4, 5e-4, .001, .002, .005, .01, .02, .05, .1):
        x = list(cases(False))[1]
        x[8] = x[5]+x[7]+x[10]+gap
        p = model(x)
        t = p.initial_theta(dtype=torch.float64, requires_grad=False)
        for n in (24, 48, 96):
            row = dict(gap_mm=gap, n=n, ok=False)
            try:
                mesh = p.forward_with_normals(t, circle_segments=n, mesh_dtype=t.dtype)
                row["mesh"] = measure(*mesh[:4])
                row["ok"] = valid(row["mesh"])
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            report["rows"].append(row)
            output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--sweep", action="store_true")
    mode.add_argument("--mixed", action="store_true")
    mode.add_argument("--bores", action="store_true")
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    if args.sweep:
        web_sweep(args.output, report)
        raise SystemExit
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        base = list(cases(False))[1]
        for name, gap in [("control", 3.25), ("shallow", 3.25), ("touch", 0.), ("overlap", -.5),
                          ("submargin", 5e-6), ("near", 2e-5), ("thin", .1), ("medium", .6),
                          ("wide", 1.2), ("vertical", 2.), ("diagonal", 1.)]:
            x = base.copy()
            x[8] = x[5]+x[7]+x[10]+gap
            if name == "vertical":
                x[5:7], x[8:10] = [6., 2.5], [6., 7.25]
            if name == "diagonal":
                x[6], x[9] = 2.5, 7.5
            variants = itertools.product((0, 1), (False, True)) if args.mixed else [(None, False)]
            if args.bores:
                variants = [("both", False), ("both", True)]
            for disk, reverse in variants:
                row = probe(x, name, Path(tmp)/"pair.step", disk, reverse)
                report["rows"].append(row)
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
                print(name, disk, reverse, row.get("valid", "refused"), row.get("step", {}).get("ok"), flush=True)
