"""Three circular through cuts. Freeze the full generator before kernel changes."""

import argparse
import hashlib
import importlib.metadata
import itertools
import json
from pathlib import Path
import random
import resource
import subprocess
import tempfile

import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_opening_replay import measure, replay, valid
from validate_paired_squares import check_openings
from validate_roof_cuts import moments

SEED = 871423
CENTERS = [(3., 3.), (6., 7.), (9., 3.)]
ORDERS = list(itertools.permutations(range(3)))


def stocks(reserved):
    if not reserved:
        for offsets in ([0.]*4, [2.]*4, [1., -.5, 1.8, -1.2]):
            yield [8., *offsets, 3., 3., 1.5, 6., 7., 1.5, 9., 3., 1.5, 0., 0.]
        return
    rng = random.Random(SEED)
    for _ in range(8):
        x = [rng.uniform(6., 10.), *[rng.uniform(-2., 2.) for _ in range(4)]]
        for a, b in CENTERS:
            x.extend([a+rng.uniform(-.35, .35), b+rng.uniform(-.35, .35), rng.uniform(.8, 1.5)])
        yield [*x, rng.uniform(-55., 55.), rng.uniform(-55., 55.)]


def model(x, order, *, blind=False):
    m = dc.Model()
    names = "h a b c d x1 y1 r1 x2 y2 r2 x3 y3 r3 rx rz".split()
    p = [m.param(k, v) for k, v in zip(names, x, strict=True)]
    part = m.bicubic_block(12., 10., p[0], p[1:5])
    for j, i in enumerate(order):
        a, b, r = p[5+3*i:8+3*i]
        tool = m.cylinder(r, 9. if blind and j == 2 else 30.).translate(a, b, -5.)
        part = part.difference(tool)
    return m.compile(part.rotate(p[-2], 0, 0).rotate(0, 0, p[-1]))


def reference(x):
    def single(xyr):
        return moments([*x[:5], *xyr, *x[-2:]], True)

    full, center = single([0., 0., 0.])
    volume, first = -2*full, -2*full*center
    for i in (5, 8, 11):
        v, c = single(x[i:i+3])
        volume += v
        first += v*c
    return volume, first/volume


def check(row, path):
    order = row["order"]
    p = model(row["x"], order)
    handles = {}

    def observe(u, count, v, f, n, attr, meta):
        if u.requires_grad:
            handles[count] = meta.handle
            row.setdefault("seeding", {})[str(count)] = meta.handle.analytical_seeding_stats()
        elif not handles[count].same_mesh_layout(meta.handle):
            raise ValueError("layout changed during signed edit")

    ok = check_openings(row, path, p, reference, 7+3*order[-1], .2, observe)
    return ok and all(s["local_probe_steps"] == s["full_fallback_params"] == 0
                      for s in row["seeding"].values())


def controls():
    for kind in ("touch_first", "touch_second", "overlap", "edge", "blind", "thin", "vertical"):
        x = list(stocks(False))[1]
        if kind == "touch_first":
            x[11:13] = [3., 6.]
            x[8:10] = [9., 7.]
        if kind == "touch_second":
            x[11:13] = [9., 7.]
        if kind in ("overlap", "thin"):
            x[11] = 5.9 if kind == "overlap" else 6.21
        if kind == "edge":
            x[11] = 10.5
        if kind == "vertical":
            x[8:10] = [3., 7.]
        yield kind, x


def transition(row):
    p = model(row["x"], row["order"])
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    u = t.clone()
    u[1] += row["lift"]
    a, b = [p.forward_with_normals(v, circle_segments=24, height_segments=row["height_segments"],
                                   mesh_dtype=v.dtype, retain_handle=True) for v in (t, u)]
    row.update(flat=measure(*a[:4]), lifted=measure(*b[:4]),
               forward=replay(a, b, u, "control"), reverse=replay(b, a, t, "control"))
    return (valid(row["flat"]) and valid(row["lifted"]) and a[-1].handle.same_mesh_layout(b[-1].handle)
            and all(row[k]["ok"] and row[k]["same_signature"] for k in ("forward", "reverse")))


def cases(mode):
    if mode == "controls":
        for kind, x in controls():
            yield dict(id=kind, x=x, order=ORDERS[0])
    elif mode == "flat":
        for i, (order, height, lift) in enumerate(itertools.product(ORDERS, (1, 2, 4), (-1e-5, 1e-5))):
            yield dict(id=i, order=order, x=next(stocks(False)), height_segments=height, lift=lift)
    else:
        for i, x in enumerate(stocks(mode == "reserved")):
            for order in ORDERS:
                yield dict(id=i, order=order, x=x)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("dev", "reserved", "flat", "controls"), default="dev")
    parser.add_argument("--order", type=int, choices=range(6))
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), mode=args.mode,
                  seed=SEED if args.mode == "reserved" else None, rows=[])
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for row in cases(args.mode):
            if args.order is not None and row["order"] != ORDERS[args.order]:
                continue
            row["ok"] = False
            path = Path(tmp)/"triple.step"
            try:
                if args.mode == "flat":
                    row["ok"] = transition(row)
                elif args.mode == "controls" and row["id"] not in ("thin", "vertical"):
                    p = model(row["x"], row["order"], blind=row["id"] == "blind")
                    for op, call in (("capture", lambda: p.capture(row["x"])),
                                     ("step", lambda: p.export_step(row["x"], path))):
                        try:
                            call()
                            row[op] = "accepted"
                        except dc.CadBuildError as exc:
                            row[op] = str(exc)
                    row["ok"] = all(row[k] != "accepted" for k in ("capture", "step"))
                else:
                    row["ok"] = check(row, path)
            except Exception as exc:
                row["error"] = repr(exc)[:500]
            report["rows"].append(row)
            report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(row["id"], row["order"], row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not report["rows"] or not all(r["ok"] for r in report["rows"])))
