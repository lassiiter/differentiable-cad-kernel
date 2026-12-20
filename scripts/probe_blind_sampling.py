"""Measure a local blind edit across existing depth and lateral sampling boundaries."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import random
import resource
from time import perf_counter

from scipy.integrate import quad
import torch

import solidgrad as dc
from probe_floor_sampling import header, measure, model, valid, vectors
from probe_shallow_alignment import boundaries
from validate_blind_motion import target, volume
from validate_bore_arrays import analytical


def cases(group):
    if group == "tips":
        for row in cases("lateral"):
            big, r, y = row["x"][:3]
            n = math.ceil(math.pi/math.acos(1.-.001/big))
            pitch = math.tau/(24*n)
            for tip, sign, reverse, h in product((-1, 1), (1, -1), (False, True), (1e-6, 5e-5)):
                a = math.asin((y+tip*r)/big)
                x = row["x"].copy()
                x[2] = big*math.sin(round(a/pitch)*pitch)-tip*r
                yield dict(x=x, sign=sign, reverse=reverse, h=h, parameter=2)
    elif group in ("lateral", "smaller", "confirmation"):
        # Additional screen beyond the two perpendicular offset thresholds.
        confirm = group == "confirmation"
        draw = random.Random(893009 if confirm else 882611).uniform
        for i in range(32 if confirm else 24):
            big, r = draw(4.5, 6.5), draw(1.2, 1.6)
            y, tilt = (-1)**(i//2)*draw(.15, .6), (-1)**(i//4)*draw(5., 25.)
            x = [big, r, y, 8., draw(10., 75.), draw(-50., 50.), -2., tilt, draw(-2., 1.), 10.]
            steps = (1e-6, 5e-5) if confirm else ((5e-5,) if group == "lateral" else (1e-6, 5e-6))
            for h in steps:
                yield dict(x=x, sign=(-1)**i, reverse=bool(i % 3), h=h, parameter=2)
    elif group == "reserved":
        draw = random.Random(882527).uniform
        for i in range(16):
            big, r, y = draw(4.5, 6.5), draw(1.2, 1.6), draw(-.35, .35)
            floor = r*.5-math.sqrt(big**2-y**2)
            x = [big, r, y, 8., draw(10., 75.), draw(-50., 50.), -2., 0., floor, 10.]
            for reverse, h in product((False, True), (1e-6, 5e-6)):
                yield dict(x=x, sign=(-1)**i, reverse=reverse, h=h, parameter=8)
    else:
        for ref in boundaries():
            if group == "neighbors":
                if ref["h"] == 1e-6:
                    for shift in (-.02, -.002, .002, .02):
                        x = ref["x"].copy()
                        x[ref["parameter"]] += shift
                        yield dict(ref, x=x)
                continue
            for scale in ((.1, 10.) if group == "steps" else (1.,)):
                yield dict(ref, h=ref["h"]*scale)


def slope(x, k):
    big, r, y = x[:3]
    if k == 8:
        return -math.pi*r*r

    def integrand(t):
        s = y+r*math.sin(t)
        return math.cos(t)**2*s/math.sqrt(big*big-s*s)

    return 2.*r*r*quad(integrand, -math.pi/2., math.pi/2., epsabs=1e-12)[0]/math.cos(math.radians(x[7]))


def run(row, fixed):
    s = row["spec"]
    x, k, h = s["x"], s["parameter"], s["h"]
    p = model(x, s["sign"], s["reverse"], fixed=fixed)
    t = p.initial_theta(dtype=torch.float64)
    row["slope"] = slope(x, k)
    states = []
    for side in (-1, 1):
        q = t.detach().clone()
        q[k] += side*h
        q.requires_grad_()
        ref = target(q.tolist())
        start = perf_counter()
        v, f, n, a, _, meta = p.forward_with_normals(q, circle_segments=48, height_segments=1,
                                                    mesh_dtype=t.dtype, retain_handle=True)
        ms = 1000.*(perf_counter()-start)
        value = volume(v, f)
        rate, = torch.autograd.grad(value, q)
        v, n = v.detach(), n.detach()
        mesh = measure(v, f, n, a)
        row["ends"].append(dict(side=side, mesh=mesh, ref=ref, ms=ms, floor=float(rate[8]),
                                rate=float(rate[k]), seeds=meta.handle.analytical_seeding_stats()))
        states.append((q, meta, v, f, n, a))
    left, right = states
    row.update(layout=left[1].handle.same_mesh_layout(right[1].handle),
               signature=left[1].signature == right[1].signature,
               connectivity=torch.equal(left[3], right[3]) and torch.equal(left[5], right[5]))
    row["delta"] = row["ends"][1]["mesh"]["signed_mm3"]-row["ends"][0]["mesh"]["signed_mm3"]
    row["central"] = row["delta"]/(2.*h)
    for (q, _, v, _, n, _), (_, other, _, f, _, a) in zip(states, reversed(states), strict=True):
        result = {}
        for name, evaluate, expected in (("position", other.handle.evaluate_frozen_f64_bytes, v),
                                         ("normal", other.handle.evaluate_frozen_normals_f64_bytes, n)):
            try:
                rebuilt = vectors(evaluate(q.tolist()))
                result[name] = float((rebuilt-expected).abs().max()) if rebuilt.shape == expected.shape else None
                if name == "position":
                    vf = rebuilt
                elif isinstance(result["position"], float):
                    result["valid"] = valid(measure(vf, f, rebuilt, a))
            except dc.SolidGradError as exc:
                result[name] = type(exc).__name__
        row["replay"].append(result)


def passed(row):
    if "error" in row or not (row["signature"] and row["layout"] and row["connectivity"]):
        return False
    s = row["spec"]
    ref = slope(s["x"], s["parameter"])
    return (row["slope"] == ref and abs(row["central"]-ref) < (.01*abs(ref) if ref else 1e-5)
            and len(row["ends"]) == len(row["replay"]) == 2
            and all(valid(e["mesh"]) and analytical(e["seeds"])
                    and abs(e["mesh"]["signed_mm3"]/e["ref"]["volume"]-1) < .01
                    and abs(e["floor"]/e["ref"]["floor"]-1) < .01 for e in row["ends"])
            and all(q.get("valid") and max(q["position"], q["normal"]) < 1e-7 for q in row["replay"]))


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("output", type=Path)
    args.add_argument("group", choices=("original", "steps", "neighbors", "reserved", "lateral", "smaller", "tips", "confirmation"))
    args.add_argument("--adaptive", action="store_true")
    args.add_argument("--slice", type=int, nargs=2, metavar=("START", "STOP"))
    opts = args.parse_args()
    data = dict(**header(), fixed=not opts.adaptive, group=opts.group, rows=[])
    for i, spec in enumerate(cases(opts.group)):
        if opts.slice and not opts.slice[0] <= i < opts.slice[1]:
            continue
        row = dict(spec=spec, ends=[], replay=[])
        try:
            run(row, data["fixed"])
        except Exception as exc:
            row["error"] = repr(exc)[:450]
        row["ok"] = passed(row)
        data["rows"].append(row)
        print(i, row["ok"], row.get("error", ""), flush=True)
    data["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    opts.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
