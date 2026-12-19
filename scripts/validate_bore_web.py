"""Parallel through-bore clearance, tangency and overlap against a disk union."""

import argparse
from functools import partial
from itertools import product
from math import atan2, cos, hypot, pi, radians, sin, sqrt
from pathlib import Path
import random

import cadquery as cq
import numpy as np

from probe_bore_web import GAPS
from probe_double_drilled_rounds import mass, part
from validate_blend_contact import inspect, run, steps, trial
from validate_bore_arrays import motion, RESOLUTIONS
from validate_box_fillets import mesh
from validate_drilled_rounds import compare, matrix, occt, reference as drilled_reference

SEED = 821493
CONFIRM = 967213
SCOPES = ("plain", "one", "vertical", "all")


def inputs(reserved, seed=SEED):
    draw = random.Random(seed).uniform
    for i in range(32 if reserved else len(SCOPES)*len(GAPS)):
        if reserved:
            scope = SCOPES[i % 4]
            a, b = draw(.7, 1.1), draw(.7, 1.1)
            gap = (-1)**(i//4)*10**draw(-5., -1.)
            angle = radians(draw(0., 360.))
            d = (a+b+gap)/2
            u, v = d*cos(angle), d*sin(angle)
            x = [12., 10., 8., 1.25, a, 6.-u, 5.-v, draw(-45., 45.), draw(-45., 45.), b, 6.+u, 5.+v]
            shift = [draw(-5., 5.) for _ in range(3)]
        else:
            scope, gap = SCOPES[i//len(GAPS)], GAPS[i % len(GAPS)]
            x = [12., 10., 8., 1.25, 1., 5., 5., 0., 0., 1., 7.+gap, 5.]
            shift = [0., 0., 0.]
        yield dict(id=i, scope=scope, x=x, shift=shift, gap=gap)


def active(scope, values):
    return values[:3]+values[4:] if scope == "plain" else values


def reference(scope, x, shift):
    """Full disk volumes minus the common lens. The shared chord gives dA/dd."""
    w, l, h, _, a, u, v, _, _, b, s, t = x
    if scope == "plain":
        area = w*l-pi*(a*a+b*b)
        volume = area*h
        grad = [h*l, h*w, area, 0., -2*pi*h*a, 0., 0., 0., 0., -2*pi*h*b, 0., 0.]
    else:
        q = mass(scope, x, shift)
        volume, grad = q["mm3"], q["gradient"]
    d = hypot(s-u, t-v)
    if d < a+b:
        assert d > abs(a-b)
        z = sqrt((a+b-d)*(a+b+d)*(d+a-b)*(d-a+b))/(2*d)
        p = .5*(d+(a-b)*(a+b)/d)
        alpha, beta = atan2(z, p), atan2(z, d-p)
        lens = a*a*alpha+b*b*beta-z*d
        volume += h*lens
        grad[2] += lens
        grad[4] += 2*h*a*alpha
        grad[9] += 2*h*b*beta
        grad[5], grad[6] = 2*h*z*(s-u)/d, 2*h*z*(t-v)/d
        grad[10], grad[11] = -grad[5], -grad[6]
    return dict(mm3=volume, gradient=active(scope, grad))


def placement(scope, x, shift):
    if scope != "plain":
        return drilled_reference(scope, x, shift)
    size = np.array(x[:3])
    R = matrix([*x[:4], *x[7:9]])
    volume = np.prod(size)
    moment = size/2*volume
    rims = []
    for i in (4, 9):
        center = np.array([x[i+1], x[i+2], 0.])
        amount = pi*x[i]**2*x[2]
        moment -= amount*(center+[0., 0., x[2]/2])
        volume -= amount
        rims.extend([(R @ (center+[0., 0., z])+shift).tolist() for z in (0., x[2])])
    vertices = np.array(list(product(*[(0., v) for v in size])))
    return dict(mm3=volume, center_mm=(R @ (moment/volume)+shift).tolist(),
                axis=R[:, 2].tolist(), rims=rims, vertices=(vertices @ R.T+shift).tolist())


def cases(mode, reserved, seed=SEED):
    for r in inputs(reserved, seed):
        if mode == "placement" and r["gap"] <= 0:
            continue
        if mode == "motion":
            if r["gap"] != 0:
                for n in RESOLUTIONS:
                    yield dict(**r, segments=n)
        else:
            yield r


def outcome(row, calls):
    cap, step = (calls[k]["accepted"] for k in ("capture", "step"))
    if cap and step and row["gap"] != 0:
        return "built"
    if not cap and not step and row["gap"] <= 0 and all("uncertified" in q["reason"] for q in calls.values()):
        return "unsupported"
    return "unsafe"


def evaluate(row, mode, path):
    scope, x, shift, g = row["scope"], row["x"], row["shift"], row["gap"]
    p = part(scope, x, shift)
    params = active(scope, x)
    if mode == "placement":
        ref = placement(scope, x, shift)
        p.export_step(params, path)
        row["dcad"] = compare(cq.importers.importStep(str(path)).val(), scope, ref, x, shift)
        row["occt"] = compare(occt(scope, x, shift), scope, ref, x, shift)
        return row["dcad"]["ok"] and row["occt"]["ok"]
    if mode == "motion":
        if g < 0:
            row["calls"] = trial(p, params, path)
            if outcome(row, row["calls"]) == "unsupported":
                row["unsupported"] = True
                return True
        return motion(row, p, row["segments"], indices=range(len(params)),
                      check_rounding=True, steps=steps(abs(g)))
    if mode == "cost":
        row["trials"] = [trial(p, params, path) for _ in range(6)]
        groups = {outcome(row, q) for q in row["trials"]}
        return len(groups) == 1 and "unsafe" not in groups
    ref = reference(scope, x, shift)
    row["expected"] = ref["mm3"]
    row["calls"] = trial(p, params, path)
    row["outcome"] = outcome(row, row["calls"])
    row["occt"] = inspect(occt(scope, x, shift), row, single=False)
    if row["calls"]["step"]["accepted"]:
        row["dcad"] = inspect(cq.importers.importStep(str(path)).val(), row, single=False)
    if row["calls"]["capture"]["accepted"]:
        for n in RESOLUTIONS:
            try:
                q = row[str(n)] = mesh(p, ref, n)
                q["genus_ok"] = q["mesh"]["triangles"] == 2*q["mesh"]["vertices"]+(4 if g > 0 else 0)
            except Exception as exc:
                row[str(n)] = dict(ok=False, error=repr(exc)[:300])
    if row["outcome"] != "built":
        return row["outcome"] == "unsupported" and row["occt"]["ok"]
    return (row["occt"]["ok"] and row["dcad"]["ok"]
            and all(row[str(n)]["ok"] and row[str(n)]["genus_ok"] for n in RESOLUTIONS))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("static", "motion", "cost", "placement"), default="static")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--reserved", action="store_true")
    group.add_argument("--confirm", action="store_true")
    args = parser.parse_args()
    seed = CONFIRM if args.confirm else SEED
    args.reserved |= args.confirm
    raise SystemExit(0 if run(args, generate=partial(cases, seed=seed), test=evaluate, seed=seed) else 1)
