"""Parallel through-bore clearance, tangency and overlap against a disk union."""

import argparse
from math import atan2, cos, hypot, pi, radians, sin, sqrt
from pathlib import Path
import random

import cadquery as cq

from probe_bore_web import GAPS
from probe_double_drilled_rounds import mass, part
from validate_blend_contact import inspect, run, steps, trial
from validate_bore_arrays import motion, RESOLUTIONS
from validate_box_fillets import mesh
from validate_drilled_rounds import occt

SEED = 821493
SCOPES = ("plain", "one", "vertical", "all")


def inputs(reserved):
    draw = random.Random(SEED).uniform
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


def cases(mode, reserved):
    for r in inputs(reserved):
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
    parser.add_argument("--mode", choices=("static", "motion", "cost"), default="static")
    parser.add_argument("--reserved", action="store_true")
    raise SystemExit(0 if run(parser.parse_args(), generate=cases, test=evaluate, seed=SEED) else 1)
