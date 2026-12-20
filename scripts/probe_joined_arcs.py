"""Compare polygonal area derivatives of two exposed arcs in isolation.

Complex step differentiates actual polygon coordinates, including the
junctions. No SolidGrad geometry is constructed. One half-arc spans alpha to pi.
"""

import argparse
import json
from math import pi
from pathlib import Path

import numpy as np

from validate_bore_web import inputs, reference

RULES = ("uniform", "quartic", "quadratic", "cubic", "cosine", "fixed_deficit")
COUNTS = (36, 48, 64, 72, 96, 128)
PARAMS = (4, 5, 6, 9, 10, 11)


def angles(alpha, n, rule):
    t = np.arange(n+1)/n
    if rule == "uniform":
        return alpha+(pi-alpha)*t
    if rule == "fixed_deficit":
        # Two blocks of n/2 equal intervals each. Keep the sum of the
        # circular segment deficits independent of center separation.
        m = pi/n
        deficit = 1.03*(m-np.sin(m))
        h = (pi-alpha)/n
        delta = np.arccos((h-deficit)/np.sin(h))
        return alpha+(h*t-delta*np.minimum(t, 1-t))*n
    g = {"quartic": t*t, "quadratic": t, "cubic": t*t*(2-t), "cosine": 1-np.cos(t*pi/2)}[rule]
    return np.sqrt(alpha*alpha+(pi*pi-alpha*alpha)*g*g)


def polygon(x, n, rule):
    delta = x[10:12]-x[5:7]
    d = np.sqrt(delta @ delta)
    e = delta/d
    arcs, sizes = [], []
    for i, j, sign in [(4, 9, 1), (9, 4, -1)]:
        r, s = x[i], x[j]
        alpha = np.arccos((d*d+(r-s)*(r+s))/(2*d*r))
        half = angles(alpha, n, rule)
        # CCW from the upper intersection on the left wall, lower
        # intersection on the right. Keep each endpoint only once.
        phi = np.concatenate((half, 2*pi-half[-2:0:-1]))
        radial = np.outer(np.cos(phi), e)+np.outer(np.sin(phi), [-e[1], e[0]])
        arcs.append(x[i+1:i+3]+sign*r*radial)
        sizes.append(np.diff(half))
    a, b = np.vstack(arcs).T
    area = .5*(a @ np.roll(b, -1)-b @ np.roll(a, -1))
    return -x[2]*area, sizes


def values():
    for reserved in (False, True):
        for r in inputs(reserved):
            if r["gap"] < 0 and (reserved or r["scope"] == "plain"):
                yield r


def measure(row, n, rule):
    x = np.array(row["x"])
    got, angles_by_wall = polygon(x, n, rule)
    ref = reference("plain", row["x"], row["shift"])
    exact = np.insert(ref["gradient"], 3, 0.)[list(PARAMS)]
    velocities = np.array([polygon(x+1e-20j*e, n, rule)[0].imag/1e-20
                           for e in np.eye(12)[list(PARAMS)]])
    scaled = abs(velocities-exact)/np.maximum(1., abs(exact))
    lo = min(a.min() for a in angles_by_wall)
    sag = max(x[i]*(1-np.cos(a.max()/2)) for i, a in zip((4, 9), angles_by_wall))
    return dict(id=row["id"], n=n, rule=rule, scaled=scaled.tolist(), min_radians=lo, sag_mm=sag,
                loss_mm3=got+x[0]*x[1]*x[2]-ref["mm3"])


def run():
    cases = list(values())
    rows = []
    for n in COUNTS:
        for rule in RULES:
            group = [measure(q, n, rule) for q in cases]
            rows.extend(group)
            err = [max(q["scaled"]) for q in group]
            print(n, rule, sum(v < .01 for v in err), max(err), max(q["sag_mm"] for q in group))
    return dict(cases=cases, params=PARAMS, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), allow_nan=False, separators=(",", ":"))+"\n")
