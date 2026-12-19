"""Distinguish physical cylinder intersections from OCCT seam subdivisions."""
import argparse
from functools import partial
from math import atan2, pi, sqrt
from pathlib import Path

import numpy as np

from validate_blend_contact import run
from validate_bore_web import CONFIRM, SEED, inputs, placement
from validate_drilled_rounds import matrix, occt


def cases(mode, reserved, seed=SEED):
    for r in inputs(reserved, seed):
        if r["gap"] < 0:
            yield r


def junctions(scope, x, shift):
    """Local endpoints, exposed arc lengths per cap and centroid after placement."""
    a, b = x[4], x[9]
    u, v = np.array(x[5:7]), np.array(x[10:12])
    d = np.linalg.norm(v-u)
    direction = (v-u)/d
    across = np.array([-direction[1], direction[0]])
    p = (d*d+a*a-b*b)/(2*d)
    q = d-p
    z = sqrt((a-p)*(a+p))
    alpha, beta = atan2(z, p), atan2(z, q)
    roots = np.array([u+p*direction+s*z*across for s in (-1, 1)])
    arcs = np.array([2*a*(pi-alpha), 2*b*(pi-beta)])
    # Start with both disks subtracted in full. Add back their intersection.
    # The segment first moments relative to their disk centers, ±2z³/3,
    # cancel because both segments use the same chord.
    ref = placement(scope, x, shift)
    w = np.array([a*a*alpha-p*z, b*b*beta-q*z])*x[2]
    centers = (np.array(ref["rims"])[::2]+np.array(ref["rims"])[1::2])/2
    center = (ref["mm3"]*np.array(ref["center_mm"])+w @ centers)/(ref["mm3"]+w.sum())
    return roots, arcs, center


def measure(solid, scope, x, shift):
    roots, expected, center = junctions(scope, x, shift)
    rotation = matrix([*x[:4], *x[7:9]])
    circles = np.array([x[5:7], x[10:12]])
    radii = np.array([x[4], x[9]])
    arcs = np.zeros((2, 2))
    matches = [0, 0]
    ends = []
    for e in solid.Edges():
        if e.geomType() == "CIRCLE":
            c = (np.array(e.arcCenter().toTuple())-shift) @ rotation
            dist = np.linalg.norm(circles-c[:2], axis=1)
            if min(dist) < 1e-6:
                cap = int(c[2] > x[2]/2)
                if abs(c[2]-cap*x[2]) > 1e-6:
                    raise ValueError("off cap")
                arcs[cap, dist.argmin()] += e.Length()
        elif e.geomType() == "LINE":
            pts = (np.array([v.Center().toTuple() for v in e.Vertices()])-shift) @ rotation
            radial = np.linalg.norm(pts[:, None, :2]-circles, axis=2)
            if np.max(abs(radial-radii)) < 1e-6:
                i = np.linalg.norm(roots-pts[0, :2], axis=1).argmin()
                matches[i] += 1
                ends.extend(np.linalg.norm(pts[pts[:, 2].argsort()]-
                            np.array([[*roots[i], 0.], [*roots[i], x[2]]]), axis=1))
    return dict(matches=matches, endpoint_mm=max(ends, default=None),
                arc_mm=np.max(abs(arcs-expected)),
                center_mm=np.linalg.norm(np.array(solid.Center().toTuple())-center))


def evaluate(row, mode, path):
    args = row["scope"], row["x"], row["shift"]
    row.update(measure(occt(*args), *args))
    return row["matches"] == [1, 1] and all(0 <= float(row[k]) < 1e-6
                                            for k in ("arc_mm", "endpoint_mm", "center_mm"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--reserved", action="store_true")
    group.add_argument("--confirm", action="store_true")
    args = parser.parse_args()
    args.mode = "junctions"
    seed = CONFIRM if args.confirm else SEED
    args.reserved |= args.confirm
    raise SystemExit(0 if run(args, generate=partial(cases, seed=seed), test=evaluate, seed=seed) else 1)
