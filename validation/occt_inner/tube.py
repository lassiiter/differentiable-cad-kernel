"""Smooth helical tube moments, independent of the section polygons or a CAD kernel."""

import argparse
import json
from pathlib import Path

import numpy as np

from geometry import central, compare, frozen_checks
from helix import analytic, program
from models import LABELS, SCRATCH, UNITS, environment, exact, measure, serialize
from operations import reference


def smooth(x, order=64):
    """Integrate the disk exactly, then use Gauss-Legendre along the helix."""
    r, radius, _, height, turns = x
    omega = 2*np.pi*turns
    length = np.hypot(omega*radius, height)
    s, weights = np.polynomial.legendre.leggauss(order)
    t = (s+1)/2
    weights = weights/2
    a, b = radius*np.cos(omega*t), radius*np.sin(omega*t)
    c = np.stack([a, b, height*t], axis=1)
    tangent = np.stack([-omega*b, omega*a, np.full_like(a, height)], axis=1)/length
    kappa = -omega**2*np.stack([a, b, np.zeros_like(a)], axis=1)/length**2
    # Jacobian at a normal-plane offset u is length * (1 - kappa dot u).
    # The disk has E[u]=0 and E[uu^T]=(r^2/4)(I - TT^T). Odd powers integrate to zero.
    d = r*r/4
    mean = weights @ (c-d*kappa)
    def product(p, q):
        return p.T @ (weights[:, None]*q)
    raw = product(c, c) + d*(np.eye(3)-product(tangent, tangent)
                            -product(c, kappa)-product(kappa, c))
    cov = raw - np.outer(mean, mean)
    return np.r_[np.pi*r*r*length, mean, cov[np.triu_indices(3)]]


def main(segments, output):
    x = np.array([1., 8., 6., 12., 2.])
    body = reference("SweepHelix", 1.)
    target = smooth(x)
    obs = exact(body)
    data = dict(environment=environment(), x=x, observables=LABELS, units=UNITS,
                parameters=["radius", "path_radius", "pitch", "height", "turns"],
                smooth=target, occt=obs, occt_minus_smooth=obs-target,
                analytic=analytic(x), quadrature_delta=smooth(x, 128)-target,
                profile_segments=6, path_segments=16, circle_segments=segments)
    p = program(x, 6, 16)
    value, jac = measure(p, x, segments, True)
    checks = []
    for h in (1e-5, 2e-6):
        rebuilt = central(lambda z: measure(p, z, segments), x, h)
        ref = central(smooth, x, h)
        occt = central(lambda z: exact(reference("SweepHelix", z[0])), x[:1], h)
        checks.append(dict(h=h, rebuilt=compare(jac, rebuilt, "fd_mesh"),
                           smooth=compare(jac, ref, "fd_occt"), occt_radius=occt,
                           occt_minus_smooth_radius=occt-ref[:, :1]))
    data.update(mesh=value, jac=jac, comparisons=checks,
                frozen=frozen_checks(p, x, segments, jac, [1e-5, 2e-6]))
    for k in ("rebuilt", "smooth"):
        print(k, [v[k]["max_ratio"] for v in checks])
    print("frozen", [v["max_ratio"] for v in data["frozen"]])
    SCRATCH.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(data, indent=2, default=serialize,
                                 allow_nan=False)+"\n", encoding="utf8")
    assert max(abs(data["quadrature_delta"])) < 1e-10
    assert all(c["rebuilt"]["ok"] for c in checks)
    assert all(c["ok"] for c in data["frozen"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--segments", type=int, default=32)
    parser.add_argument("--output", type=Path, default=SCRATCH/"tube.json")
    args = parser.parse_args()
    main(args.segments, args.output)
