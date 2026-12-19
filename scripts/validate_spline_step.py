"""Reimport the rational bicubic roofs from the Rust parameter scale test."""

import argparse
import importlib.metadata
import json
from pathlib import Path
import subprocess

import cadquery as cq
import numpy as np


def moments(t, order):
    """Integrate the roof graph and its first moments over the rectangular base."""
    poles = []
    for j in range(4):
        for i in range(4):
            z = 8. + (.4*(i+j) if i in (1, 2) and j in (1, 2) else 0.)
            w = {(1, 1): 1.7+.6*t-.1*t*t, (1, 2): .6-.4*t+.23*t*t,
                 (2, 1): 1.3+.2*t+.15*t*t}.get((i, j), 1.)
            if (i, j) == (2, 1):
                z += .7*t-.2*t*t
            poles.append([4*i*w, 10*j*w/3, z*w, w])
    net = np.array(poles).reshape(4, 4, 4)
    x, weights = np.polynomial.legendre.leggauss(order)
    u, v = (x+1)/2, (1-x)/2
    basis = np.array([v**3, 3*u*v*v, 3*u*u*v, u**3])
    deriv = np.array([-3*v*v, 3*v*v-6*u*v, 6*u*v-3*u*u, 3*u*u])

    def sweep(a, b):
        return np.einsum("iu,jv,jik->kuv", a, b, net)

    p = sweep(basis, basis)
    q = p[:3]/p[3]

    def partial(d):
        return (d[:3]-q*d[3])/p[3]

    du, dv = partial(sweep(deriv, basis)), partial(sweep(basis, deriv))
    jac = du[0]*dv[1]-du[1]*dv[0]
    assert np.min(jac) > 0
    dv = np.outer(weights, weights)*jac*q[2]/4
    volume = dv.sum()
    center = (q*dv).sum(axis=(1, 2))/volume
    center[2] /= 2
    return volume, center


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  occt=importlib.metadata.version("cadquery-ocp"), rows=rows)
    for suffix, t in [("", 0.), ("_edited", .25)]:
        vol, center = moments(t, 48)
        coarse, ctr = moments(t, 24)
        assert abs(vol-coarse) < 1e-9 and np.linalg.norm(ctr-center) < 1e-10
        for name in ("unit", "wide", "tiny", "mixed"):
            path = args.folder / f"roof_{name}{suffix}.step"
            row = dict(file=path.name, t=t, expected_mm3=vol, expected_center=center.tolist(), ok=False)
            try:
                s = cq.importers.importStep(str(path)).val()
                volume = s.Volume(1e-9)
                row.update(valid=s.isValid(), solids=len(s.Solids()), volume_mm3=volume,
                           volume_rel=abs(volume/vol-1),
                           center_mm=float(np.linalg.norm(np.array(s.Center().toTuple())-center)))
                row["ok"] = bool(row["valid"] and row["solids"] == 1 and
                                 row["volume_rel"] < 1e-6 and row["center_mm"] < 1e-5)
            except Exception as exc:
                row["error"] = repr(exc)
            rows.append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(sum(r["ok"] for r in rows), "/", len(rows))
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not main()))
