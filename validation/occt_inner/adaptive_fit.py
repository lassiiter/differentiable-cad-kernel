"""Fit one rational weight to an independent OCCT volume, remeshing at each step."""
from pathlib import Path
import hashlib
import json
import subprocess

import numpy as np
from OCP.Geom import Geom_Line
from OCP.GeomAPI import GeomAPI_IntCS
from OCP.gp import gp_Dir, gp_Lin, gp_Pnt, gp_Vec

from adaptive_patch import OUT
from rational_motion import roof


def height(multi, a, x=2., y=2.):
    surface = roof(multi, params=(a, .6, 0.))
    ray = Geom_Line(gp_Lin(gp_Pnt(x, y, 0.), gp_Dir(0., 0., 1.)))
    hit = GeomAPI_IntCS(ray, surface)
    assert hit.IsDone() and hit.NbPoints() == 1
    return hit.Point(1).Z()


EXE = Path("target/occt_inner/fit_full134.exe")
RULE = " ".join(map(str, np.column_stack(np.polynomial.legendre.leggauss(24)).ravel())).encode()


def volume(multi, a, order=24):
    s = roof(multi, params=(a, .6, 0.))
    q, w = np.polynomial.legendre.leggauss(order)

    def rule(k):
        spans = [(0., k), (k, 1.)] if multi else [(0., 1.)]
        return [(.5*(l+r+(r-l)*t), .5*(r-l)*c) for l, r in spans for t, c in zip(q, w)]

    p, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
    terms = []
    for u, x in rule(.41):
        for v, y in rule(.62):
            s.D1(u, v, p, du, dv)
            jac = du.Crossed(dv).Z()
            assert jac > 0.
            terms.append(x*y*p.Z()*jac)
    return float(np.sum(terms))


def run(name, chord, target, start, observed_height=None):
    a = start
    trace = []
    for _ in range(9):
        v, d, n, z, dz = json.loads(subprocess.check_output([str(EXE), name, str(chord), str(a)], input=RULE if chord == 0 else b""))
        # Volume normalized by footprint gives mean elevation. Compare
        # this with one measured elevation, with equal weights in mm.
        r = (v-target)/120.
        j = d/120.
        e, k = (0., 0.) if observed_height is None else (z-observed_height, dz)
        trace.append(dict(a=a, volume=v, derivative=d, nodes=n, residual=v-target,
                          height=z, height_d=dz, loss=r*r+e*e))
        delta = (j*r+k*e)/(j*j+k*k)
        if abs(delta) < 1e-6:
            break
        a = min(3., max(.2, a-delta))
    best = min(trace, key=lambda q: q["loss"])
    return dict(start=start, chord=chord, observed_height=observed_height, trace=trace, best=best)


def main():
    trials = []
    for multi, name in enumerate(("single", "multi")):
        for truth in [1.2, 1.9]:
            target = volume(multi, truth)
            other = volume(multi, truth, 32)
            assert abs(target-other) < 1e-8
            z = height(multi, truth)
            for chord in [.01, .0001, 0.]:
                for start in [.65, 2.35]:
                    for obs in (None, z):
                        row = run(name, chord, target, start, obs)
                        a = row["best"]["a"]
                        h = 1e-4
                        samples = [volume(multi, a+k*h) for k in (-1, 0, 1)]
                        hs = [height(multi, a+k*h) for k in (-1, 0, 1)]
                        d = (samples[2]-samples[0])/(2*h)
                        dz = (hs[2]-hs[0])/(2*h)
                        row.update(name=name, truth=truth, target=target, order32=other, error=a-truth,
                                   occt=samples, step=h, occt_fd=d, derivative_error=row["best"]["derivative"]-d,
                                   z=z, heights=hs, height_fd=dz, height_d_error=row["best"]["height_d"]-dz)
                        print(name, truth, chord, start, obs is not None, len(row["trace"]), a-truth,
                              row["best"]["residual"], flush=True)
                        trials.append(row)
    result = dict(executable=hashlib.sha256(EXE.read_bytes()).hexdigest(), trials=trials)
    (OUT/"adaptive_fit134.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
