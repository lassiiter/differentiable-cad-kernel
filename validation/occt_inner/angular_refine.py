"""Remove leading angular discretization error in a fixed-topology sector fit."""
import hashlib
import json
import math
from pathlib import Path

import cadquery as cq
import numpy as np

from angular_fit import EXE, ROOT, STARTS, center, checks, fit, native, occt

OUT = Path("docs/results/occt_inner/fixtures/angular_refine126.json")


def refined(x):
    coarse = native(x, resolution=256)
    fine = native(x, resolution=1024)
    # Four rails with both endpoints retained. Halt if the subdivision
    # changes. This stencil requires exactly a factor of two in angular step.
    assert (coarse[3], fine[3]) == (1028, 2052)
    return (*((4*f-c)/3 for c, f in zip(coarse[:3], fine[:3])), [1028, 2052])


def analytic(x):
    # Polar coordinate integral for a continuous annular sector. Scoring only.
    a, yaw = x
    k = (2./3.)*(12**3-7**3)/(12**2-7**2)
    def unit(angle):
        return np.array([math.cos(angle), math.sin(angle)])
    def normal(q):
        return np.array([-q[1], q[0]])
    c = k*2*math.sin(a/2)/a*unit(yaw+a/2)
    da = (k*unit(yaw+a)-c)/a
    daa = (k*normal(unit(yaw+a))-2*da)/a
    return c, np.column_stack([da, normal(c)]), np.array(
        [[daa, normal(da)], [normal(da), -c]]).transpose(2, 0, 1)


def main():
    probes = [row for start in STARTS for row in checks(start, refined)]
    tests = []
    for point in [(62.7, -78.), (102., 3.), (160.6, -12.), (188., 87.), (251., 20.5), (270., -65.)]:
        x = np.radians(point)
        truth = analytic(x)
        ref = center(occt(x))
        errors = {}
        for mode, data in [("coarse", native(x, resolution=256)), ("fine", native(x, resolution=1024)),
                           ("refined", refined(x))]:
            errors[mode] = [float(np.max(np.abs(f-g))) for f, g in zip(truth, data[:3])]
        tests.append(dict(degrees=point, occt=ref.tolist(), analytic=[q.tolist() for q in truth],
                          occt_gap=np.linalg.norm(ref-truth[0]), error=errors))
    runs = []
    for hidden in [(131.4, -22.5), (204.2, 8.8), (106.9, 17.6), (243.1, -45.7)]:
        target = center(occt(np.radians(hidden)))
        for start in STARTS:
            x, trace = fit(start, target, refined)
            path = ROOT/"spin126"/f"refined{len(runs)}.step"
            native(x, path)
            s = cq.importers.importStep(str(path)).val()
            err = abs(np.degrees(x)-hidden)
            delta = np.linalg.norm(center(s)-target)
            ok = (s.isValid() and len(s.Solids()) == len(s.Shells()) == 1 and
                  max(err) < 1e-7 and delta < 1e-8 and trace[-1]["loss"] < 1e-16)
            print(hidden, start, len(trace), err, delta, ok, flush=True)
            runs.append(dict(held_out=hidden, start=start, observations=target.tolist(),
                             predicted=np.degrees(x).tolist(), trace=trace, error=err.tolist(),
                             center_gap=delta, valid=s.isValid(), solids=len(s.Solids()),
                             shells=len(s.Shells()), volume=s.Volume(), ok=bool(ok)))
    data = dict(executable=hashlib.sha256(EXE.read_bytes()).hexdigest(), probes=probes,
                tests=tests, runs=runs)
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
    print("analytic", np.max([q["error"]["refined"] for q in tests], axis=0))
    assert all(q["occt_gap"] < 1e-10 and max(q["error"]["refined"]) < 1e-8 for q in tests)
    assert max(max(q["error"]) for q in probes) < 1e-5
    assert all(r["ok"] for r in runs)


if __name__ == "__main__":
    main()
