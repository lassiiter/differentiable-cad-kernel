"""Distinguish mesh sampling error from Jacobian error for direct tilted frames."""
import json
import sys

import solidgrad
from solidgrad.expr import cos, sin
import numpy as np

from models import environment, serialize, exact, measure, UNITS
from turn_frame import NAMES, LIMITS, OUT, STEPS, outlines, reference


def native(kind, x):
    m = solidgrad.Model()
    r, h, yaw, tilt, dx = [m.param(k, v) for k, v in zip(NAMES, x)]
    axis = (0., -sin(tilt), cos(tilt))
    x_dir = (cos(yaw), sin(yaw)*cos(tilt), sin(yaw)*sin(tilt))
    origin = (dx, -2., 1.)
    return m.compile(m.revolve(outlines(r, h)[kind], axis_origin=origin, axis_dir=axis,
                               origin=origin, x_dir=x_dir, y_dir=axis))


def trial(kind, x):
    p = native(kind, x)
    # A regular n-gon inscribed at radius R has per-axis variance
    # R^2(2+cos(2*pi/n))/12. Each slice of these solids is a disk
    # or difference of concentric disks on the same angular grid.
    untilted = exact(reference(kind, x*[1, 1, 1, 0, 1]))
    radial, axial = untilted[4], untilted[9]
    angle = np.sin(2*x[3])
    continuous = angle*(radial-axial)
    occt = [np.array([(exact(reference(kind, x+d))-exact(reference(kind, x-d)))/(2*h)
                      for d in np.eye(len(x))*h]).T for h in STEPS]
    assert all(abs(fd[9, 3]-continuous) < 1e-6 for fd in occt)
    trials = []
    for n in (64, 128, 256, 512):
        theory = angle*(radial*(2+np.cos(2*np.pi/n))/3-axial)
        base, jac = measure(p, x, n, True)
        err = abs(theory-jac[9, 3])
        comparisons = []
        for h, fd in zip(STEPS, occt):
            fresh = np.array([(measure(p, x+d, n)-measure(p, x-d, n))/(2*h)
                              for d in np.eye(len(x))*h]).T
            for label, mat in [("occt", fd), ("rebuilt", fresh)]:
                lim = LIMITS[label]
                ratio = abs(mat-jac)/(lim["atol"]*UNITS[:, None]+lim["rtol"]*abs(mat))
                comparisons.append(dict(label=label, h=h, fd=mat, maximum=ratio.max(),
                                        worst=np.unravel_index(ratio.argmax(), ratio.shape),
                                        ok=ratio.max() <= 1.))
        trials.append(dict(segments=n, jac=jac, moments=base, polygon=theory,
                           polygon_error=err, continuous_error=abs(continuous-jac[9, 3]),
                           comparisons=comparisons, ok=all(q["ok"] for q in comparisons)))
    return dict(kind=kind, continuous=continuous, radial=radial, axial=axial, trials=trials,
                ok=trials[-1]["ok"] and all(
                    a["polygon_error"] < 1e-6 and all(q["ok"] for q in a["comparisons"]
                                                    if q["label"] == "rebuilt")
                    for a in trials))


def run(version):
    x = np.array([8., 18., .27, -.42, 3.5])
    rows = []
    for kind in outlines(*x[:2]):
        a = trial(kind, x)
        rows.append(a)
        print(kind, a["ok"], [u["ok"] for u in a["trials"]], flush=True)
    data = dict(environment=environment(), names=NAMES, x=x, limits=LIMITS, rows=rows)
    (OUT / f"frame_resolution{version}.json").write_text(
        json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not run(sys.argv[1])))
