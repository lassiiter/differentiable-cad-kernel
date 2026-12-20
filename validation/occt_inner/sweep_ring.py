"""Independent posed circle sweep and derivative checks, including invalid domains."""

import json

import cadquery as cq
import solidgrad
import numpy as np

from geometry import central, compare, frozen_checks, step_check, samples
from models import SCRATCH, environment, exact, measure, serialize


def reference(x):
    r, radius, a, b, c, nx, ny, nz = x
    body = cq.Solid.makeTorus(radius, r, (a, b, c), (nx, ny, nz))
    if not body.isValid():
        raise ValueError("Invalid OCCT torus")
    return body


def main():
    m = solidgrad.Model()
    x = np.array([2., 10., 3., -5., 7., 1., 2., 3.])
    p = [m.param(f"x{i}", v) for i, v in enumerate(x)]
    program = m.compile(m.sweep_circle(*p[:2], path_center=p[2:5], path_normal=p[5:]))
    data = dict(environment=environment(), parameters=x, segments=192, results=[], rejected=[])
    for n in [x[5:], [0., 0., -1.], [1., 0., 0.]]:
        v = x.copy()
        v[5:] = n
        body = reference(v)
        step = step_check(program, v, SCRATCH/"posed_ring.step", body, samples(body))
        obs, jac = measure(program, v, 192, True)
        checks = []
        for h in [1e-4, 1e-5]:
            fd = central(lambda z: measure(program, z, 192), v, h)
            occt = central(lambda z: exact(reference(z)), v, h)
            checks.append(dict(h=h, rebuilt=compare(jac, fd, "fd_mesh"),
                               occt=compare(jac, occt, "fd_occt")))
        data["results"].append(dict(x=v, step=step, mesh=obs, reference=exact(body),
                                    jacobian=jac, comparisons=checks,
                                    # A 12 mm outer rim moves 0.0012 mm at h=1e-4
                                    # for unit normals, outside the matching radius.
                                    frozen=frozen_checks(program, v, 192, jac, [2e-5, 1e-5, 1e-6])))
        print(n, step["ok"], [(c["rebuilt"]["max_ratio"], c["occt"]["max_ratio"]) for c in checks])
    for values in [[0., 10., *x[2:]], [10., 10., *x[2:]], [11., 10., *x[2:]], [*x[:5], 0., 0., 0.]]:
        try:
            program.capture(values)
        except solidgrad.CadBuildError as e:
            data["rejected"].append(dict(x=values, reason=str(e)))
    (SCRATCH / "sweep_ring.json").write_text(json.dumps(data, default=serialize, allow_nan=False,
                                                         indent=2)+"\n", encoding="utf8")
    assert len(data["rejected"]) == 4
    for result in data["results"]:
        assert result["step"]["ok"]
        assert all(c["ok"] for c in result["frozen"])
        assert all(c[k]["ok"] for c in result["comparisons"] for k in ("rebuilt", "occt"))


if __name__ == "__main__":
    main()
