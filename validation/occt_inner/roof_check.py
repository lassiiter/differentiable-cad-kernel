"""Independent through-cut geometry and derivatives on the frozen and rebuilt meshes."""
import json
import sys

import cadquery as cq
import numpy as np
import OCP

from fixture_summary import text
from knot_motion import tight
from patch_second import parse
from rational_reference import OUT
from trim_check import compare
from trim_roof import build, ROOT

ROUND = int(sys.argv[1]) if __name__ == "__main__" and len(sys.argv)>1 else 142
CASES = [[0, 2, 3, 3, 5, 4],
         [23, 2, 3, 3, 5, 4],
         [-31, 1.15, 1.2, 2.75, 6.8, 3.4],
         [57, -1.3, 4.05, 1.7, 3.1, 6.9]]


def integral(z, x, y, w, d):
    def axis(a, length, span):
        def f(u):
            return u*u/(2*span)-u**3/(3*span**2)

        def slope(u):
            return (u/span)*(1-u/span)

        return f(a+length)-f(a), slope(a+length)-slope(a), slope(a+length)

    ix, dx, dw = axis(x, w, 12)
    iy, dy, dd = axis(y, d, 10)
    rate = 16*(120/36-ix*iy)
    value = 8*(120-w*d)+z*rate
    return value, [rate, -16*z*dx*iy, -16*z*dy*ix, -8*d-16*z*dw*iy, -8*w-16*z*dd*ix]


def reference(angle, *p):
    def make(q):
        shape = build("rect", *q).Solids()
        assert len(shape) == 1 and shape[0].isValid()
        return shape[0].rotate((0, 0, 0), (1, 0, 0), angle).translate((2, -3, 1))

    ref = make(p)
    value, jac = integral(*p)
    fd = []
    for h in [0.002, 0.001]:
        row = []
        for delta in h*np.eye(5):
            l, r = [tight(make(p+s*delta))[0] for s in [-1, 1]]
            row.append((r-l)/(2*h))
        fd.append(dict(h=h, gradient=row, error=max(abs(np.array(row)-jac))))
    return ref, dict(exact=value, gradient=jac, occt=tight(ref), fd=fd)


def run(index, n, ref, numbers):
    tag = f"cut{ROUND}_{index}_{n}"
    path = ROOT/(tag+".step")
    lines = text(f"trim/{tag}.log").splitlines()
    state, *rows = map(parse, lines)
    assert len(rows) == 10 and {(r["k"], r["h"]) for r in rows} == {
        (k, h) for k in range(5) for h in (0.0005, 0.00025)}
    step = compare(ref, path)
    step["integral_error"] = step["tight"][0]-numbers["exact"]
    errors = {}
    for label, a, b in [("adjoint", "rev", "fwd"), ("projection", "rev", "fd"),
                        ("volume", "dv", "vol_fd"), ("acc_volume", "d2", "acc_fd"),
                        ("volume_jvp", "dv", "d1")]:
        errors[label] = max(abs(r[a]-r[b]) for r in rows)
    for key in ("velocity", "acceleration"):
        errors[key] = max(r[key] for r in rows)
    for label, key in [("mesh", "dv"), ("fresh", "fresh_fd")]:
        errors[label] = max(abs(r[key]-numbers["gradient"][r["k"]]) for r in rows)
    changed = sum(not r["same"] for r in rows)
    print(index, n, step["passed"], state["bad"], step["integral_error"], changed, errors, flush=True)
    return dict(n=n, step=step, state=state, errors=errors, changed=changed, rows=rows)


def main():
    source = cq.importers.importStep(str(ROOT/"rect.step")).val().Solids()[0]
    native = compare(source, ROOT/"native.step")
    data = dict(ocp=OCP.__version__, cadquery=cq.__version__, native=native,
                native_log=text(f"trim/test{141 if ROUND == 142 else ROUND}.log").splitlines()[-2:], cases=[])
    for i, params in enumerate(CASES):
        ref, numbers = reference(*params)
        case = dict(params=params, numbers=numbers, runs=[run(i, n, ref, numbers) for n in [24, 128]])
        if i == 0:
            data["control"] = run(i, "control", ref, numbers)
        data["cases"].append(case)
    (OUT/f"roof{ROUND}.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
