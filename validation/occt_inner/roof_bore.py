"""Independent disk integrals, OCCT rebuilds, STEP and mesh derivative checks."""
import json
import math
import sys

import cadquery as cq
import numpy as np
import OCP
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

from fixture_summary import text
from knot_motion import tight
from patch_second import parse
from rational_reference import OUT
from trim_check import compare
from trim_roof import build, ROOT

CASES = [[0,2,5.5,5,2],[23,2,5.5,5,2],[-31,1.15,3.1,6.7,1.45],[57,-1.3,7.1,4.2,2.65],[0,0,6,5,2]]


def analytic(z, x, y, r):
    # Integrate 8 + 16 z u(1-u)v(1-v) by the disk central moments
    # E[X^2] = E[Y^2] = r^2/4, E[X^2 Y^2] = r^4/24.
    a, b = x*(12-x)/144, y*(10-y)/100
    c, d = (b/144+a/100)/4, 1/(24*144*100)
    avg = a*b-c*r*r+d*r**4
    area = math.pi*r*r
    rise = 16*(120/36-area*avg)
    value = 960-8*area+z*rise
    gradient = [
        rise,
        -16*z*area*(1-2*x/12)/12*(b-r*r/400),
        -16*z*area*(1-2*y/10)/10*(a-r*r/576),
        -2*math.pi*r*(8+16*z*(a*b-2*c*r*r+3*d*r**4)),
    ]
    diagonal = [
        0.,
        32*z*area/144*(b-r*r/400),
        32*z*area/100*(a-r*r/576),
        -2*math.pi*(8+16*z*(a*b-6*c*r*r+15*d*r**4)),
    ]
    return value, gradient, diagonal


def reference(angle, *p):
    def make(q):
        z, x, y, r = map(float, q)
        s = build("whole", z).cut(cq.Solid.makeCylinder(r, 18, (x, y, -1)))
        assert s.isValid() and len(s.Solids()) == len(s.Shells()) == 1
        return s.Solids()[0].rotate((0, 0, 0), (1, 0, 0), angle).translate((2, -3, 1))

    s = make(p)
    value, gradient, diagonal = analytic(*p)
    volume = tight(s)
    fd = []
    for h in [.01, .005]:
        first, second = [], []
        for delta in h*np.eye(4):
            a, b = [tight(make(p+sign*delta))[0] for sign in (-1, 1)]
            first.append((b-a)/(2*h))
            second.append((b+a-2*volume[0])/h**2)
        fd.append(dict(h=h, gradient=first, diagonal=second,
                       error=max(abs(np.array(first)-gradient)), error2=max(abs(np.array(second)-diagonal))))
    return s, dict(value=value, gradient=gradient, diagonal=diagonal, occt=volume, fd=fd)


def step_check(ref, path, value):
    result = compare(ref, path)
    # OCCT splits its intersection differently. Compare the full sets
    # of edge samples in both directions and retain the count difference.
    result["same_edge_count"] = result["edges"] == len(ref.Edges())
    result["source_edges"] = len(ref.Edges())
    result["strict_match"] = result.pop("passed")
    body = cq.importers.importStep(str(path)).val()
    props = GProp_GProps()
    estimate = BRepGProp.VolumePropertiesGK_s(body.wrapped, props, 1.e-8, True, True, False, False)
    result["gk"] = [props.Mass(), estimate]
    result["integral_error"] = abs(props.Mass()-value)
    result["types"] = sorted(e.geomType() for e in body.Edges())
    result["geometry"] = (estimate >= 0 and result["valid"] and result["faces"] == 7
                          and result["solids"] == result["shells"] == 1
                          and result["types"].count("BSPLINE") == 4
                          and result["types"].count("CIRCLE") == 1
                          and result["integral_error"] < 1e-5
                          and max(q["maximum"] for q in result["boundary"]) < 1e-6)
    return result


def readings(lines):
    assert not any("fallback=" in line for line in lines)
    assert all(q == "faces=7" for q in lines if q.startswith("faces="))
    state, *rows = [parse(q) for q in lines if q.startswith(("nodes=", "k="))]
    assert len(rows) == 8 and {(r["k"], r["h"]) for r in rows} == {
        (k, h) for k in range(4) for h in (.0005, .00025)}
    cols = [("adjoint", "rev", "fwd"), ("projection", "rev", "fd"), ("volume", "dv", "vol_fd"),
            ("second", "d2", "acc_fd"), ("jvp", "dv", "d1"), ("fresh", "dv", "fresh_fd")]
    errors = {key: max(abs(r[a]-r[b]) for r in rows) for key, a, b in cols}
    for key in ["velocity", "acceleration"]:
        errors[key] = max(r[key] for r in rows)
    return dict(state=state, errors=errors, changed=sum(not r["same"] for r in rows), rows=rows)


def main(number):
    report = dict(ocp=OCP.__version__, cadquery=cq.__version__, cases=[],
                  fallback=text("bore154.log").splitlines()[:2],
                  controls={i: readings(text(f"bore{i}.log").splitlines()) for i in (155, 156)})
    for i, params in enumerate(CASES):
        ref, oracle = reference(*params)
        runs = []
        for n in (24, 128):
            tag = f"bore{number}_{i}_{n}"
            row = readings(text(f"trim/{tag}.log").splitlines())
            step = step_check(ref, ROOT/(tag+".step"), oracle["value"])
            row.update(n=n, step=step)
            for key, field, obs in [("analytic", "dv", "gradient"), ("curvature", "d2", "diagonal")]:
                row["errors"][key] = max(abs(r[field]-oracle[obs][r["k"]]) for r in row["rows"])
            print(i, n, row["changed"], step["geometry"], step["integral_error"], row["errors"], flush=True)
            runs.append(row)
        report["cases"].append(dict(params=params, reference=oracle, runs=runs))
    (OUT/f"bore{number}.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
