"""Independent moving knot checks and recovery from physical probe heights."""
import hashlib
import json
from pathlib import Path
import subprocess

import cadquery as cq
import numpy as np
from OCP.Geom import Geom_Line
from OCP.GeomAPI import GeomAPI_IntCS
from OCP.gp import gp_Lin, gp_Dir, gp_Pnt, gp_Vec
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from scipy.optimize import least_squares

from fixture_summary import text
from patch_second import surface, parse, distances

ROOT = Path("target/occt_inner")
EXE = ROOT/"samples128.exe"
OUT = Path("docs/results/occt_inner/fixtures/knot128.json")
XY = [(x, y) for y in [1.5, 3., 6., 8.] for x in [2., 5., 7., 10.]]
TEST = [(x, y) for y in [2., 4., 7.] for x in [3., 6., 9.]]


def roof(x):
    a, b, lift = x
    def pole(i, j):
        z = .4*(i+j) if i in range(1, 4) and j in range(1, 4) else 0.
        return (3.*i, 2.5*j, 8.+z+(lift if (i, j) == (2, 1) else 0.))
    return surface([[pole(i, j) for j in range(5)] for i in range(5)],
                   [0., a, 1.], [0., b, 1.], 3, 3)


def measure(x, coords=XY):
    s = roof(x)
    result = []
    for a,b in coords:
        ray = Geom_Line(gp_Lin(gp_Pnt(a, b, 0), gp_Dir(0, 0, 1)))
        section = GeomAPI_IntCS(ray, s)
        assert section.IsDone() and section.NbPoints() == 1
        result.append(section.Point(1).Z())
    return np.array(result)


def trial(x, coords=XY, output="-"):
    args = [EXE, *map(str, x), output, *map(str, np.ravel(coords))]
    a = np.array(json.loads(subprocess.check_output(args)))
    return a[:,0], a[:,1:]


def solid(x):
    base = cq.Solid.makeBox(12., 10., 8.)
    f = cq.Face(BRepBuilderAPI_MakeFace(roof(x), 1e-8).Face())
    sides = [s for s in base.Faces() if s.Center().z < 7.99]
    return cq.Solid.makeSolid(cq.Shell.makeShell(sides+[f]))


def integrate(x):
    s = roof(x)
    def rule(t):
        q,w = np.polynomial.legendre.leggauss(4)
        return [(.5*(b+a+(b-a)*z), .5*(b-a)*k) for a,b in [(0,t),(t,1)] for z,k in zip(q,w)]
    v = 0.
    for u, a in rule(x[0]):
        for w, b in rule(x[1]):
            p, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
            s.D1(u,w,p,du,dv)
            v += p.Z()*du.Crossed(dv).Z()*a*b
    return v


def tight(body):
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    props = GProp_GProps()
    err = BRepGProp.VolumeProperties_s(body.wrapped, props, 1.e-10)
    return [props.Mass(), err]


def compare(x, path):
    y, _ = trial(x, output=path)
    a = solid(x)
    b = cq.importers.importStep(str(path)).val()
    assert all(s.isValid() and len(s.Solids()) == len(s.Shells()) == 1 for s in (a,b))
    v = integrate(x)
    adaptive = [tight(a),tight(b)]
    cuts = [a.cut(b).Volume(),b.cut(a).Volume()]
    distances_mm = [distances(a,b),distances(b,a)]
    err = max(abs(y-measure(x)))
    print(x, v, adaptive, max(map(max, distances_mm)), cuts, err)
    assert max(abs(q[0]/v-1) for q in adaptive) < 1e-8
    assert max(map(max, distances_mm)) < 1e-7 and max(map(abs, cuts)) < 1e-7 and err < 1e-8
    return dict(x=x, step_sha=hashlib.sha256(path.read_bytes()).hexdigest(), file=path.name,
                solids=len(b.Solids()), valid=b.isValid(), shells=len(b.Shells()),
                default=[a.Volume(), b.Volume()], integral=v, adaptive=adaptive,
                distances=distances_mm, cuts=cuts, height_error=err)


def solve(y, start):
    history = []
    def residual(x):
        values, jac = trial(x)
        history.append(dict(x=x.copy(), values=values, jac=jac))
        return values-y
    def derivative(x):
        assert np.array_equal(x, history[-1]["x"])
        return history[-1]["jac"]
    answer = least_squares(residual, start, jac=derivative, bounds=([.1,.1,-2.],[.9,.9,2.]),
                           xtol=1.e-13, gtol=1.e-13, ftol=1.e-13, max_nfev=60)
    return dict(solution=answer.x, history=history, residual=answer.fun, success=bool(answer.success),
                condition=np.linalg.cond(answer.jac), holdout=trial(answer.x, TEST)[0])


def case(x, index):
    y = measure(x)
    runs = [solve(y, initial) for initial in [[.25,.32,1.25],[.75,.73,-.95],[.5,.5,0.]]]
    check = measure(x, TEST)
    for r in runs:
        r["error"] = abs(r["solution"]-x)
        r["height_error"] = max(abs(r["holdout"]-check))
        print("fit", index, r["solution"], r["error"], r["height_error"])
        assert r["success"] and max(r["error"]) < 1.e-7 and r["height_error"] < 1.e-7
    return dict(x=x, heights=y, check=check, runs=runs,
                shape=compare(x, ROOT/f"knot_{index}_128.step"))


def derivatives(x):
    y, jac = trial(x)
    out = []
    for h in [1.e-5, 5.e-6]:
        def central(fn):
            return np.stack([(fn(x+d)-fn(x-d))/(2*h) for d in h*np.eye(3)],axis=1)
        fresh, ref = central(lambda x: trial(x)[0]), central(measure)
        errors = [np.max(abs(j-jac)) for j in [fresh,ref]]
        print("height Jacobian", x, h, errors)
        assert max(errors)<1e-6
        out.append(dict(h=h, fresh=fresh, occt=ref, errors=errors))
    return dict(x=x, y=y, jac=jac, probes=out)


def quadratic():
    def data(name):
        path = ROOT/f"knot_{name}128.log"
        if not path.exists() and name == "before":
            return [r["before"] for r in json.loads(OUT.read_text())["quadratic"]]
        return [parse(l.replace("Ok(", "").replace(")", "")) for l in text(path.name).splitlines()]
    rows = []
    for before, after in zip(data("before"),data("after"), strict=True):
        assert all(after[k] == before[k] for k in ("dk","dz","u","h"))
        def patch(t):
            def pole(i,j):
                z = [0., 2.+t*after["dz"], .4, 0.][i] if j==1 else 0.
                return ([0.,3.,9.,12.][i], 5*j, 8.+z)
            return surface([[pole(i,j) for j in range(3)] for i in range(4)],
                           [0.,.5+t*after["dk"],1.], [0.,1.], 2, 2)
        uv = (after["u"],.42)
        p, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
        patch(0.).D1(*uv,p,du,dv)
        n = np.array(du.Crossed(dv).Normalized().Coord())
        h = after["h"]
        a,b = [np.array(patch(t).Value(*uv).Coord()) for t in [-h,h]]
        ref = n@((b-a)/(2*h))
        errors = [abs(r["result"]-ref) for r in [before,after]]
        assert errors[1]<1.e-7 and abs(after["fd"]-after["result"])<1.e-7
        rows.append(dict(before=before, after=after, normal=n, a=a, b=b, ref=ref, errors=errors))
    assert len(rows)==12
    return rows


def cubic():
    log = text("kt128.log")
    assert "test result: ok. 3 passed" in log
    rows = []
    for line in log.splitlines():
        if "uv=[" not in line:
            continue
        r = parse("uv="+line.split("uv=")[1])
        def value(t):
            x = [.41+.2*t+.04*t*t,.62-.16*t+.06*t*t,.7*t-.2*t*t]
            return np.array(roof(x).Value(*r["uv"]).Coord())
        for h in [.0005,.00025]:
            l,p,q = map(value,[-h,0.,h])
            err = [np.linalg.norm(p-r["p"]), np.linalg.norm((q-l)/(2*h)-r["d"]),
                   np.linalg.norm(((q-p)+(l-p))/(h*h)-r["a"])]
            assert max(err)<1.e-6
            rows.append(dict(native=r, h=h, samples=[l,p,q], errors=err))
    assert len(rows)==12
    return rows, log


if __name__ == "__main__":
    q = quadratic()
    c, log = cubic()
    targets = [[.41,.62,0.],[.3,.45,.8],[.65,.35,-.5]]
    fits = [case(x,i) for i,x in enumerate(targets)]
    probes = [derivatives(np.array(x)) for x in targets]
    report = dict(quadratic=q, cubic=c, log=log, train=XY, test=TEST, fits=fits, probes=probes,
                  executable=hashlib.sha256(EXE.read_bytes()).hexdigest())
    OUT.write_text(json.dumps(report, indent=2, default=lambda x:x.tolist(),
                              allow_nan=False)+"\n", encoding="utf8")
