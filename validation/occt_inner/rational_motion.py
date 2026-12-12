"""OCCT NURBS motion, integral derivatives, and vertical ray recovery."""
import hashlib
import json
from pathlib import Path
import subprocess

import cadquery as cq
import numpy as np
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.Geom import Geom_Line
from OCP.GeomAPI import GeomAPI_IntCS
from OCP.gp import gp_Dir, gp_Lin, gp_Pnt, gp_Vec
from scipy.optimize import least_squares

from fixture_summary import text
from knot_motion import XY, TEST, tight
from patch_second import distances, parse
from rational_reference import weighted, OUT

ROOT = Path("target/occt_inner/rational130")
EXE = ROOT/"measure.exe"


def roof(multi, t=0., params=None):
    n = 5 if multi else 4
    a,b,dz = params if params is not None else (1.7+.6*t-.1*t*t, .6-.4*t+.23*t*t, .7*t-.2*t*t)
    weights = {(1,1):a, (1,2):b, (2,1):1.3+.2*t+.15*t*t}
    def pole(i,j):
        z = .4*(i+j) if 0<i<n-1 and 0<j<n-1 else 0.
        return (i*12./(n-1),j*10./(n-1),8.+z+(dz if (i,j)==(2,1) else 0.),weights.get((i,j),1.))
    u = [0.,.41+.2*t+.04*t*t,1.] if multi else [0.,1.]
    v = [0.,.62-.16*t+.06*t*t,1.] if multi else [0.,1.]
    return weighted([[pole(i,j) for j in range(n)] for i in range(n)],u,v,3,3)


def solid(multi):
    base = cq.Solid.makeBox(12., 10., 8.)
    f = cq.Face(BRepBuilderAPI_MakeFace(roof(multi), 1e-8).Face())
    sides = [s for s in base.Faces() if s.Center().z < 7.99]
    return cq.Solid.makeSolid(cq.Shell.makeShell(sides+[f]))


def integral(multi,t,order):
    s = roof(multi,t)
    def rule(k):
        q,w = np.polynomial.legendre.leggauss(order)
        spans = [(0.,k),(k,1.)] if multi else [(0.,1.)]
        return [(.5*(a+b+(b-a)*z), .5*(b-a)*f) for a,b in spans for z,f in zip(q,w)]
    terms = []
    p,du,dv = gp_Pnt(),gp_Vec(),gp_Vec()
    for u,wu in rule(.41+.2*t+.04*t*t):
        for v,wv in rule(.62-.16*t+.06*t*t):
            s.D1(u,v,p,du,dv)
            jac = du.Crossed(dv).Z()
            assert jac>0.
            terms.append(p.Z()*jac*wu*wv)
    return float(np.sum(terms))


def derivative(multi,h,order):
    values = [integral(multi,k*h,order) for k in [-2,-1,0,1,2]]
    a,b,c,d,e = values
    estimates = np.array([c,(a-8*b+8*d-e)/(12*h),(-a+16*b-30*c+16*d-e)/(12*h*h)])
    return dict(h=h, order=order, samples=values, estimates=estimates)


def compare(multi):
    path = ROOT/f"roof_{str(multi).lower()}.step"
    ref = solid(multi)
    actual = cq.importers.importStep(str(path)).val()
    assert all(s.isValid() and len(s.Solids())==len(s.Shells())==1 for s in (actual,ref))
    probes = [derivative(multi,h,n) for h in [.01,.005] for n in [16,24]]
    masses = [tight(s) for s in [ref, actual]]
    boundary = [distances(a,b) for a,b in [(ref,actual),(actual,ref)]]
    cuts = [ref.cut(actual).Volume(), actual.cut(ref).Volume()]
    exact = probes[-1]["estimates"]
    print(multi, masses, [p["estimates"] for p in probes], cuts, max(map(max,boundary)))
    assert max(max(abs(p["estimates"]-exact)) for p in probes) < 1.e-6
    assert max(abs(v[0]/exact[0]-1) for v in masses)<1.e-8
    assert max(map(max,boundary))<1.e-7 and max(map(abs,cuts))<1.e-7
    return dict(multi=multi, valid=actual.isValid(), solids=len(actual.Solids()), shells=len(actual.Shells()),
                probes=probes, volumes=masses, boundary=boundary, cuts=cuts,
                file=path.name, sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def measure(x, coords=XY):
    s = roof(False, params=x)
    result = []
    for a,b in coords:
        ray = Geom_Line(gp_Lin(gp_Pnt(a,b,0), gp_Dir(0,0,1)))
        hit = GeomAPI_IntCS(ray, s)
        assert hit.IsDone() and hit.NbPoints() == 1
        result.append(hit.Point(1).Z())
    return np.array(result)


def trial(x,coords=XY):
    args = [EXE,*map(str,x),*map(str,np.ravel(coords))]
    data = np.array(json.loads(subprocess.check_output(args)))
    return data[:,0], data[:,1:]


def fit(y, start):
    history = []
    def residual(x):
        z,j = trial(x)
        history.append(dict(x=x.copy(), jac=j, values=z))
        return z-y
    def gradient(x):
        assert np.array_equal(history[-1]["x"],x)
        return history[-1]["jac"]
    ans = least_squares(residual, start, jac=gradient, max_nfev=100,
                        bounds=([.15,.15,-2.],[3.,3.,2.]), xtol=1e-13, gtol=1e-13, ftol=1e-13)
    return dict(success=bool(ans.success), history=history, result=ans.x, residual=ans.fun,
                held_out=trial(ans.x,TEST)[0], condition=np.linalg.cond(ans.jac))


def recover(truth):
    y = measure(truth)
    runs = [fit(y,x) for x in [[1.,1.,0.],[2.5,.35,-.8],[.3,2.4,1.3]]]
    check = measure(truth,TEST)
    for r in runs:
        r["error"] = abs(r["result"]-truth)
        r["height_error"] = max(abs(r["held_out"]-check))
        print("fit",truth,r["result"],r["error"],r["height_error"])
        assert r["success"] and max(r["error"])<1e-7 and r["height_error"]<1e-7
    pred,jac = trial(truth)
    assert max(abs(y-pred))<1e-8
    comparisons = []
    for h in [1e-5,5e-6]:
        def central(fn):
            return np.stack([(fn(truth+d)-fn(truth-d))/(2*h) for d in h*np.eye(3)],axis=1)
        fresh, ref = central(lambda x:trial(x)[0]), central(measure)
        errors = [np.max(abs(jac-j)) for j in [fresh,ref]]
        print("height derivative",h,errors)
        assert max(errors)<1e-6
        comparisons.append(dict(h=h, fresh=fresh, ref=ref, errors=errors))
    return dict(truth=truth,y=y,holdout=check, runs=runs, jac=jac, comparisons=comparisons)


def recovery():
    return [recover(np.array(x)) for x in [[1.7,.6,0.],[.65,1.45,.8],[2.15,1.85,-.5]]]


def noisy(cases):
    rng = np.random.default_rng(73013)
    runs = []
    for case in cases:
        noise = rng.standard_normal(len(XY))
        noise /= np.sqrt(np.mean(noise**2))
        for rms in [.001,.01]:
            target = case["y"] + rms*noise
            start = [1.,1.,0.]
            r = fit(target,start)
            # Independently perturb full OCCT ray intersections at each solver iterate.
            def residual(x):
                return measure(x)-target
            oracle = least_squares(residual, start, jac="3-point", bounds=([.15,.15,-2.],[3.,3.,2.]),
                                   max_nfev=100, xtol=1e-13, gtol=1e-13, ftol=1e-13)
            discrepancy = abs(oracle.x-r["result"])
            holdout = np.sqrt(np.mean((r["held_out"]-case["holdout"])**2))
            print("noise", rms, r["result"], discrepancy, holdout)
            assert r["success"] and oracle.success and max(discrepancy)<1.e-5
            runs.append(dict(truth=case["truth"], rms=rms, target=target, fit=r,
                             occt=oracle.x, occt_residual=oracle.fun, discrepancy=discrepancy,
                             parameter_error=abs(r["result"]-case["truth"]), test_rms=holdout))
    return runs


def materials(log):
    out = []
    for line in log.splitlines():
        if "multi=" not in line:
            continue
        row = parse("multi="+line.split("multi=")[1])
        def point(t):
            return np.array(roof(row["multi"],t).Value(*row["uv"]).Coord())
        for h in [.0005,.00025]:
            l,c,r = map(point,[-h,0.,h])
            errors = [np.linalg.norm(c-row["p"]),np.linalg.norm((r-l)/(2*h)-row["d"]),
                      np.linalg.norm(((r-c)+(l-c))/h**2-row["a"])]
            assert max(errors)<1.e-6
            out.append(dict(row=row,h=h,samples=[l,c,r],errors=errors))
    assert len(out)==84
    return out


def results():
    log = text("rtsix130.log")
    assert "test result: ok. 4 passed" in log
    points = materials(log)
    solids = []
    for multi in [False,True]:
        row = compare(multi)
        def records(key):
            token = key+"="+str(multi).lower()+" "
            return [parse(line.split(token)[1]) for line in log.splitlines() if token in line]
        adjoint, = records("solid")
        assert abs(adjoint["forward"]-adjoint["reverse"])<1e-8 and abs(adjoint["gauge"])<1e-8
        exact = row["probes"][-1]["estimates"]
        meshes = records("volume")
        assert [m["n"] for m in meshes]==[16,32,64,128,256,512]
        for m in meshes:
            m["relative"] = abs(m["values"]/exact-1.)
            assert m["bad"]==m["flipped"]==0
        print("relative", [m["relative"] for m in meshes])
        checks = records("check")
        assert len(checks)==2 and max(max(c["peak"]) for c in checks)<1.e-5
        row.update(meshes=meshes, adjoint=adjoint, checks=checks)
        solids.append(row)
    cases = recovery()
    return dict(samples=points, solids=solids, fits=cases, noisy=noisy(cases),
                xy=XY, held_out=TEST, executable=hashlib.sha256(EXE.read_bytes()).hexdigest())


if __name__ == "__main__":
    report = results()
    (OUT/"rational_motion130.json").write_text(json.dumps(
        report, indent=2, default=lambda a:a.tolist(), allow_nan=False)+"\n")
