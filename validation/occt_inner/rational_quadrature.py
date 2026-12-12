"""Direct NURBS area and volume derivatives independent of tessellation."""
import hashlib
import json
import subprocess

import numpy as np
from OCP.gp import gp_Pnt, gp_Vec

from rational_motion import roof, ROOT, OUT

EXE = ROOT/"quad.exe"


def occt(multi,t,n):
    s = roof(multi,t)
    def rule(k):
        points,weights = np.polynomial.legendre.leggauss(n)
        intervals = [(0.,k),(k,1.)] if multi else [(0.,1.)]
        return [(.5*(a+b+(b-a)*x),.5*(b-a)*w) for a,b in intervals for x,w in zip(points,weights)]
    u = rule(.41+.2*t+.04*t*t)
    v = rule(.62-.16*t+.06*t*t)
    p,du,dv = gp_Pnt(),gp_Vec(),gp_Vec()
    volume, area = [], []
    for x,a in u:
        for y,b in v:
            s.D1(x,y,p,du,dv)
            cross = du.Crossed(dv)
            area.append(a*b*cross.Magnitude())
            volume.append(a*b*p.Z()*cross.Z())
    return np.array([np.sum(volume), np.sum(area)])


def stencil(multi,h,n):
    samples = [occt(multi,i*h,n) for i in [-2,-1,0,1,2]]
    a,b,c,d,e = samples
    first = ((a-e)+8*(d-b))/(12*h)
    second = (16*((b-c)+(d-c))-((a-c)+(e-c)))/(12*h*h)
    return dict(h=h, order=n, samples=samples, values=np.array([c,first,second]).T)


def run(multi):
    refs = [stencil(multi,h,n) for h in [.02,.01,.005] for n in [24,32]]
    ref = refs[3]["values"]
    checks = []
    for n in [4,8,12,16,24,32]:
        rule = np.array(np.polynomial.legendre.leggauss(n)).T.ravel()
        raw = subprocess.check_output([EXE, "multi" if multi else "single"],
                                      input=" ".join(map(str,rule)), text=True)
        native = np.array(json.loads(raw))
        error = abs(native-ref)
        checks.append(dict(order=n, values=native, abs_error=error, relative=error/abs(ref)))
    for r in refs:
        r["errors"] = abs(r["values"]-checks[-1]["values"])
    print(multi,ref,"against all references",np.max([r["errors"] for r in refs],axis=0))
    print("convergence", [q["abs_error"].max() for q in checks])
    print("last change",abs(checks[-1]["values"]-checks[-2]["values"]))
    assert np.max([r["errors"] for r in refs])<1e-6
    assert np.max(abs(checks[-1]["values"]-checks[-2]["values"]))<1e-7
    return dict(multi=multi, occt=refs, native=checks)


if __name__ == "__main__":
    data = dict(executable=hashlib.sha256(EXE.read_bytes()).hexdigest(),
                rows=[run(x) for x in [False,True]])
    (OUT/"rational_quad130.json").write_text(json.dumps(
        data,indent=2,default=lambda a:a.tolist(),allow_nan=False)+"\n")
