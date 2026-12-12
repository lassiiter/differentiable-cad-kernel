"""Repeat the OCCT-only recovery with a fixed, wider derivative step."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import least_squares
from models import environment,serialize
from rim_fit import observe,BOUNDS,SCALE,LIMIT

STEP = .02


def solve(start,target):
    calls = []
    rejected = []
    def residual(x):
        y = observe(x)
        calls.append(dict(x=x,y=y))
        return (y-target)/SCALE

    def jac(x):
        def column(i):
            for h in (STEP,STEP/2,STEP/4):
                e = h*np.eye(2)[i]
                try:
                    return (residual(x+e)-residual(x-e))/(2*h)
                except AssertionError:
                    rejected.append(dict(x=x,i=i,h=h))
            raise ValueError("no valid OCCT pair")
        return np.stack([column(i) for i in range(2)],axis=1)

    result = least_squares(residual,start,jac=jac,bounds=BOUNDS,ftol=1e-12,
                           gtol=1e-12,xtol=1e-12,x_scale="jac",max_nfev=35)
    return dict(start=start,rejected=rejected,observations=target,trace=calls,prediction=result.x,nfev=result.nfev,
                status=result.message,success=result.success,residual=result.fun)


if __name__=="__main__":
    src,dest = map(Path,sys.argv[1:3])
    original = json.loads(src.read_text())
    data = dict(environment=environment(),bounds=BOUNDS,scale=SCALE,limit=LIMIT,step=STEP,cases=[])
    for old in original["cases"]:
        if old["n"]!=0:
            continue
        try:
            row = solve(old["start"],old["observations"])
        except Exception as exc:
            data["cases"].append(dict(start=old["start"],observations=old["observations"],ok=False,exception=repr(exc)))
            dest.write_text(json.dumps(data,default=serialize,indent=2,allow_nan=False)+"\n")
            continue
        row["withheld"] = old["withheld"]
        row["error"] = abs(row["prediction"]-old["withheld"])
        row["ok"] = row["success"] and np.all(row["error"]<LIMIT)
        print(row["ok"],row["nfev"],row["error"])
        data["cases"].append(row)
        dest.write_text(json.dumps(data,default=serialize,indent=2,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))
