"""Recover height and rim radius from two independent observables."""
from pathlib import Path
from hashlib import sha256
import json
import sys
import subprocess

import numpy as np
from scipy.optimize import least_squares

from models import environment, serialize, SCRATCH
from operations import attempt
from panel_array import shell
from rim import occt, sections

BOUNDS = ([12.,1.],[28.,5.5])
STARTS = ([13.,1.4],[26.,5.3])
WITHHELD = ([18.6,3.4],[20.3,2.75])
SCALE = np.array([120000.,18000.])
LIMIT = np.array([.01,.01])


def observe(x):
    s = occt([*x,0.])
    return np.array([s.Volume(),s.Area()])


def native(exe,x,n,path=None):
    args = [exe,*map(str,x),str(n)]
    if path:
        args.append(path)
    r = subprocess.run(args,check=True,capture_output=True,text=True)
    data = np.fromstring(r.stdout,sep=" ").reshape(2,3)
    return data[:,0],data[:,1:]


def solve(exe,start,observations,n):
    trace = []
    def residual(x):
        if n:
            y,jac = native(exe,x,n)
        else:
            y,jac = observe(x),None
        trace.append(dict(x=x.copy(),y=y,jac=jac))
        return (y-observations)/SCALE

    def jac(x):
        if not np.array_equal(trace[-1]["x"],x):
            residual(x)
        return trace[-1]["jac"]/SCALE[:,None]

    fit = least_squares(residual,start,jac=jac if n else "3-point",bounds=BOUNDS,
        ftol=1e-12,gtol=1e-12,xtol=1e-12,x_scale="jac",max_nfev=35)
    x = fit.x
    row = dict(ok=fit.success,prediction=x,trace=trace,nfev=fit.nfev,status=fit.message,
               residual=fit.fun,occt=observe(x),smooth=sections([*x,0.]))
    if n:
        path = SCRATCH/"rimfit.step"
        y,j = native(exe,x,n,path)
        row["boundary"] = shell(occt([*x,0.]),path)
        row["ok"] &= row["boundary"]["ok"]
    return row


if __name__=="__main__":
    dest,exe = Path(sys.argv[1]),Path(sys.argv[2])
    data = dict(environment=environment(),exe=sha256(exe.read_bytes()).hexdigest(),
                bounds=BOUNDS,scale=SCALE,limit=LIMIT,cases=[],derivatives=[])
    for x in STARTS:
        y,j = native(exe,x,128)
        for h in (1e-4,5e-5):
            pairs = [[native(exe,x+sign*h*e,128)[0] for sign in (-1,1)] for e in np.eye(2)]
            fd = np.array([(b-a)/(2*h) for a,b in pairs]).T
            error = abs(j/fd-1)
            data["derivatives"].append(dict(x=x,step=h,pairs=pairs,y=y,jac=j,fd=fd,
                                              relative=error,ok=error.max()<1e-6))
    for withheld in WITHHELD:
        truth = sections([*withheld,0.])
        measured = observe(withheld)
        for start in STARTS:
            for source,n in (("OCCT",128),("OCCT",256),("OCCT",0),("sections",256)):
                target = measured if source=="OCCT" else truth
                row = attempt(lambda:solve(exe,start,target,n))
                row.update(start=start,withheld=withheld,observations=target,source=source,n=n)
                if "prediction" in row:
                    row["error"] = abs(row["prediction"]-withheld)
                    row["ok"] &= np.all(row["error"]<LIMIT)
                print(start,source,n,row["ok"],row.get("nfev"),row.get("error",row.get("exception","")))
                data["cases"].append(row)
                dest.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"]+data["derivatives"])))
