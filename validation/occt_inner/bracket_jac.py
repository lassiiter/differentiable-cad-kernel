"""Compare mesh moment Jacobians with fresh central differences and OCCT."""
import json
import sys

import numpy as np
from bracket_fit import OUT, SCALE, TRUTHS, STARTS, attempt, compile_model, environment, evaluate, measure, serialize

SEED = 741902


def extra():
    rng = np.random.default_rng(SEED)
    return rng.uniform([49.,12.,6.,-1.75],[73.,48.,10.5,1.75],size=(12,4)).tolist()


def test(x,count,refs):
    p = compile_model(STARTS[0])
    pred,jac = evaluate(p,x,count)
    rows = []
    for ref in refs:
        h = ref["h"]
        values = np.array([[evaluate(p,x+s*d,count)[0] for s in (1,-1)]
                           for d in np.eye(len(x))*h])
        fd = ((values[:,0]-values[:,1])/(2*h)).T
        # Compare each column in the same units as the solver.
        def error(a):
            scale = np.maximum(1.,np.linalg.norm(a/SCALE[:,None],axis=0))
            return np.linalg.norm((jac-a)/SCALE[:,None],axis=0)/scale
        rows.append(dict(h=h,values=values,fd=fd,fresh=error(fd),occt=error(ref["fd"])))
    fresh = max(max(r["fresh"]) for r in rows)
    occt = max(max(r["occt"]) for r in rows)
    return dict(pred=pred,jac=jac,checks=rows,fresh=fresh,occt=occt,ok=fresh<1e-6 and occt<.001)


def run(n):
    rows = []
    for q in TRUTHS+extra():
        x = np.array(q)
        refs = []
        for h in (1e-4,5e-5):
            obs = np.array([[measure(x+s*d)[1] for s in (1,-1)] for d in np.eye(len(x))*h])
            refs.append(dict(h=h,obs=obs,fd=((obs[:,0]-obs[:,1])/(2*h)).T))
        for count in (320,512):
            r = attempt(lambda:test(x,count,refs))
            print(x[0],count,r.get("fresh"),r.get("occt"),r.get("exception"),flush=True)
            rows.append(dict(x=x,segments=count,refs=refs,**r))
        data = dict(rows=rows,environment=environment(),seed=SEED,scales=SCALE)
        (OUT/f"bracket_jac{n}.json").write_text(json.dumps(data,indent=2,allow_nan=False,
                                                         default=serialize)+"\n")
    return all(r["ok"] for r in rows)


if __name__=="__main__":
    raise SystemExit(int(not run(sys.argv[1])))
