"""Seeded off-center cuts with independent shape derivatives and STEP controls."""
import sys
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
import torch

from cone_complements import NAMES, OUT, compile_op, controls, step
from cone_resolution import volume
from models import environment, serialize
from operations import attempt
from trim_fields import pair

SEED = 93158


def cases(n):
    rng = np.random.default_rng(SEED)
    for i in range(n):
        a = rng.uniform(8.,17.)
        b = a+rng.uniform(.35,10.)
        if i%2:
            a,b = b,a
        h = rng.uniform(22.,57.)
        w = h*rng.uniform(.12,.65)
        k = h*rng.uniform(.04,min(.3,.91-w/h))
        small = min(a+(b-a)*z/h for z in (w,w+k))
        d = small*rng.uniform(.1,.52)
        v = rng.uniform(-.7*small,.7*small-d)
        u = small*rng.uniform(.3,.62)
        assert np.hypot(u,max(abs(v),abs(v+d)))<small and max(a,b)<u+23.
        yield np.array([a,b,h,u,v,w,d,k,*rng.uniform(-180.,180.,2)])


def analytic(x):
    a,b,h,u,v,w,d,k,_,_ = x

    def section(z):
        s = z/h
        r = a+(b-a)*s
        y = np.array([v,v+d])
        reach = np.sqrt(r*r-y*y)
        angle = np.arcsin(y/r)
        area = np.diff(.5*(r*r*angle+y*reach))[0]-u*d
        dr = r*np.diff(angle)[0]
        slope = (b-a)/h
        return np.array([area,dr*(1.-s),dr*s,-dr*s*slope,-d,
                         np.diff(reach)[0],reach[1]-u])

    q,err = quad_vec(section,w,w+k,epsrel=1e-12,epsabs=1e-11)
    assert err<1e-7
    floor,top = [section(z)[0] for z in (w,w+k)]
    cut = np.r_[q[1:6],top-floor,q[6],top,0.,0.]
    stock = np.zeros(10)
    stock[:3] = np.pi/3*np.array([h*(2*a+b),h*(a+2*b),a*a+a*b+b*b])
    return h*stock[2]-q[0],stock-cut


def test(x,i,n):
    exact,gradient = analytic(x)
    refs,values = controls(x)
    assert abs(values[1][0]/exact-1)<1e-7
    p = compile_op(x,"pocket")
    exported = attempt(lambda:step(p,x,Path(f"target/occt_inner/sweep{n}.step"),refs[1],exact))
    t = torch.tensor(x,requires_grad=True)
    count = (97,192,383,512)[i%4]

    def mesh(q):
        return p(q,circle_segments=count,height_segments=2,mesh_dtype=torch.float64,retain_handle=True)

    v,f,meta = mesh(t)
    m = volume(v,f)
    g, = torch.autograd.grad(m,t)
    grad = g.numpy()
    errors = abs(gradient-grad)/np.maximum(abs(grad),1.)
    ids = f.numpy()
    edges = np.concatenate([ids[:,[j,(j+1)%3]] for j in range(3)])
    counts = np.unique(np.sort(edges,axis=1),axis=0,return_counts=True)[1]
    closed = (np.all(counts==2) and len(v)-len(counts)+len(f)==2 and
              set(map(tuple,edges))==set(map(tuple,edges[:,::-1])))
    faces = set(map(tuple,np.sort(ids,axis=1)))
    def probe(j,h):
        samples = []
        for sign in (1,-1):
            z = x+sign*h*np.eye(len(x))[j]
            points,tris,_ = mesh(torch.tensor(z))
            raw = meta.handle.evaluate_frozen_f64_bytes(z.tolist())
            replay = torch.tensor(np.frombuffer(raw,np.float64).reshape(-1,3))
            match = pair(replay.numpy(),points.numpy())
            mapped = np.argsort(match)[tris.numpy()]
            changes = len(faces-set(map(tuple,np.sort(mapped,axis=1))))
            samples.append([volume(points,tris).item(),volume(replay,f).item(),changes])
        fd = (np.array(samples[0][:2])-samples[1][:2])/(2*h)
        err = abs(grad[j]-fd)/max(abs(grad[j]),1.)
        return dict(parameter=NAMES[j],h=h,samples=samples,fd=fd,error=err,ok=max(err)<1e-6)

    probes = [attempt(lambda:probe(j,h)) for j in (4,6) for h in (1e-4,5e-5)]
    rel = m.item()/exact-1
    return dict(segments=count,vertices=len(v),triangles=len(f),closed=closed,step=exported,
                exact=exact,analytic=gradient,volume=m.item(),rel=rel,grad=grad,errors=errors,
                probes=probes,ok=exported["ok"] and closed and abs(rel)<1e-3 and
                max(errors)<1e-3 and all(q["ok"] for q in probes))


def main(n):
    rows = []
    for i,x in enumerate(cases(32)):
        r = attempt(lambda:test(x,i,n))
        rows.append(dict(x=x,**r))
        print(i,r["ok"],max(r.get("errors",[-1])),r.get("exception",""),flush=True)
        data = dict(environment=environment(),names=NAMES,seed=SEED,rows=rows)
        (OUT/f"cone_sweep{n}.json").write_text(json.dumps(data,default=serialize,allow_nan=False,
                                                         indent=2)+"\n")
    return len(rows)==32 and all(r["ok"] for r in rows)


if __name__=="__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))
