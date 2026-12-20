"""Repeated Boolean operations on an already obliquely trimmed tool."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from models import SCRATCH, environment, serialize
from operations import attempt, step_check, mesh_check
from panel_array import shell
import transverse as tr
from transverse import N, LOCAL, DIRECT, SCALE, LIMIT, LIMITS, metrics, trim_fields, observe
from occt_accuracy import properties, EPS

UNITS = 100.

KEYS = tr.KEYS
BASE = [6.,4.,22.,8.,6.,.08,-.09]
CASES = dict(again=BASE,level=BASE[:5]+[0.,0.],reverse=BASE,split=BASE,
             lower=BASE,upper=BASE,through=BASE,bosses=BASE,
             core=BASE,ring=BASE,unused=BASE,triple=BASE,
             lean=[5.,-5.,24.,7.,6.,.11,-.08])
ANNULAR = ("core","ring")
W,D = tr.W,tr.D


def bounds(key,x):
    _,_,_,z,t,a,b = x
    first = (4.,18.,.10,-.10)
    second = (z,z+t,a,b)
    if key=="lower":
        second = (z,28.,a,b)
    elif key=="upper":
        second = (-6.,z+t,a,b)
    elif key=="unused":
        first,second = (4.,18.,a,b),(z,z+t,0.,0.)
    return first,second


def make(key,x,native,*,occt_scale=1.):
    assert occt_scale>0 and (not native or occt_scale==1.)
    if native:
        m = solidgrad.Model()
        x = [m.param(k,v) for k,v in zip(KEYS,x)]
    r,dx,h,*_ = x

    def block(lo,hi,a,b):
        w = W/2
        pts = [(-w,lo-w*a),(w,lo+w*a),(w,hi+w*b),(-w,hi-w*b)]
        if native:
            s = m.sketch(origin=(0,D/2,0),y_dir=(0,0,1)).move_to(*pts[0])
            for pt in pts[1:]:
                s = s.line_to(*pt)
            return s.close().extrude(D)
        poly = cq.Wire.makePolygon([(u,D/2,v) for u,v in pts],close=True)
        return cq.Solid.extrudeLinear(poly,[],(0,-D,0)).scale(occt_scale)

    if native:
        s = (m.sketch().move_to(r,0).arc_to(-r,0,center=(0,0),ccw=True)
             .arc_to(r,0,center=(0,0),ccw=True).close())
        if key in ANNULAR:
            s = s.circle_hole(0,0,.4*r)
        p = s.extrude((dx,3,h))
    else:
        def circle(radius):
            return tr.partition(cq.Wire.makeCircle(radius,(0,0,0),(0,0,1)))
        holes = [circle(.4*r)] if key in ANNULAR else []
        p = cq.Solid.extrudeLinear(circle(r),holes,(dx,3,h)).scale(occt_scale)
    outer,inner = [block(*v) for v in bounds(key,x)]
    first = (p & outer) if native else p.intersect(outer)
    if key=="triple":
        middle = block(6.,16.,.06,-.07)
        first = (first & middle) if native else first.intersect(middle)
    if key in ("through","core"):
        result = inner-first if native else inner.cut(first)
    elif key=="split":
        result = first-inner if native else first.cut(inner)
    elif key=="bosses":
        result = (first | inner) if native else first.fuse(inner)
    else:
        a,b = (inner,first) if key=="reverse" else (first,inner)
        result = (a & b) if native else a.intersect(b)
    if native:
        return m.compile(result)
    assert first.isValid() and len(first.Solids())==1
    assert result.isValid() and len(result.Solids())==(2 if key in ("split","core") else 1)
    return result


def formula(key,x):
    r,dx,h,z,t,a,b = x
    outer,inner = bounds(key,x)
    def section(lo,hi,m,n):
        z0 = h*0
        y = torch.stack([r,dx,h,z0+lo,z0+hi-lo,z0+m,z0+n])
        return tr.formula("ring" if key in ANNULAR else "clip",y)

    if key=="lower":
        return section(z,outer[1],a,outer[3])
    if key=="upper":
        return section(outer[0],z+t,outer[2],b)
    if key in ("through","core"):
        return tr.formula("hole" if key=="through" else "core",x)
    if key=="split":
        left = section(outer[0],z,outer[2],a)
        right = section(z+t,outer[1],b,outer[3])
        volume = left[0]+right[0]
        center = (left[0]*left[2:]+right[0]*right[2:])/volume
        return torch.cat([left[:2]+right[:2],center])
    if key=="bosses":
        tool = section(*outer)
        shared = section(*inner)
        blank = W*D*t
        volume = blank+tool[0]-shared[0]
        stock_area = 2*(W+D)*t+W*D*((1+a*a).sqrt()+(1+b*b).sqrt())
        center = torch.stack([(b-a)*W*W/(12*t),0*h,z+t/2+(b*b-a*a)*W*W/(24*t)])
        first = blank*center+tool[0]*tool[2:]-shared[0]*shared[2:]
        return torch.cat([volume[None],(stock_area+tool[1]-shared[1])[None],first/volume])
    return section(*inner)




def gradients(key,p,x):
    def native(t):
        return p(t,circle_segments=N,height_segments=2,mesh_dtype=torch.float64,retain_handle=True)

    def jac(y):
        return np.stack([torch.autograd.grad(v,t,retain_graph=True)[0].numpy() for v in y])

    t = torch.tensor(x,requires_grad=True)
    v,f,meta = native(t)
    mesh = metrics(v,f)
    analytic = formula(key,t)
    g = jac(mesh)
    expected = jac(analytic)
    row = dict(jac=g,expected=expected,mesh=mesh.detach().numpy(),formula=analytic.detach().numpy(),probes=[])

    def sample(z):
        a,b,_ = native(torch.tensor(z))
        buf = meta.handle.evaluate_frozen_f64_bytes(z.tolist())
        frozen = torch.tensor(np.frombuffer(buf,np.float64).reshape(-1,3))
        return dict(x=z,fresh=metrics(a,b).numpy(),frozen=metrics(frozen,f).numpy(),
                    analytic=formula(key,torch.tensor(z)).numpy(),same_faces=torch.equal(f,b))

    def relative(a,b):
        return abs(a-b)/np.maximum(abs(b),SCALE)

    cache = {}
    def central(i,e,step):
        if (i,step) not in cache:
            pair = []
            for sign in (-1,1):
                z = x+sign*step*e
                ref = make(key,z,False,occt_scale=UNITS)
                pair.append(properties(ref,UNITS)["adaptive"])
            cache[i,step] = dict(step=step,pair=pair,fd=(pair[1]-pair[0])/(2*step))
        return cache[i,step]

    for h,wide in zip(LOCAL,DIRECT):
        for i,e in enumerate(np.eye(len(x))):
            lo,hi = sample(x-h*e),sample(x+h*e)
            fd = {k:(hi[k]-lo[k])/(2*h) for k in ("fresh","frozen","analytic")}
            delta = wide if i<5 else wide/20
            fine,coarse = central(i,e,delta),central(i,e,2*delta)
            fd["occt"] = (4*fine["fd"]-coarse["fd"])/3
            rel = {k:relative(g[:,i],fd[k]) for k in ("fresh","frozen","occt")}
            rel["formula"] = relative(g[:,i],expected[:,i])
            rel["analytic_fd"] = relative(fd["analytic"],expected[:,i])
            rel["occt_fd"] = relative(fd["occt"],expected[:,i])
            # Direct OCCT differences have their own noise floor. Preserve
            # their strict reference check separately from mesh accuracy.
            ok = all(max(rel[k])<LIMIT[k] for k in ("fresh","frozen","formula","occt"))
            row["probes"].append(dict(i=i,h=h,occt_step=delta,minus=lo,plus=hi,fine=fine,coarse=coarse,
                                      fd=fd,relative=rel,ok=ok and max(rel["analytic_fd"])<LIMIT["occt_fd"],
                                      reference_ok=max(rel["occt_fd"])<LIMIT["occt_fd"]))
    row["ok"] = all(q["ok"] for q in row["probes"])
    row["reference_ok"] = all(q["reference_ok"] for q in row["probes"])
    row['ok'] &= row['reference_ok']
    return row


def normals(key,x,p):
    from transverse_normals import check_planes
    stock = -1 if key=="split" else 1
    tool = -1 if key in ("through","core") else 1
    (lo,hi,m,n),(z,end,a,b) = bounds(key,x)
    planes = [
        ("left",[-1,0,0],W/2,stock),("right",[1,0,0],W/2,stock),
        ("front",[0,-1,0],D/2,stock),("back",[0,1,0],D/2,stock),
        ("lower",[a,0,-1],-z,stock),("upper",[-b,0,1],end,stock),
        ("first_lower",[m,0,-1],-lo,tool),("first_upper",[-n,0,1],hi,tool)]
    return check_planes(p,x,planes,tool,key in ANNULAR)


def run(key,x,mode,stem):
    p = make(key,x,True)
    if mode=="normals":
        return normals(key,x,p)
    if mode=="fields":
        return trim_fields.check_model(dict(kind=key,x=x),N,"roundoff",p,KEYS,steps=LOCAL)
    if mode=="grad":
        return gradients(key,p,x)
    ref = make(key,x,False)
    path = SCRATCH/f"{stem}_{key}.step"
    target = formula(key,torch.tensor(x)).numpy()
    step = attempt(lambda:step_check(p,x,path,ref))
    mesh = attempt(lambda:mesh_check(p,x,ref))
    geometry = attempt(lambda:shell(ref,path)) if step.get("valid") else dict(ok=False)
    actual = np.r_[step["moments"][0],step["area_mm2"],step["moments"][1:4]] if step.get("valid") else None
    return dict(occt=observe(ref),formula=target,actual=actual,mesh=mesh,step=step,shell=geometry,
                ok=actual is not None and np.allclose(actual,target,atol=1e-8,rtol=1e-10)
                and all(r["ok"] for r in (step,mesh,geometry)))


if __name__=="__main__":
    import operations
    operations.SEGMENTS = N
    dest,mode = Path(sys.argv[1]),sys.argv[2]
    assert mode in ("solid","grad","fields","normals")
    data = dict(environment=environment(),mode=mode,occt_grad_units_per_mm=UNITS,eps=EPS,parameters=KEYS,segments=N,
                limits=LIMITS,grad_limits=LIMIT,scale=SCALE,field_limit=trim_fields.LIMIT,seed=trim_fields.SEED,cases={})
    if mode=="normals":
        from transverse_normals import TOL
        data["normal_limit"] = TOL
    for key in sys.argv[3:] or CASES:
        x = np.array(CASES[key])
        row = attempt(lambda:run(key,x,mode,dest.stem))
        row["x"] = x
        data["cases"][key] = row
        print(key,row["ok"],row.get("exception","")[:140],
              {k:q["ok"] for k,q in row.items() if isinstance(q,dict) and "ok" in q},
              [q.get("i",q.get("parameter")) for q in row.get("probes",[]) if not q["ok"]])
        dest.write_text(json.dumps(data,indent=2,allow_nan=False,default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"].values())))
