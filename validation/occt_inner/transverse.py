"""Sections between independently sloped stock planes through ruled circular walls."""
import json
from math import pi
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
import torch

from bore_grad import metrics, LIMIT, SCALE
from models import SCRATCH, environment, serialize
from oblique import partition
from operations import attempt, step_check, mesh_check, LIMITS
from panel_array import shell
import trim_fields

KEYS = ["radius","dx","height","base_z","depth","lower_slope","upper_slope"]
X = [6.,4.,22.,5.,10.,.14,-.17]
CASES = dict(level=X[:5]+[0.,0.], aligned=X[:5]+[.21,.21],
             clip=X,reverse=X,hole=X,bosses=X,pair=X,
             blind=[6.,4.,22.,5.,24.,.19,-.08],
             top=[5.,-6.,20.,-7.,21.,.17,-.22],
             boss=[6.,4.,22.,5.,24.,.19,-.08],
             trim=[5.,-6.,20.,-7.,21.,.17,-.22],
             core=X,island=[6.,4.,22.,5.,24.,.19,-.08],
             ring=X,negative=[5.,-4.,20.,5.,10.,-.18,.17])
CLIP = ("clip","reverse","aligned","level","negative","ring")
BORE = ("hole","blind","top","island","core")
REMOVE = ("pair","trim")
ANNULAR = ("ring","island","core")
W,D = 40.,32.
N = 320
LOCAL = (1e-5,5e-6)
DIRECT = (.01,.005)


def make(key,x,native,*,occt_scale=1.):
    assert occt_scale>0 and (not native or occt_scale==1.)
    if native:
        m = solidgrad.Model()
        x = [m.param(k,v) for k,v in zip(KEYS,x)]
    r,dx,h,z,t,a,b = x
    w = W/2
    pts = [(-w,z-w*a),(w,z+w*a),(w,z+t+w*b),(-w,z+t-w*b)]
    if native:
        profile = (m.sketch().move_to(r,0).arc_to(-r,0,center=(0,0),ccw=True)
                   .arc_to(r,0,center=(0,0),ccw=True).close())
        if key in ANNULAR:
            profile = profile.circle_hole(0,0,.4*r)
        p = profile.extrude((dx,3,h))
        s = m.sketch(origin=(0,D/2,0),y_dir=(0,0,1)).move_to(*pts[0])
        for pt in pts[1:]:
            s = s.line_to(*pt)
        stock = s.close().extrude(D)
    else:
        def circle(radius):
            return partition(cq.Wire.makeCircle(radius,(0,0,0),(0,0,1)))
        holes = [circle(.4*r)] if key in ANNULAR else []
        p = cq.Solid.extrudeLinear(circle(r),holes,(dx,3,h))
        polygon = cq.Wire.makePolygon([(u,D/2,v) for u,v in pts],close=True)
        stock = cq.Solid.extrudeLinear(polygon,[],(0,-D,0))
        assert stock.isValid() and p.isValid()
    if occt_scale!=1.:
        p,stock = p.scale(occt_scale),stock.scale(occt_scale)
    if key in CLIP:
        lhs,rhs = (stock,p) if key=="reverse" else (p,stock)
        result = (lhs & rhs) if native else lhs.intersect(rhs)
    elif key in BORE+REMOVE:
        lhs,rhs = (stock,p) if key in BORE else (p,stock)
        result = (lhs-rhs) if native else lhs.cut(rhs)
    else:
        result = (stock | p) if native else stock.fuse(p)
    if native:
        return m.compile(result)
    assert result.isValid() and len(result.Solids())==(2 if key in ("pair","core") else 1)
    return result


def formula(key,x):
    r,dx,h,z,t,a,b = x
    ri = .4*r if key in ANNULAR else 0*r
    base = pi*(r*r-ri*ri)
    variance = (r*r+ri*ri)/4
    axis = torch.stack([dx,0*h+3,h])
    # On a generator starting at (u,v,0) the cutting plane gives
    # station s = c + k*u. Ranges here exclude cap/side crossings.
    cuts = []
    limits = []
    for i,(offset,slope) in enumerate(((z,a),(z+t,b))):
        c,k = offset/(h-slope*dx),slope/(h-slope*dx)
        if c+abs(k)*r < 0 and i==0 or c-abs(k)*r > 1 and i==1:
            c,k = 0*h+i,0*h
        else:
            assert 0<c-abs(k)*r and c+abs(k)*r<1
            cuts.append(i)
        limits.append((c,k))
    (u,s),(v,q) = limits
    assert v-u > abs(q-s)*r
    # Both the rim metric and section density are even under a half
    # turn. The odd term in the lateral area thus integrates to zero.
    theta = torch.arange(512,dtype=x.dtype)*(2*pi/512)
    wall = 2*pi*(r+ri)*(h*h+(dx*theta.cos()+3*theta.sin())**2).sqrt().mean()
    cap = [base*torch.hypot(1+dx*k,h*k) for _,k in limits]
    shared = sum(cap[i] for i in cuts)
    vol = base*h*(v-u)
    area = wall*(v-u)+sum(cap)
    first = base*h*(axis*(v*v-u*u+(q*q-s*s)*variance)/2
                    +x.new_tensor([1,0,0])*(q-s)*variance)
    if key not in CLIP:
        stock_vol = W*D*t
        stock_area = 2*(W+D)*t+W*D*((1+a*a).sqrt()+(1+b*b).sqrt())
        stock_center = torch.stack([(b-a)*W**2/(12*t),0*h,z+t/2+(b*b-a*a)*W**2/(24*t)])
        tool_vol = base*h
        tool_area = 2*base+wall
        if key in BORE:
            vol,area,first = stock_vol-vol,stock_area+area-2*shared,stock_vol*stock_center-first
        elif key in REMOVE:
            vol,area,first = tool_vol-vol,tool_area-area+2*shared,tool_vol*axis/2-first
        else:
            vol,area,first = (stock_vol+tool_vol-vol,stock_area+tool_area-area,
                              stock_vol*stock_center+tool_vol*axis/2-first)
    return torch.cat([vol[None],area[None],first/vol])

def gradients(key,p,x,*,build=make,analytic_fn=formula,angle_scale=.05):
    def native(t):
        return p(t,circle_segments=N,height_segments=2,mesh_dtype=torch.float64,retain_handle=True)

    def jac(y):
        return np.stack([torch.autograd.grad(v,t,retain_graph=True)[0].numpy() for v in y])

    t = torch.tensor(x,requires_grad=True)
    v,f,meta = native(t)
    mesh = metrics(v,f)
    analytic = analytic_fn(key,t)
    g = jac(mesh)
    expected = jac(analytic)
    row = dict(jac=g,expected=expected,mesh=mesh.detach().numpy(),formula=analytic.detach().numpy(),probes=[])

    def sample(z):
        a,b,_ = native(torch.tensor(z))
        buf = meta.handle.evaluate_frozen_f64_bytes(z.tolist())
        frozen = torch.tensor(np.frombuffer(buf,np.float64).reshape(-1,3))
        return dict(x=z,fresh=metrics(a,b).numpy(),frozen=metrics(frozen,f).numpy(),
                    analytic=analytic_fn(key,torch.tensor(z)).numpy(),same_faces=torch.equal(f,b))

    def relative(a,b):
        return abs(a-b)/np.maximum(abs(b),SCALE)

    for h,wide in zip(LOCAL,DIRECT):
        for i,e in enumerate(np.eye(len(x))):
            lo,hi = sample(x-h*e),sample(x+h*e)
            fd = {k:(hi[k]-lo[k])/(2*h) for k in ("fresh","frozen","analytic")}
            delta = wide if i<5 else wide*angle_scale
            left,right = [observe(build(key,x+sign*delta*e,False)) for sign in (-1,1)]
            fd["occt"] = (right-left)/(2*delta)
            rel = {k:relative(g[:,i],fd[k]) for k in ("fresh","frozen","occt")}
            rel["formula"] = relative(g[:,i],expected[:,i])
            rel["analytic_fd"] = relative(fd["analytic"],expected[:,i])
            rel["occt_fd"] = relative(fd["occt"],expected[:,i])
            # Direct OCCT differences have their own noise floor. Preserve
            # their strict reference check separately from mesh accuracy.
            ok = all(max(rel[k])<LIMIT[k] for k in ("fresh","frozen","formula","occt"))
            row["probes"].append(dict(i=i,h=h,occt_step=delta,minus=lo,plus=hi,left=left,right=right,
                                      fd=fd,relative=rel,ok=ok and max(rel["analytic_fd"])<LIMIT["occt_fd"],
                                      reference_ok=max(rel["occt_fd"])<LIMIT["occt_fd"]))
    row["ok"] = all(q["ok"] for q in row["probes"])
    row["reference_ok"] = all(q["reference_ok"] for q in row["probes"])
    return row


def observe(ref):
    return np.array([ref.Volume(),ref.Area(),*ref.Center().toTuple()])


def run(key,x,mode,stem):
    p = make(key,x,True)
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
    assert mode in ("solid","grad","fields")
    data = dict(environment=environment(),mode=mode,parameters=KEYS,segments=N,
                limits=LIMITS,grad_limits=LIMIT,scale=SCALE,field_limit=trim_fields.LIMIT,seed=trim_fields.SEED,cases={})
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
