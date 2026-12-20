"""Fit a bracket from OCCT moments using a fixed stock and no paired mesh points."""
import json
import sys
import numpy as np
import torch
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

from grip_gradient import OUT, attempt, cq, solidgrad, environment, serialize
from arc_material import boundary

# Fixed manufacturing dimensions, shared across every fit.
PROFILE = [(0,0),(30,0),(38,120),(34,120),(26,4),(0,4)]
NAMES = ("extent","low","depth","offset")
STARTS = [[50.,18.,10.,1.],[65.,40.,6.,-1.5]]
TRUTHS = [[56.,32.,8.,.4],[61.,23.,9.,-1.2]]
SCALE = np.array([1.,45.,12.,3.])


def outline(x,z):
    # Embed each stem partly in the known 4 mm wall.
    a = 28.+z*(1./15.)
    b = a+54./15.
    return [(a,z),(x,z),(x,z+54),(b,z+54),(b,z+48),(x-6,z+48),(x-6,z+6),(a,z+6)]


def measure(q):
    x,z,d,u = q
    stock = cq.Solid.makeCone(30,38,120).cut(cq.Solid.makeCone(26,34,116,(0,0,4)))
    arm = cq.Workplane("XZ",origin=(0,u+d/2,0)).polyline(outline(x,z)).close().extrude(d).val()
    s = stock.fuse(arm)
    assert s.isValid() and len(s.Solids())==len(s.Shells())==1
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(s.wrapped,props,1e-11)
    m = props.Mass()
    a,b,c = props.CentreOfMass().Coord()
    I = props.MatrixOfInertia().Value
    moments = [m*a,I(2,2)-I(1,1)+m*(a*a-b*b),m*a*(c-60)-I(1,3),m*a*b-I(1,2)]
    return s,np.array(moments)


def compile_model(start):
    m = solidgrad.Model()
    x,z,d,u = [m.param(k,v) for k,v in zip(NAMES,start)]
    stock = m.revolve(PROFILE)
    arm = m.extrude(outline(x,z),(0,-d,0),origin=(0,0,0),x_dir=(1,0,0),y_dir=(0,0,1))
    return m.compile(stock.union(arm.translate(0,u+d*.5,0)))


def evaluate(p,q,n):
    t = torch.tensor(q,requires_grad=True)
    v,f,_ = p(t,circle_segments=n,height_segments=2,mesh_dtype=torch.float64,retain_handle=True)
    tri = (v-torch.tensor([0.,0.,60.]))[f.long()]
    a,b,c = tri.unbind(1)
    mass = (a*torch.linalg.cross(b,c)).sum(dim=1)/6.
    x,y,z = tri.unbind(2)

    def product(r,s):
        return mass@((r*s).sum(1)+r.sum(1)*s.sum(1))/20.

    pred = torch.stack([mass@x.sum(1)/4.,product(x,x)-product(y,y),product(x,z),product(x,y)])
    jac = torch.stack([torch.autograd.grad(r,t,retain_graph=True)[0] for r in pred])
    return pred.detach().numpy(),jac.numpy()


def fit(observed,start,n):
    # The observation vector is the only target input to the solve.
    p = compile_model(start)
    q = np.array(start)
    trace = []
    for _ in range(16):
        pred,jac = evaluate(p,q,n)
        residual = (pred-observed)/SCALE
        step,_,rank,sv = np.linalg.lstsq(jac/SCALE[:,None],-residual,rcond=None)
        assert rank==4
        record = dict(q=q,pred=pred,jac=jac,step=step,singular=sv,norm=np.linalg.norm(residual),trials=[])
        trace.append(record)
        if np.linalg.norm(step)<1e-8:
            break
        for rate in (1.,.5,.25,.125,.0625):
            trial = q+rate*step
            x,z,d,u = trial
            if not (46.<x<80. and 6.<z<64. and 5.<d<12. and abs(u)<2.):
                continue
            score = np.linalg.norm((evaluate(p,trial,n)[0]-observed)/SCALE)
            record["trials"].append([rate,score])
            if score<record["norm"]:
                q = trial
                break
        else:
            break
    return dict(q=q,trace=trace,ok=trace[-1]["norm"]<.001)


def run(n):
    rows = []
    for truth in TRUTHS:
        s,obs = measure(truth)
        for start in STARTS:
            for count in [320,512]:
                item = attempt(lambda:fit(obs,start,count))
                if "q" in item:
                    q = item["q"]
                    actual,other = measure(q)
                    item.update(occt=other,error=abs(q-truth),relative=actual.Volume()/s.Volume()-1,
                                gaps=[boundary(a,b) for a,b in ((actual,s),(s,actual))])
                    item["ok"] &= max(item["error"])<.01 and max(v["max_mm"] for v in item["gaps"])<.02
                print(truth,start,count,item.get("error",item.get("exception")),item["ok"],flush=True)
                rows.append(dict(truth=truth,start=start,segments=count,target=obs,**item))
                data = dict(environment=environment(),names=NAMES,scale=SCALE,profile=PROFILE,rows=rows)
                (OUT/f"bracket_fit{n}.json").write_text(json.dumps(data,default=serialize,
                                                               indent=2,allow_nan=False)+"\n")
    return all(r["ok"] for r in rows)


if __name__=="__main__":
    raise SystemExit(int(not run(sys.argv[1])))
