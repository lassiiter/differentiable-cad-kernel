"""Transport samples independently between moving polygon corner tangencies."""
import json
from pathlib import Path
import sys

import numpy as np

from bore_fields import AXIS, check_grid, LIMIT, N, SEED
from models import environment, serialize
from opening_fields import rotation
from openings import points, program, X
from operations import attempt


def corner_data(kind,z):
    _, w, l, x, y, r, _ = z
    q = np.array(points(kind,w,l,x,y))
    v = q-np.roll(q,1,axis=0)
    u = v/np.linalg.norm(v,axis=1)[:,None]
    # Shift each supporting line inward by r and solve the two equations.
    before = np.column_stack((u[:,1],-u[:,0]))
    after = np.roll(before,-1,axis=0)
    centers = np.array([p+np.linalg.solve([a,b],[-r,-r]) for p,a,b in zip(q,before,after)])
    return centers,before,after


def grid(kind,z):
    h, _, _, _, _, r, _ = z
    centers, before, after = corner_data(kind,z)
    pos, normal = [], []
    for i,(a,b) in enumerate(zip(before,after)):
        theta = np.arctan2(a[0]*b[1]-a[1]*b[0],a@b)
        count = int(np.ceil(384*theta/(2*np.pi)-1e-9))
        phi = np.linspace(0.,theta,count+1)+np.arctan2(a[1],a[0])
        unit = np.column_stack((np.cos(phi),np.sin(phi)))
        mid = (centers[i]+centers[(i+1)%len(centers)])/2
        pos.append(np.column_stack((centers[i]+unit[1:-1]*r,np.full(count-1,h/2))))
        normal.append(np.column_stack((-unit[1:-1],np.zeros(count-1))))
        for j,alpha in enumerate(np.linspace(0.,np.pi/2,N//4+1)):
            c,s = np.cos(alpha),np.sin(alpha)
            rho = r*(2-c)
            for sign,level in [(-1,r*(1-s)),(1,h-r*(1-s))]:
                pos.append(np.column_stack((centers[i]+rho*unit,np.full(len(unit),level))))
                normal.append(np.column_stack((-c*unit,np.full(len(unit),sign*s))))
                if 0<j<N//4:
                    pos.append(np.r_[mid+b*rho, level])
                    normal.append(np.r_[-c*b, sign*s])
    rot = rotation(z)
    return rot.apply(np.vstack(pos)),rot.apply(np.vstack(normal))


def check(kind,x,first):
    def select(z,v):
        q = rotation(z).inv().apply(v)
        _, w, l, x, y, r, _ = z
        return (abs(q[:,0]-x)<w/2+r+1e-7)&(abs(q[:,1]-y)<l/2+r+1e-7)
    return check_grid(program(kind,x,rotate_first=first),x,lambda z: grid(kind,z),select)


if __name__=="__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(), segments=N, seed=SEED, limit=LIMIT, axis=AXIS, cases=[])
    for kind in ["triangle","pentagon","skew"]:
        for first in [False,True]:
            x = np.append(X,-23.)
            row = attempt(lambda:check(kind,x,first))
            row.update(kind=kind,x=x,rotate_first=first)
            print(kind,first,row["ok"],row.get("exception",""),row.get("samples"),row.get("inside"),
                  row.get("max_mm"),row.get("max_normal"),flush=True)
            data["cases"].append(row)
            dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))
