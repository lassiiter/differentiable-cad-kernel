"""Independent material grid on the sides and corners of rectangular openings."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial.transform import Rotation

from bore_fields import AXIS, check_grid, LIMIT, N, SEED
from models import environment, serialize
from openings import program, X
from operations import attempt


def dimensions(kind, z):
    h, w, l, x, y, r, angle = z
    yield w, l, x, y
    if kind == "pair":
        yield 8., 12., 10., -2.


def rotation(z):
    return Rotation.from_rotvec(AXIS/np.linalg.norm(AXIS)*np.radians(z[-1]))


def grid(kind, z):
    h, _, _, _, _, r, angle = z
    positions, normals = [], []
    for w,l,x,y in dimensions(kind,z):
        a,b = w/2-r,l/2-r
        phi = np.linspace(0.,np.pi/2,97)
        for sx,sy in [(1,1),(-1,1),(-1,-1),(1,-1)]:
            unit = np.column_stack((sx*np.cos(phi), sy*np.sin(phi)))
            center = np.array([x+sx*a,y+sy*b])
            positions.extend(np.column_stack((center+r*unit[1:-1],np.full(95,h/2))))
            normals.extend(np.column_stack((-unit[1:-1],np.zeros(95))))
            for i,u in enumerate(np.linspace(0.,np.pi/2,N//4+1)):
                c,s = np.cos(u),np.sin(u)
                xy = center+r*(2-c)*unit
                for side,level in [(-1,r*(1-s)),(1,h-r*(1-s))]:
                    positions.extend(np.column_stack((xy,np.full(len(unit),level))))
                    normals.extend(np.column_stack((-c*unit,np.full(len(unit),side*s))))
                    if 0<i<N//4:
                        # One midpoint on each of the four straight rails.
                        dx,dy = (sx,0) if sx==sy else (0,sy)
                        positions.append([x+dx*(a+r*(2-c)), y+dy*(b+r*(2-c)), level])
                        normals.append([-c*dx,-c*dy,side*s])
    rot = rotation(z)
    return rot.apply(positions),rot.apply(normals)


def check(kind, x, first):
    def select(z,vertices):
        v = rotation(z).inv().apply(vertices)
        near = np.zeros(len(v),dtype=bool)
        for w,l,cx,cy in dimensions(kind,z):
            near |= (abs(v[:,0]-cx)<w/2+z[5]+1e-7) & (abs(v[:,1]-cy)<l/2+z[5]+1e-7)
        return near
    return check_grid(program(kind,x,rotate_first=first),x,lambda z: grid(kind,z),select)


if __name__=="__main__":
    dest = Path(sys.argv[1])
    data = dict(environment=environment(), segments=N, seed=SEED, limit=LIMIT, axis=AXIS, cases=[])
    for kind in ["rectangle","boolean","pair"]:
        for first in [False,True]:
            x = np.append(X,31.)
            row = attempt(lambda:check(kind,x,first))
            row.update(kind=kind,x=x,rotate_first=first)
            print(kind,first,row["ok"],row.get("exception",""),row.get("samples"),row.get("inside"),
                  row.get("max_mm"),row.get("max_normal"),flush=True)
            data["cases"].append(row)
            dest.write_text(json.dumps(data,indent=2,default=serialize,allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))
