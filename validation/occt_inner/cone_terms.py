"""Separate opening-wall and planar contributions to a tapered pocket."""
import json
from pathlib import Path

import numpy as np

OUT = Path("docs/results/occt_inner/fixtures")


def parts(x, across, count, mode):
    # Use a right-handed frame with z along the expanding cone axis.
    a,b,H,u,v,w,d,k = x[:8]
    if a>b:
        a,b = b,a
        v,w = -v-d,H-w-k
    slope = (b-a)/H
    h0,h1 = a/slope,b/slope
    low,high = w+h0,w+h0+k
    along = across//4
    def points(yy,zz):
        return np.stack([np.sqrt((slope*zz)**2-yy**2),yy,zz],axis=-1)
    yy = np.linspace(v,v+d,across+1)
    hh = np.linspace(low,high,along+1)
    bot,top = [points(yy,np.full_like(yy,z)) for z in (low,high)]
    left,right = [points(np.full_like(hh,y),hh) for y in (v,v+d)]
    # Divergence theorem on the five planar pieces. All normals face into the pocket.
    def area(q,step):
        return (np.sum(q[1:,0]+q[:-1,0])*.5/(len(q)-1)-u)*step
    planar = (u*d*k+low*area(bot,d)-high*area(top,d)
              +v*area(left,k)-(v+d)*area(right,k))/3.
    def angle(q):
        return np.arctan2(q[:,1],q[:,0])
    l,r = min(angle(left)),max(angle(right))
    pitch = 2*np.pi/count
    phi = np.arange(np.floor(l/pitch-1e-8),np.ceil(r/pitch+1e-8)+1)*pitch
    def ring(rad,h):
        return np.stack([rad*np.cos(phi),rad*np.sin(phi),np.full_like(phi,h)],axis=-1)
    small,large = ring(a,h0),ring(b,h1)
    if mode=="zip":
        if v>0:
            bot = np.concatenate([left[:0:-1],bot])
        else:
            top = np.concatenate([left[:-1],top])
        if v+d>0:
            top = np.concatenate([top,right[-2::-1]])
        else:
            bot = np.concatenate([bot,right[1:]])
    def triangles(a,b,c):
        return np.stack(np.broadcast_arrays(a,b,c),axis=1)
    def strip(A,B):
        A0,B0 = angle(A),angle(B)
        am,bm = A0[:-1]+A0[1:],B0[:-1]+B0[1:]
        return np.concatenate([triangles(A[:-1],A[1:],B[np.searchsorted(bm,am)]),
            triangles(A[np.searchsorted(am,bm,side="right")],B[1:],B[:-1])])
    tri = [strip(small,bot),strip(top,large),
        triangles(small[[0,-1]],np.array([bot[0],large[-1]]),np.array([large[0],bot[-1]]))]
    if mode=="fan":
        tri += [triangles(left[1:],large[0] if v<0 else small[0],left[:-1]),
                triangles(right[:-1],large[-1] if v+d>0 else small[-1],right[1:])]
        tri[2][0,1] = left[0 if v<0 else -1]
        tri[2][1,2] = right[0 if v+d>0 else -1]
    A,B,C = np.concatenate(tri).transpose(1,0,2)
    normals = np.cross(B-A,C-A)
    radial = np.sum(normals[:,:2]*(A+B+C)[:,:2],axis=1)
    wall = np.einsum("ij,ij->",A,normals)/6.
    return np.array([planar,wall]),int(sum(radial<=0))


def run():
    controls = json.loads((OUT/"comb240.json").read_bytes())["rows"]
    rows = []
    for q in controls:
        if q["op"]!="pocket" or q["count"]!=96:
            continue
        x = np.array(q["x"])
        keys = [4,5,6,7]
        ref = np.array(q["reference"]["gradient"][-1]["jac"])[keys,1]
        for steps in (64,256):
            for n in (96,384,768,1536,3072,6144,12288):
                for mode in ("fan","zip"):
                    base,invalid = parts(x,steps,n,mode)
                    jac = []
                    for e in np.eye(len(x))[keys]*5e-5:
                        a,b = [parts(x+sign*e,steps,n,mode)[0] for sign in [1,-1]]
                        jac.append((a-b)/1e-4)
                    jac = np.array(jac)
                    g = jac.sum(axis=1)
                    error = abs(g-ref)/np.maximum(1.,abs(g))
                    agree = max(abs(g-np.array(q["mesh"]["grad"])[keys]))
                    if steps==64 and n==96 and mode=="fan":
                        print("baseline",x[0],agree,g,ref,jac[:,1])
                        assert agree<1e-5
                    rows.append(dict(x=x.tolist(),steps=steps,n=n,mode=mode,invalid=invalid,
                        components=base.tolist(),columns=jac.tolist(),reference=ref.tolist(),
                        derivatives=g.tolist(),scaled=error.tolist()))
    data = dict(components=["planar","conical"],parameters=["side","floor","width","rise"],rows=rows)
    (OUT/"wall_terms241.json").write_text(json.dumps(data,allow_nan=False,indent=2)+"\n")
    for mode in ("fan","zip"):
        for n in sorted({r["n"] for r in rows}):
            subset = [r for r in rows if r["mode"]==mode and r["n"]==n]
            print(mode,n,sum(r["invalid"] for r in subset),
                  ["%.3g"%max(r["scaled"]) for r in subset])


if __name__=="__main__":
    run()
