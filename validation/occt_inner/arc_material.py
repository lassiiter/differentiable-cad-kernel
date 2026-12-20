"""Bidirectional STEP distances, material points and split normals for scalloped blends."""
from collections import Counter
import json
import math
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
import torch

from arc_blend import CENTERS, ENDS, POINTS, reference
from arc_sections import sections
from models import environment, SCRATCH, serialize
from operations import attempt, step_check, mesh_check

SEG = 32
SEED = 922
AXIS = np.array([1., -2., 3.])
LIMITS = dict(atol=1e-7, rtol=1e-5, position_mm=1e-8, normal=1e-8, distance_mm=1e-6)


def build(x):
    m = solidgrad.Model()
    h, r, angle = [m.param(k, float(v)) for k, v in zip(["height", "round", "pose"], x)]
    sk = m.sketch().move_to(*POINTS[0])
    for b, c in zip(ENDS, CENTERS):
        sk = sk.arc_to(*b, center=tuple(c))
    return m.compile(sk.extrude(h).fillet(r).rotate_axis(tuple(AXIS), angle))


def section_grid(x):
    # Use the builder's sampling density, with positions and normals from
    # the independent section model. Match one-to-one after rigid motion.
    h, r, angle = x
    points, normals = [], []
    for center, size, w, start in sections(h, r)["arcs"]:
        count = max(4, math.ceil(abs(w)*384/math.tau))
        a = math.atan2(start[1], start[0])+w*np.arange(count)/count
        radial = np.column_stack((np.cos(a), np.sin(a)))
        outward = np.sign(w)*radial
        wall = center+size*radial
        # Ends of an open cylinder strip have no middle row.
        points.append(np.column_stack((wall[1:], np.full(count-1, h/2))))
        normals.append(np.column_stack((outward[1:], np.zeros(count-1))))
        for t in np.linspace(0., np.pi/2, SEG//4+1):
            xy = wall-outward*r*(1.-np.cos(t))
            z = r*(1.-np.sin(t))
            for sign in (-1, 1):
                points.append(np.column_stack((xy, np.full(count, z if sign < 0 else h-z))))
                normals.append(np.column_stack((outward*np.cos(t), np.full(count, sign*np.sin(t)))))
    rot = Rotation.from_rotvec(AXIS/np.linalg.norm(AXIS)*np.radians(angle))
    return rot.apply(np.vstack(points)), rot.apply(np.vstack(normals))


def boundary(a, b):
    # Distance to the shell, including points that fall inside the volume.
    shell = b.Shells()[0]
    pts = [v.Center() for v in a.Vertices()]
    pts.extend(e.positionAt(fraction) for e in a.Edges() for fraction in [.25, .5, .75])
    errors = [cq.Vertex.makeVertex(*p.toTuple()).distance(shell) for p in pts]
    return dict(samples=len(pts), max_mm=max(errors), worst=pts[np.argmax(errors)].toTuple())


def differential(p, x, grid=section_grid):
    def native(z):
        return p.forward_with_normals(z, circle_segments=SEG, height_segments=2,
                                      retain_handle=True, mesh_dtype=torch.float64)

    t = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    v, f, n, af, _, meta = native(t)
    a, b = grid(x)
    err, idx = cKDTree(a).query(v.detach().numpy())
    report = dict(vertices=len(v), analytic=len(a), unique=len(np.unique(idx)), corners=len(n),
                  max_mm=err.max(), ok=False)
    if len(a) != len(v) or len(np.unique(idx)) != len(a):
        return report
    corner = np.full(len(n), -1)
    corner[af.numpy()] = f.numpy()
    assert np.all(corner >= 0) and np.array_equal(corner[af.numpy()], f.numpy())
    norm_error = np.linalg.norm(n.detach().numpy()-b[idx[corner]], axis=1).max()
    rng = np.random.default_rng(SEED)
    weights = [rng.normal(size=q.shape)/np.sqrt(len(q)) for q in [v, n]]
    jac = np.stack([torch.autograd.grad((q*torch.tensor(w)).sum(), t, retain_graph=True)[0].numpy()
                    for q, w in zip([v, n], weights)])
    report.update(max_normal=norm_error, jac=jac, checks=[])
    handle = meta.handle

    def sample(z):
        pos, normal = grid(z)
        vv, ff, nn, aa, *_ = native(torch.tensor(z, dtype=torch.float64))
        distance, ids = cKDTree(vv.numpy()).query(pos[idx])
        assert distance.max() < LIMITS["position_mm"] and len(np.unique(ids)) == len(v)
        # All surfaces are tangent. Reconstruct a normal per position
        # only after checking every split normal in the fresh build.
        inverse = np.argsort(ids)
        check = normal[idx[inverse[ff.numpy()]]]
        nn = nn.numpy()[aa.numpy()]
        assert np.linalg.norm(check-nn, axis=2).max() < LIMITS["normal"]
        directions = np.empty_like(vv.numpy())
        directions[ff.numpy()] = nn
        def dot(pair):
            return np.array([(value*w).sum() for value, w in zip(pair, weights)])
        buffers = [handle.evaluate_frozen_f64_bytes, handle.evaluate_frozen_normals_f64_bytes]
        return dict(x=z, analytic=dot([pos[idx], normal[idx[corner]]]),
                    fresh=dot([vv.numpy()[ids], directions[ids[corner]]]),
                    frozen=dot([np.frombuffer(fn(z.tolist()), np.float64).reshape(-1, 3)
                                for fn in buffers]), same_indices=torch.equal(ff, f))

    for h in [1e-5, 5e-6]:
        for k, d in enumerate(h*np.eye(len(x))):
            left, right = sample(x-d), sample(x+d)
            fd = {key: (right[key]-left[key])/(2*h) for key in ["analytic", "fresh", "frozen"]}
            error = {key: abs(val-jac[:, k]) for key, val in fd.items()}
            ratio = max(np.max(error[key]/(LIMITS["atol"]+LIMITS["rtol"]*abs(val)))
                        for key, val in fd.items())
            report["checks"].append(dict(h=h, k=k, left=left, right=right, fd=fd,
                                         abs_error=error, ratio=ratio, ok=ratio<=1))
    report["ok"] = (report["max_mm"] < LIMITS["position_mm"] and norm_error < LIMITS["normal"]
                    and all(c["ok"] for c in report["checks"]))
    return report


def run(x):
    p = build(x)
    ref = reference(x[:2]).rotate((0, 0, 0), tuple(AXIS), float(x[2]))
    path = SCRATCH/"arc_pose.step"
    row = dict(x=x, mesh=attempt(lambda: mesh_check(p, x, ref)),
               step=attempt(lambda: step_check(p, x, path, ref)))
    if row["step"]["ok"]:
        out = cq.importers.importStep(str(path)).val()
        errors = [boundary(out, ref), boundary(ref, out)]
        row["boundary"] = dict(to_ref=errors[0], from_ref=errors[1],
                               surfaces=Counter(f.geomType() for f in out.Faces()),
                               edges=Counter(e.geomType() for e in out.Edges()),
                               ok=max(q["max_mm"] for q in errors) < LIMITS["distance_mm"])
    row["fields"] = attempt(lambda: differential(p, x))
    row["ok"] = all(row.get(k, {}).get("ok") for k in ["mesh", "step", "boundary", "fields"])
    return row


if __name__ == "__main__":
    output = Path(sys.argv[1])
    data = dict(environment=environment(), limits=LIMITS, seed=SEED, field_segments=SEG,
                mesh_segments=128, parameters=["height", "radius", "rotation_deg"], cases=[])
    for x in [[18., 4., 0.], [14., 2., 29.], [26., 5., -51.]]:
        row = attempt(lambda: run(np.array(x)))
        print(x, row["ok"], row.get("exception", ""),
              {k: (v.get("ok"), v.get("exception", "")) for k, v in row.items()
               if isinstance(v, dict)}, flush=True)
        data["cases"].append(row)
        output.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"])))
