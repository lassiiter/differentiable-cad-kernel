"""Independent helical tube point, normal, sensitivity and STEP probes on CPU."""

import json
from math import ceil, floor, pi

import cadquery as cq
import numpy as np
from scipy.spatial import cKDTree
import torch

from geometry import central, samples, stats, to_shell
from helix import analytic, program
from models import SCRATCH, UNITS, environment, exact, serialize
from tube import smooth

CASES = [[1., 8., 6., 12., 2.], [.8, 5., 4., 9., -1.25],
         [.45, 7., 2., -6., .72], [1., 3., 5., -4., 0.]]
SEG = 32
STEPS = [5e-6, 1e-6]
LIMITS = dict(pos=1e-8, normal=1e-8, jac_abs=1e-7, jac_rel=1e-5,
              step_mass_scaled=1e-8, step_area_rel=1e-8, step_mm=1e-6)


def surface(x, u, t):
    # Normal disk frame from radial vector and tangent; includes straight limit.
    r, radius, _, height, turns = x
    w = 2*pi*turns
    alpha = w*t
    er = np.stack([np.cos(alpha), np.sin(alpha), np.zeros_like(t)], axis=-1)
    z = np.array([0., 0., 1.])
    center = radius*er + height*t[:, None]*z
    tangent = (w*radius*np.cross(z, er) + height*z)/np.hypot(w*radius, height)
    normal = np.cos(u)[:, None]*er + np.sin(u)[:, None]*np.cross(tangent, er)
    return center+r*normal, normal, tangent


def to_analytic(points, x):
    """Upper bounds from feasible boundary points, independent of STEP parameterization."""
    r, radius, _, height, turns = x
    w = 2*pi*turns

    def path(t):
        c, s = radius*np.cos(w*t), radius*np.sin(w*t)
        pos = np.column_stack([c, s, t*height])
        vel = np.column_stack([-w*s, w*c, np.full_like(s, height)])
        acc = -w*w*np.column_stack([c, s, np.zeros_like(c)])
        return pos, vel, acc

    def dot(a, b):
        return (a*b).sum(axis=1)

    grid = np.linspace(0, 1, 1025)
    t = grid[cKDTree(path(grid)[0]).query(points)[1]]
    # Find a nearby path station, projecting the displacement onto its
    # normal disk. A suboptimal station can only increase the bound.
    for _ in range(6):
        c, v, a = path(t)
        t = np.clip(t+dot(points-c, v)/(dot(v, v)-dot(points-c, a)), 0, 1)

    def distance(station, cap):
        c, v, _ = path(station)
        tangent = v/np.linalg.norm(v, axis=1)[:, None]
        axial = dot(points-c, tangent)
        radial = np.linalg.norm(points-c-axial[:, None]*tangent, axis=1)
        return np.hypot(axial, np.maximum(radial-r, 0) if cap else radial-r)

    return stats(points, np.minimum.reduce([distance(t, False),
                 distance(np.zeros_like(t), True), distance(np.ones_like(t), True)]))


def exchange(p, x, index):
    path = p.export_step(x, SCRATCH/f"sample{index}.step")
    body = cq.importers.importStep(str(path)).val()
    valid = body.isValid() and len(body.Solids()) == len(body.Shells()) == 1
    assert valid
    truth = smooth(x)
    mass = exact(body)
    scaled = abs((mass-truth)/UNITS).max()
    area_rel = abs(body.Area()/analytic(x)["area"]-1)
    # Incommensurate with the tessellation and panel grids. Include both
    # end rings as well as disk interiors and the full lateral surface.
    u, t = np.meshgrid(2*pi*(np.arange(11)+.27)/11, np.linspace(0, 1, 23))
    pts = surface(x, u.ravel(), t.ravel())[0]
    inner = x.copy()
    inner[0] *= .61
    ends = surface(inner, u[[0, -1]].ravel(), t[[0, -1]].ravel())[0]
    distance = to_shell(np.vstack([pts, ends]), body)
    reverse = to_analytic(samples(body), x)
    return dict(valid=valid, faces=len(body.Faces()), edges=len(body.Edges()),
                spline_curves=path.read_text().count("B_SPLINE_CURVE_WITH_KNOTS("),
                moments=mass, smooth=truth, scaled=scaled, area_rel=area_rel,
                distance=distance, reverse=reverse, ok=bool(scaled <= LIMITS["step_mass_scaled"]
                    and area_rel <= LIMITS["step_area_rel"]
                    and max(distance["max_mm"], reverse["max_mm"]) <= LIMITS["step_mm"]))


def trial(index, x):
    p = program(x, 6, 16)
    step = exchange(p, x, index)
    theta = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    v, f, n, af, _, meta = p.forward_with_normals(
        theta, circle_segments=SEG, mesh_dtype=torch.float64, retain_handle=True)
    # Use only the advertised lattice to predict points. Correspondence
    # is established once at the base, then held through the stencil.
    panels = floor(8*abs(x[-1])+.5)+1
    count = panels*max(ceil(16/panels), SEG//8)
    u, t = np.meshgrid(2*pi*np.arange(SEG)/SEG, np.linspace(0, 1, count+1))
    u, t = u.ravel(), t.ravel()
    pts = surface(x, u, t)[0]
    dist, idx = cKDTree(pts).query(v.detach().numpy())
    assert len(np.unique(idx)) == len(pts) == len(v)
    corner = np.full(len(n), -1, dtype=int)
    corner[af.numpy()] = f.numpy()
    assert np.all(corner >= 0) and np.array_equal(corner[af.numpy()], f.numpy())
    u, t = u[idx], t[idx]
    # Identify caps by their planar triangle's position on the path.
    flags = np.zeros(len(n))
    for end, sign in [(0, -1), (1, 1)]:
        cap = np.all(t[f.numpy()] == end, axis=1)
        flags[af.numpy()[cap]] = sign
        assert (flags == sign).sum() == SEG

    def predicted(z):
        points, normals, tangent = surface(z, u, t)
        return points, np.where(flags[:, None] == 0, normals[corner],
                                flags[:, None]*tangent[corner])

    normal_err = np.linalg.norm(n.detach().numpy()-predicted(x)[1], axis=1).max()
    rng = np.random.default_rng(724+index)
    weights = [rng.normal(size=a.shape)/np.sqrt(len(a)) for a in (v, n)]
    jac = np.stack([torch.autograd.grad((a*torch.from_numpy(w)).sum(), theta,
                                       retain_graph=True)[0].numpy()
                    for a, w in zip((v, n), weights)])
    checks = []
    for mode in ("analytic", "frozen"):
        def objective(z):
            if mode == "analytic":
                arrays = predicted(z)
            else:
                arrays = [np.frombuffer(fn(z.tolist()), np.float64).reshape(-1, 3)
                          for fn in (meta.handle.evaluate_frozen_f64_bytes,
                                     meta.handle.evaluate_frozen_normals_f64_bytes)]
            return np.array([(a*w).sum() for a, w in zip(arrays, weights)])
        for h in STEPS:
            fd = central(objective, x, h)
            ratio = abs(jac-fd)/(LIMITS["jac_abs"]+LIMITS["jac_rel"]*abs(fd))
            checks.append(dict(mode=mode, h=h, fd=fd, max_ratio=ratio.max(),
                               ok=bool((ratio <= 1).all())))
    return dict(x=x, step=step, vertices=len(v), corners=len(n), position_mm=max(dist),
                normal_error=normal_err, jac=jac, checks=checks,
                ok=bool(step["ok"] and max(dist) <= LIMITS["pos"] and normal_err <= LIMITS["normal"]
                        and all(c["ok"] for c in checks)))


if __name__ == "__main__":
    SCRATCH.mkdir(exist_ok=True, parents=True)
    data = dict(environment=environment(), segments=SEG, units=UNITS, limits=LIMITS,
                parameters=["r", "R", "pitch", "height", "turns"], losses=["position", "normal"],
                cases=[])
    for i, values in enumerate(CASES):
        row = trial(i, np.array(values))
        data["cases"].append(row)
        print(i, row["ok"], row["position_mm"], row["normal_error"],
              row["step"]["distance"]["max_mm"], max(c["max_ratio"] for c in row["checks"]))
        (SCRATCH/"helix_samples.json").write_text(json.dumps(
            data, indent=2, default=serialize, allow_nan=False)+"\n", encoding="utf8")
    assert all(r["ok"] for r in data["cases"])
