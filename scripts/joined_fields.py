"""Read the accepted joined-bore buffers and test each material direction."""

from time import perf_counter

import numpy as np
from scipy.spatial import cKDTree
import torch

from check_bore_study import require
from validate_joined_gradients import identity, independent, maximum, weight
from validate_joined_solver import positions
from validate_joined_stock import matrix
from validate_joined_stock_motion import outside
from validate_joined_torch import capture, forward, terms, theta


def xyz(buf):
    return np.frombuffer(buf, dtype="<f8").reshape(-1, 3)


def buffers(q):
    return (positions(q), xyz(q.corner_normals_f64_bytes()),
            np.frombuffer(q.triangles_u32_bytes(), dtype="<u4").astype(np.int64),
            np.frombuffer(q.triangle_faces_u32_bytes(), dtype="<u4"))


def mesh(q):
    p, normal, ids, owners = buffers(q)
    tri = ids.reshape(-1, 3)
    edge = np.column_stack((ids, np.roll(tri, -1, axis=1).ravel()))
    keys = np.sort(edge, axis=1) @ [len(p), 1]
    _, index, count = np.unique(keys, return_inverse=True, return_counts=True)
    balance = np.bincount(index, np.sign(edge[:, 0]-edge[:, 1]))
    a, b, c = p[tri].transpose(1, 0, 2)-p[0]
    volume = np.einsum("ij,ij->", a, np.cross(b, c))/6
    rounded = p.astype(np.float32).astype(float)
    a, b, c = rounded[tri].transpose(1, 0, 2)
    cross = np.cross(b-a, c-a)
    length = np.linalg.norm(cross, axis=1)
    cosine = np.einsum("ij,ikj->ik", cross, normal.astype(np.float32).reshape(-1, 3, 3))
    return dict(vertices=len(p), unique=len(np.unique(rounded, axis=0)), triangles=len(tri),
                faces=len(set(owners)), bad_counts=int((count != 2).sum()),
                unmatched=int((balance != 0).sum()), volume=volume, reported=q.volume,
                min_cos=float(np.min(cosine/length[:, None])) if length.min() else 0.)


def backward(program, q, params, n):
    y = torch.tensor(params, dtype=torch.float64, requires_grad=True)
    t = perf_counter()
    v, f, normal, _, _, meta = forward(program, y, q, n)
    require(meta.handle is q and meta.all_analytic, "lost analytic handle")
    forward_s = perf_counter()-t
    loss = sum(terms(v, normal))
    a, b, c = (v[f.long()]-v.detach().mean(0)).unbind(dim=1)
    volume = (a*torch.linalg.cross(b, c)).sum()/6
    t = perf_counter()
    mixed, = torch.autograd.grad(loss, y, retain_graph=True)
    slope, = torch.autograd.grad(volume, y)
    return mixed.tolist(), slope.tolist(), forward_s, perf_counter()-t


def replay(program, q, params, d, n, h, dp, dn, rebuild):
    """Compare both signs. Fresh correspondence may differ from frozen incidence."""
    record = dict(h=h)
    values = []
    for sign in (1, -1):
        y = (params+sign*h*d).tolist()
        t = perf_counter()
        trial = q.trial(y, retain_for_grad=False)
        record.setdefault("seconds", []).append(perf_counter()-t)
        require(q.same_mesh_layout(trial), "trial layout")
        p = positions(trial)
        values.append((p, xyz(trial.corner_normals_f64_bytes())))
        if rebuild:
            fresh = {}
            record.setdefault("fresh", []).append(fresh)
            try:
                t = perf_counter()
                other = capture(program, y, n)
                fresh["seconds"] = perf_counter()-t
                pts = positions(other)
                fresh.update(layout=trial.same_mesh_layout(other), vertices=len(pts),
                             distance=max(maximum(cKDTree(a).query(b)[0]) for a, b in ((pts, p), (p, pts))))
            except Exception as exc:
                fresh["error"] = repr(exc)
    record["error_abs"] = [maximum((a-b)/(2*h)-rate)
                           for a, b, rate in zip(*values, (dp, dn), strict=True)]
    return record


def motion(row, x, program, q, n, out):
    shift = row["shift"]
    params = theta(row, x+shift)
    p, normals, ids, owners = buffers(q)
    stations, _, columns = independent(row, x)
    tools = {i: (cs, probes) for i, cs, probes, _ in columns}
    slot, corner, _ = identity(p, ids, np.repeat(owners, 3), stations)
    wall = corner >= 0
    require(wall.sum() == 1152 and len(normals) == len(ids), "corner count")
    rot = matrix([*x[:4], *x[7:9]])
    stock, dn0, dp0 = outside(row, x, (p-shift) @ rot, normals @ rot, ids, slot, wall)
    out.update(fields=[dp0, dn0, maximum(p[slot]-stations[:, :3]),
                       maximum(normals[wall]-stations[corner[wall], 3:])],
               unit=maximum(np.linalg.norm(normals, axis=1)-1), directions=[])
    gp, gv, fwd, rev = backward(program, q, params, n)
    out.update(forward_s=fwd, backward_s=rev)
    fp, fn = weight(len(p), 0)+p/2048., weight(len(normals), 11)+normals/16.

    def contract(a, b):
        return float(np.sum(fp*a)+np.sum(fn*b))

    for i, d, pull, slope in zip(theta(row, list(range(15))), np.eye(len(params)), gp, gv, strict=True):
        rec = dict(i=i, pull=pull, slope=slope, probes=[])
        out["directions"].append(rec)
        try:
            t = perf_counter()
            dp, dn = map(xyz, q.directional_bytes(d.tolist()))
            rec["seconds"] = perf_counter()-t

            def compare(field):
                return [maximum(dp[slot]-np.tile(field[:, :3], (2, 1))),
                        maximum(dn[wall]-field[corner[wall], 3:])]

            a, b = np.zeros_like(p), np.zeros_like(normals)
            hs = [1e-4, 1e-5]
            if i in tools:
                cs, probes = tools[i]
                a[slot] = np.tile(cs[:, :3], (2, 1))
                b[wall] = cs[corner[wall], 3:]
                hs = [h for h, _, _ in probes]
                rec["reference"] = [dict(ordinary=compare(fd), extended=compare(ext))
                                    for _, fd, ext in probes]
            elif i < 4:
                a = stock[i] @ rot.T
            elif i < 9:
                axis = (rot[:, 0] if i == 7 else np.array([0., 0., 1.]))*np.pi/180
                a, b = np.cross(axis, p-shift), np.cross(axis, normals)
            else:
                a[:, i-12] = 1.
            rec.update(absolute=[maximum(dp-a), maximum(dn-b)], scale=[maximum(a), maximum(b)],
                       push=contract(dp, dn), independent=contract(a, b))
            for j, h in enumerate(hs):
                try:
                    rec["probes"].append(replay(program, q, params, d, n, h, dp, dn, i == 4 and j == 1))
                except Exception as exc:
                    rec["probes"].append(dict(h=h, error=repr(exc)))
        except Exception as exc:
            rec["error"] = repr(exc)
