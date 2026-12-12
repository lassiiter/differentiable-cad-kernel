"""CPU-only shape, boundary and derivative comparisons. Run from repository root."""

import json
from collections import Counter
from itertools import product

import cadquery as cq
import numpy as np
import torch
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.gp import gp_Pnt2d
from OCP.TopAbs import TopAbs_IN

from models import (BOUNDS, LABELS, OUT, SCRATCH, TARGETS, UNITS, environment,
                    exact, measure, moments, native, reference, serialize)

STEPS = [1e-3, 1e-4, 1e-5]
FROZEN_STEPS = [1e-4, 1e-5, 1e-6]
LIMITS = {
    "step": dict(volume_rel=1e-7, area_rel=1e-7, center_mm=1e-6, boundary_mm=1e-5),
    "planar": dict(volume_rel=1e-9, area_rel=1e-9, center_mm=1e-8, boundary_mm=1e-6),
    "curved": dict(volume_rel=1e-4, area_rel=1e-4, center_mm=1e-3, boundary_mm=0.005),
    "fd_mesh": dict(atol=1e-7, rtol=1e-5),
    "fd_occt": dict(atol=1e-6, rtol=1e-3),
}


def samples(body):
    pts = [v.toTuple() for v in body.Vertices()]
    for edge in body.Edges():
        pts.extend(edge.positionAt(i / 12).toTuple() for i in range(1, 12))
    for face in body.Faces():
        u0, u1, v0, v1 = face.uvBounds()
        for u, v in product(np.linspace(u0, u1, 9)[1:-1], np.linspace(v0, v1, 9)[1:-1]):
            test = BRepClass_FaceClassifier(face.wrapped, gp_Pnt2d(u, v), 1e-8)
            if test.State() == TopAbs_IN:
                pts.append(face.positionAt(u, v).toTuple())
    return np.unique(pts, axis=0)


def stats(pts, dist):
    return dict(count=len(pts), max_mm=np.max(dist), rms_mm=np.sqrt(np.mean(np.square(dist))),
                worst_point_mm=pts[np.argmax(dist)])


def to_shell(pts, body):
    calc = BRepExtrema_DistShapeShape()
    calc.SetMultiThread(False)
    calc.LoadS1(body.Shells()[0].wrapped)
    errors = []
    for p in pts:
        calc.LoadS2(cq.Vertex.makeVertex(*p).wrapped)
        calc.Perform()
        if not calc.IsDone():
            raise RuntimeError("OCCT distance failed")
        errors.append(calc.Value())
    return stats(pts, errors)


def dot(a, b):
    return np.einsum("...i,...i->...", a, b)


def to_mesh(pts, tri):
    """Nearest triangle via plane projection inside, nearest of three segments outside."""
    a, b, c = tri.transpose(1, 0, 2)
    n = np.cross(b - a, c - a)
    n2 = dot(n, n)
    distances = []
    for start in range(0, len(pts), 64):
        p = pts[start:start + 64, None, :]
        inside = np.ones((len(p), len(a)), dtype=bool)
        closest = np.inf
        for origin, edge in ((a, b - a), (b, c - b), (c, a - c)):
            delta = p - origin
            inside &= dot(delta, np.cross(n, edge)) >= 0
            t = np.clip(dot(delta, edge) / dot(edge, edge), 0, 1)
            diff = delta - t[..., None] * edge
            closest = np.minimum(closest, dot(diff, diff))
        plane = dot(p - a, n) ** 2 / n2
        distances.extend(np.sqrt(np.where(inside, plane, closest).min(axis=1)))
    return stats(pts, distances)


def errors(obs, area, ref, ref_area, forward, reverse, kind):
    delta = dict(volume_rel=abs(obs[0] / ref[0] - 1), area_rel=abs(area / ref_area - 1),
                 center_mm=np.linalg.norm(obs[1:4] - ref[1:4]),
                 boundary_mm=max(forward["max_mm"], reverse["max_mm"]))
    return dict(metrics=delta, candidate_to_ref=forward, ref_to_candidate=reverse,
                limits=kind, within=all(v <= LIMITS[kind][k] for k, v in delta.items()))


def mesh_check(case, p, x, seg, body, pts):
    v, f, meta = p(torch.tensor(x, dtype=torch.float64), circle_segments=seg)
    obs = moments(v, f).numpy()
    vertices, faces = v.numpy(), f.numpy()
    tri = vertices[faces]
    a, b, c = tri.transpose(1, 0, 2)
    areas = np.linalg.norm(np.cross(b - a, c - a), axis=1) / 2
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    counts = Counter(map(tuple, edges))
    bad = sum(n != 1 or counts[j, i] != 1 for (i, j), n in counts.items())
    chi = len(vertices) - len(counts) / 2 + len(faces)
    valid = (bad == 0 and chi == (2 if case == "elbow" else 0) and
             areas.min() > 1e-12 and obs[0] > 0 and len(np.unique(faces)) == len(vertices))
    test = np.unique(np.vstack([vertices, vertices[edges].mean(1), tri.mean(1)]), axis=0)
    err = errors(obs, areas.sum(), exact(body), body.Area(), to_shell(test, body),
                 to_mesh(pts, tri), "curved" if case == "round" else "planar")
    return dict(vertices=len(vertices), triangles=len(faces), min_area_mm2=areas.min(),
                bad_directed_edges=bad, euler=chi, topology_ok=valid, moments=obs,
                area_mm2=areas.sum(), capture_volume_mm3=meta.volume, census=meta.census,
                ok=valid and err["within"], **err)


def step_check(p, x, path, body, pts):
    p.export_step(x, path)
    roots = cq.importers.importStep(str(path)).vals()
    solids = [s for r in roots for s in r.Solids()]
    valid = (len(roots) == len(solids) == 1 and roots[0].isValid() and
             len(roots[0].Faces()) == len(solids[0].Faces()) and
             len(solids[0].Shells()) == 1 and solids[0].Shells()[0].Closed())
    row = dict(roots=len(roots), solids=len(solids), valid=valid, ok=False)
    if valid:
        s = solids[0]
        obs = exact(s)
        err = errors(obs, s.Area(), exact(body), body.Area(), to_shell(samples(s), body),
                     to_shell(pts, s), "step")
        row.update(moments=obs, area_mm2=s.Area(), **err)
        row["ok"] = err["within"]
    return row


def central(fn, x, h):
    return np.column_stack([(fn(x + dx) - fn(x - dx)) / (2 * h)
                            for dx in np.eye(len(x)) * h])


def compare(jac, fd, key):
    lim = LIMITS[key]
    delta = abs(jac - fd) / UNITS[:, None]
    ratio = delta / (lim["atol"] + lim["rtol"] * abs(fd) / UNITS[:, None])
    return dict(fd=fd, max_scaled_abs=delta.max(), max_ratio=ratio.max(),
                failures=np.argwhere(ratio > 1), ok=bool((ratio <= 1).all()))


def frozen_checks(p, x, seg, jac, steps=FROZEN_STEPS):
    cap = p.capture(x, circle_segments=seg)
    f = np.frombuffer(cap.triangles_u32_bytes(), np.uint32).reshape(-1, 3)
    faces = torch.from_numpy(f.astype(np.int64))

    def evaluate(t):
        buf = cap.evaluate_frozen_f64_bytes(t.tolist())
        vertices = torch.from_numpy(np.frombuffer(buf, np.float64).copy().reshape(-1, 3))
        return moments(vertices, faces).numpy()

    return [dict(h=h, **compare(jac, central(evaluate, x, h), "fd_mesh")) for h in steps]


def main():
    SCRATCH.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    data = dict(environment=environment(), limits=LIMITS, observables=LABELS,
                units=UNITS, bounds=BOUNDS, cases=[])
    for case, targets in TARGETS.items():
        p = native(case)
        for i, values in enumerate(targets):
            name = f"{case}_{i}"
            x = np.array(values, dtype=float)
            body = reference(case, x)
            pts = samples(body)
            row = dict(name=name, x=x, reference=exact(body), area_mm2=body.Area(), meshes=[])
            row["step"] = step_check(p, x, SCRATCH / f"{name}.step", body, pts)
            print(name, "STEP", row["step"]["ok"], flush=True)
            occt = [central(lambda v: exact(reference(case, v)), x, h) for h in STEPS]
            for seg in ([24, 96, 384] if case == "round" else [96]):
                mesh = mesh_check(case, p, x, seg, body, pts)
                _, jac = measure(p, x, seg, True)
                checks = []
                for h, fd in zip(STEPS, occt):
                    rebuilt = central(lambda v: measure(p, v, seg), x, h)
                    checks.append(dict(h=h, mesh=compare(jac, rebuilt, "fd_mesh"),
                                       occt=compare(jac, fd, "fd_occt")))
                mesh.update(segments=seg, jacobian=jac, differences=checks,
                            frozen=frozen_checks(p, x, seg, jac))
                row["meshes"].append(mesh)
                print(seg, mesh["ok"], mesh["metrics"],
                      [max(r[k]["max_ratio"] for r in checks) for k in ("mesh", "occt")],
                      flush=True)
            data["cases"].append(row)
    (OUT / "geometry.json").write_text(
        json.dumps(data, default=serialize, allow_nan=False, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
