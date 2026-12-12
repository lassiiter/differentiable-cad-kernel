"""Compare each triangle corner with oriented normals on independent OCCT supports."""
import json
from pathlib import Path
import sys

import numpy as np
from OCP.BRepAdaptor import BRepAdaptor_Surface
import torch

from models import environment, serialize
from operations import attempt
from sector_bores import build, ref


def residual(face, points):
    surface = BRepAdaptor_Surface(face.wrapped)
    if face.geomType() == "CYLINDER":
        c = surface.Cylinder()
        axis = np.array(c.Axis().Direction().Coord())
        delta = points - np.array(c.Location().Coord())
        return abs(np.linalg.norm(np.cross(delta, axis), axis=1) - c.Radius())
    assert face.geomType() == "PLANE"
    p = surface.Plane()
    axis = np.array(p.Axis().Direction().Coord())
    return abs((points - np.array(p.Location().Coord())) @ axis)


def check(case, connected, interior):
    x = np.array(case["x"])
    solid = ref(case["kind"], x)
    occt = solid.Faces()
    model = build(case["kind"], x, case["reverse"])
    v, f, n, af, _, _ = model.forward_with_normals(
        torch.tensor(x), circle_segments=192, height_segments=2,
        mesh_dtype=torch.float64, retain_handle=True)
    pos, tri, native, corners = [a.numpy() for a in (v, f, n, af)]
    # Membership is decided exclusively by distance from all three vertex
    # positions to a surface, before comparing normals. No use of the native
    # normal to select the OCCT face. Include every tied support.
    distances = np.stack([residual(s, pos) for s in occt])
    matches = distances[:, tri].max(axis=2) < 1e-8
    counts = matches.sum(axis=0)
    assert counts.min() > 0, int(sum(counts == 0))
    initially_tied = sum(counts > 1)
    if connected:
        # A triangle spanning three points of a circular rim can match
        # both the plane and the cylinder. Intersect candidate sets for
        # triangles connected by a split corner. Each split corner is
        # owned by exactly one analytic face in the mesh.
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        graph = coo_matrix((np.ones(corners.size),
                            (corners.ravel(), np.roll(corners, 1, axis=1).ravel())),
                           shape=(len(native), len(native)))
        groups, labels = connected_components(graph, directed=False)
        component = labels[corners[:, 0]]
        assert np.all(labels[corners] == component[:, None])
        keep = np.ones((len(occt), groups), dtype=bool)
        for j, row in enumerate(matches):
            np.logical_and.at(keep[j], component, row)
        if interior:
            # A blind rectangular split below the floor can have all
            # four corners on the infinite tool cylinder as well as the
            # radial plane. A plane also contains every triangle centroid,
            # whereas the cylindrical surface does not contain the chords.
            # If no exact interior witness exists, keep all candidates.
            centers = pos[tri].mean(axis=1)
            for group in np.flatnonzero(keep.sum(axis=0) > 1):
                ids = np.flatnonzero(keep[:, group])
                pts = centers[component == group]
                exact = [residual(occt[j], pts).max() < 1e-8 for j in ids]
                if any(exact):
                    keep[ids, group] = exact
        matches = keep[:, component]
        counts = matches.sum(axis=0)
        assert counts.min() > 0, int(sum(counts == 0))
    covered = np.zeros(len(native), dtype=bool)
    owner = np.full(len(native), -1, dtype=int)
    owner[corners] = tri
    assert owner.min() >= 0 and np.array_equal(owner[corners], tri)
    by_face = []
    for face, use in zip(occt, matches):
        ids = np.unique(corners[use])
        assert len(ids), face.geomType()
        covered[ids] = True
        pts = pos[owner[ids]]
        oracle = np.array([face.normalAt(tuple(p)).toTuple() for p in pts])
        err = np.linalg.norm(oracle-native[ids], axis=1)
        j = err.argmax()
        by_face.append(dict(surface=face.geomType(), comparisons=len(ids), node=owner[ids[j]],
                            point=pts[j], native=native[ids[j]], occt=oracle[j],
                            worst_norm=err[j]))
    assert covered.all()
    worst = max(q["worst_norm"] for q in by_face)
    return dict(faces=by_face, corners=len(native), triangles=len(tri), initially_tied=initially_tied, ties=sum(counts > 1),
                worst=worst, ok=worst < 1e-8)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    interior = "--interior" in sys.argv[2:]
    connected = interior or "--connected" in sys.argv[2:]
    rows = []
    for stem in ("sector_crossing78", "crossing_wide78", "last_meridian81"):
        data = json.loads((out.parent/f"{stem}.json").read_text())
        for case in data["cases"]:
            row = attempt(lambda: check(case, connected, interior))
            row.update({k: case[k] for k in ("x", "kind", "rim", "reverse")})
            rows.append(row)
            print(row["kind"], row["rim"], row["x"][3], row["ok"],
                  row.get("exception", row.get("worst")), flush=True)
            result = dict(environment=environment(), connected=connected, interior=interior,
                          segments=192, cases=rows)
            out.write_text(json.dumps(result, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in rows)))
