"""Construct independent Open CASCADE intersections on the recorded inputs."""

import importlib.metadata
import json
from pathlib import Path
import sys

import cadquery as cq
import numpy as np

from validate_axial_torus import reference


def compare(x, reverse):
    R, r, h, ax, ay = x
    size = 6*(R+r)

    def rotate(solid):
        return (solid.rotate((0, 0, 0), (1, 0, 0), ax)
                .rotate((0, 0, 0), (0, 1, 0), ay))

    ring = rotate(cq.Solid.makeTorus(R, r))
    box = rotate(cq.Solid.makeBox(size, size, size, (-size/2, -size/2, h-size)))
    solid = box.intersect(ring) if reverse else ring.intersect(box)
    volume, center, radii = reference(x)
    error = abs(solid.Volume(1e-9)/volume-1)
    delta = float(np.linalg.norm(np.array(solid.Center().toTuple()) - center))
    # OCCT may split the toroidal wall at the outer equator. Only edges
    # incident on the planar face bound the annulus.
    def circles(shape):
        return sorted(e.radius() for e in shape.Edges() if e.geomType() == "CIRCLE" and e.IsClosed())

    cap, = (f for f in solid.Faces() if f.geomType() == "PLANE")
    rings = circles(cap)
    valid = solid.isValid()
    count = len(solid.Solids())
    return dict(volume_rel=error, center_mm=delta, radii=rings, valid=valid, solids=count,
                all_circles=circles(solid),
                ok=bool(valid and count == 1 and error < 1e-6 and delta < 1e-5*r/2
                        and len(rings) == 2 and np.allclose(rings, radii, rtol=1e-6, atol=0)))


def run(source, output):
    rows = []
    for case in json.loads(Path(source).read_text())["rows"]:
        row = {k: case[k] for k in ("x", "reverse")}
        try:
            row.update(compare(**row))
        except Exception as exc:
            row.update(ok=False, error=repr(exc))
        rows.append(row)
    versions = {k: importlib.metadata.version(k) for k in ("cadquery", "cadquery-ocp")}
    Path(output).write_text(json.dumps(dict(versions=versions, rows=rows),
                                      allow_nan=False, indent=2) + "\n")
    print(sum(r["ok"] for r in rows), "/", len(rows))
    return bool(rows) and all(r["ok"] for r in rows)


if __name__ == "__main__":
    sys.exit(0 if run(*sys.argv[1:]) else 1)
