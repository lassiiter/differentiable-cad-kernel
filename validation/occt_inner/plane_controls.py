"""Independent non-circular controls for far straight STEP edges."""
import json
import sys
from hashlib import sha256
from pathlib import Path

import cadquery as cq
import solidgrad
import numpy as np
from scipy.spatial.transform import Rotation

from far_axes import OUT, environment, single


def check(kind, angles, offset, path):
    loops = dict(
        triangle=[(0, 0), (21, 0), (9, 13)],
        concave=[(0, 0), (20, 0), (20, 5), (7, 5), (7, 13), (0, 13)],
        oblique=[(0, 0), (22, 0), (19, 12), (2, 13)],
    )
    direction = (3, -2, 8) if kind == "oblique" else (0, 0, 8)
    profile = loops[kind]
    wire = cq.Workplane("XY").polyline(profile).close().val()
    reference = cq.Solid.extrudeLinear(wire, [], direction)
    assert reference.isValid() and len(reference.Solids()) == 1
    expected = np.array([v.toTuple() for v in reference.Vertices()])
    rot = Rotation.from_euler("XYZ", angles, degrees=True)
    m = solidgrad.Model()
    base = m.extrude(profile, direction)
    model = m.compile(base.rotate(*angles).translate(*offset))
    model.export_step([], path)
    shape = single(path)
    actual = rot.inv().apply(np.array([v.toTuple() for v in shape.Vertices()])-offset)
    gap = np.linalg.norm(actual[:, None]-expected[None, :], axis=-1)
    v = reference.Volume()
    return dict(hash=sha256(path.read_bytes()).hexdigest(), valid=shape.isValid(),
                topology=[len(shape.Faces()), len(shape.Edges()), len(actual)],
                expected=[len(reference.Faces()), len(reference.Edges()), len(expected)],
                max_corner_mm=float(max(gap.min(0).max(), gap.min(1).max())),
                volume=shape.Volume(), occt=v, relative=shape.Volume()/v-1)


def main(n):
    rng = np.random.default_rng(763104)
    scratch = Path(f"target/occt_inner/planes{n}")
    scratch.mkdir(exist_ok=True)
    rows = []
    for i in range(24):
        angles = rng.uniform(-180, 180, 3).tolist()
        offset = (rng.uniform(-3, 3, 3)*[0., 1e7, 1e9, 1e9][i%4]).tolist()
        for kind in ("triangle", "concave", "oblique"):
            obj = dict(index=i, kind=kind, angles=angles, offset=offset)
            try:
                obj.update(check(kind, angles, offset, scratch/f"{kind}_{i}.step"))
            except Exception as exc:
                obj["exception"] = repr(exc)
            rows.append(obj)
    print(len(rows),sum(not r.get("valid") for r in rows),sum(r.get("volume",0)<0 for r in rows))
    (OUT/f"plane_controls{n}.json").write_text(json.dumps(
        dict(environment=environment(), seed=763104, rows=rows), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
