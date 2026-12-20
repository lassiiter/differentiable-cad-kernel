"""Separate byte repeatability from geometry and gradient checks on extrusions."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
import torch

from far_axes import OUT, environment, single


def make(kind):
    m = solidgrad.Model()
    d = m.param("depth", 8.)
    if kind in ("triangle", "concave", "oblique"):
        pts = dict(triangle=[(0, 0), (21, 0), (9, 13)],
                   concave=[(0, 0), (20, 0), (20, 5), (7, 5), (7, 13), (0, 13)],
                   oblique=[(0, 0), (22, 0), (19, 12), (2, 13)])[kind]
        dx, dy = (3., -2.) if kind == "oblique" else (0., 0.)
        part = m.extrude(pts, (dx, dy, d))
        def control(h):
            wire = cq.Workplane("XY").polyline(pts).close().val()
            return cq.Solid.extrudeLinear(wire, [], (dx, dy, h))
    elif kind == "round":
        part = m.sketch().rounded_rect(0, 0, 24, 18, 3).circle_hole(8, 7, 2).extrude(d)
        def control(h):
            stock = cq.Workplane("XY").box(24, 18, h, centered=False).edges("|Z").fillet(3)
            return stock.val().cut(cq.Solid.makeCylinder(2, h+2, (8, 7, -1)))
    elif kind == "window":
        part = m.sketch().rect(0, 0, 22, 14).rect_hole(3, 4, 9, 7).extrude(d)
        def control(h):
            return cq.Solid.makeBox(22, 14, h).cut(cq.Solid.makeBox(9, 7, h+2, (3, 4, -1)))
    elif kind == "cube":
        part = m.cube(16, 14, d)
        def control(h):
            return cq.Solid.makeBox(16, 14, h)
    return m.compile(part.rotate(11., 23., -42.)), control


def test(kind, path):
    part, oracle = make(kind)
    ref = oracle(8.)
    assert ref.isValid() and len(ref.Solids()) == 1
    dv = (oracle(8.001).Volume()-oracle(7.999).Volume())/.002
    records = []
    for i in range(12):
        x = part.initial_theta()
        part.export_step([8.], path)
        shape = single(path)
        v, f, _ = part.forward(x, circle_segments=192, mesh_dtype=torch.float64)
        vol = solidgrad.mass_properties(v, f)["volume"]
        grad = torch.autograd.grad(vol, x)[0].item()
        fd = (part.capture([8.001], circle_segments=192).volume
              -part.capture([7.999], circle_segments=192).volume)/.002
        records.append(dict(sha256=sha256(path.read_bytes()).hexdigest(),
            valid=shape.isValid(), volume=shape.Volume(), counts=[len(v), len(f)],
            vertices=sha256(v.detach().numpy().tobytes()).hexdigest(),
            triangles=sha256(f.numpy().tobytes()).hexdigest(),
            mesh_volume=vol.item(), gradient=grad, fresh=fd))
    return dict(kind=kind, reference_volume=ref.Volume(), reference_derivative=dv, exports=records)


def main(n, run):
    path = Path(f"target/occt_inner/replay{n}_{run}.step")
    cases = []
    for k in ["triangle", "concave", "oblique", "window", "round", "cube"]:
        q = test(k, path)
        cases.append(q)
        print(k, len(set(r["sha256"] for r in q["exports"])), flush=True)
    (OUT/f"replay{n}_{run}.json").write_text(json.dumps(
        dict(environment=environment(), cases=cases), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
