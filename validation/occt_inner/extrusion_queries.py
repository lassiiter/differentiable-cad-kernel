"""Compare signed distance and its full Jacobian with fresh OCCT solids."""
import json
import sys

import arc_span
import models
import short_side
from distance_fit import DT, OUT, cq, environment, np, torch
import solidgrad

SEED = 74126


def make(key, x, native):
    if key.startswith("arc"):
        return arc_span.make(key, x, native)
    if key == "turned":
        return short_side.build(key, x, native)
    if key == "pose":
        if native:
            m = solidgrad.Model()
            a, b, c, r, h = [m.param(k, v) for k, v in zip("abcrh", x)]
            part = (m.sketch().rounded_rect(0, 0, 25, 18, 2).circle_hole(6, 9, r)
                    .rect_hole(14, 6, 5, 8).extrude(h).rotate(a, b, c).translate(3, -5, 4))
            return m.compile(part)
        a, b, c, r, h = x
        plate = cq.Workplane("XY").box(25, 18, -h, centered=False).edges("|Z").fillet(2)
        s = plate.val().translate((0, 0, h)).cut(cq.Solid.makeCylinder(r, 2-h, (6, 9, h-1)))
        s = s.cut(cq.Solid.makeBox(5, 8, 2-h, (14, 6, h-1)))
        for axis, angle in zip(np.eye(3)[::-1], (c, b, a)):
            s = s.rotate((0, 0, 0), tuple(axis), angle)
        return s.translate((3, -5, 4))
    return models.native(key) if native else models.reference(key, x)


def signed(shape, p):
    assert shape.isValid() and len(shape.Solids()) == 1
    shell = cq.Compound.makeCompound(shape.Faces())
    return np.array([(-1 if shape.isInside(tuple(q), 1e-7) else 1)
                     * cq.Vertex.makeVertex(*q).distance(shell) for q in p])


def check(key, x, rng):
    model, ref = [make(key, x, b) for b in [True, False]]
    bb = ref.BoundingBox()
    lo = np.array([bb.xmin, bb.ymin, bb.zmin])
    hi = np.array([bb.xmax, bb.ymax, bb.zmax])
    p = rng.uniform(lo-2, hi+2, size=(64, 3))
    if key == "round":
        # Horizontal diameter, vertical arc extrema, cap rims, and narrow
        # bands on either side of a smooth wall at the midpoint of a chord.
        p[:6] = [[13, 13, 2.1], [11, 13, 2.1], [12, 12, 2.1], [12, 14, 2.1],
                 [11, 13, -1.2], [13, 13, x[2]+.9]]
        a = np.pi/96
        for i, dr in enumerate([-1e-4, 1e-4]):
            p[6+i] = [12+(x[3]+dr)*np.cos(a), 13+(x[3]+dr)*np.sin(a), 2.1]
    target = signed(ref, p)
    theta = torch.tensor(x, dtype=DT, requires_grad=True)
    pts = torch.tensor(p, dtype=DT, requires_grad=True)
    d = model.extrusion_distance(theta, pts)
    val = d.detach().numpy()
    params = np.stack([torch.autograd.grad(q, theta, retain_graph=True)[0].numpy() for q in d[:8]])
    point = torch.autograd.grad(d[:8].sum(), pts)[0].numpy()[:8]
    row = dict(key=key, x=x, p=p, occt=target, native=val, params=params, point=point,
               abs_max=np.max(np.abs(target-val)), wrong_sign=int(np.sum((val<0)!=(target<0))),
               checks=[])
    # Ensure the native shape and independently placed solid coincide too.
    vertices = model.forward(theta.detach(), mesh_dtype=DT, circle_segments=96)[0].numpy()
    shell = cq.Compound.makeCompound(ref.Faces())
    row["max_vertex"] = max(cq.Vertex.makeVertex(*q).distance(shell) for q in vertices)
    for h in [2e-5, 1e-5]:
        def central(fn, dim):
            return np.stack([(fn(e)-fn(-e))/(2*h) for e in h*np.eye(dim)], axis=1)
        a = central(lambda e: signed(make(key, x+e, False), p[:8]), len(x))
        b = central(lambda e: signed(ref, p[:8]+e), 3)
        row["checks"].append(dict(step=h, param_fd=a, point_fd=b,
                                  param_error=np.max(abs(a-params)), point_error=np.max(abs(b-point))))
    row["ok"] = bool(row["abs_max"] < 1e-7 and row["wrong_sign"] == 0 and row["max_vertex"] < 1e-7
                     and all(max(c["param_error"], c["point_error"]) < 2e-6 for c in row["checks"]))
    return row


def main(version):
    rows = []
    rng = np.random.default_rng(SEED)
    for key, x in [("round", models.TARGETS["round"][0]), ("pose", [13., -21., 34., 2.8, -6.]),
                   ("arc110", [9., 110.5, 12.]), ("arc180", [9., 180., 12.]),
                   ("arc241", [9., 241.3, 12.]), ("turned", short_side.BASE),
                   ("triangle", models.TARGETS["triangle"][0]), ("window", models.TARGETS["window"][0])]:
        row = check(key, np.array(x, dtype=float), rng)
        rows.append(row)
        print(key, row["ok"], row["abs_max"], row["max_vertex"],
              [(q["param_error"], q["point_error"]) for q in row["checks"]], flush=True)
        (OUT/f"extrusion_queries{version}.json").write_text(json.dumps(
            dict(environment=environment(), seed=SEED, rows=rows), indent=2, allow_nan=False,
            default=models.serialize)+"\n")
    assert all(r["ok"] for r in rows)


if __name__ == "__main__":
    main(int(sys.argv[1]))
