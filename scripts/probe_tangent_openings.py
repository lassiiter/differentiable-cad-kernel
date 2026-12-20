"""Development controls for enclosed tangent profiles and slot mesh indexing."""
import argparse
from collections import Counter
from itertools import product
import json
import math
from pathlib import Path
import tempfile

from probe_slot_pose import MIX, NAMES, slots, torch, vectors
from validate_arc_seeding import inspect


def rounded(s):
    m = slots.dc.Model()
    r, length, angle, shift = [m.param(k, v) for k, v in zip(NAMES, s["q"], strict=True)]
    x = length/2
    path = m.sketch().move_to(-x, -1.-r)
    path.line_to(x, -1.-r).arc_to(x+r, -1., center=(x, -1.))
    path.line_to(x+r, 1.).arc_to(x, 1.+r, center=(x, 1.))
    path.line_to(-x, 1.+r).arc_to(-x-r, 1., center=(-x, 1.))
    path.line_to(-x-r, -1.).arc_to(-x, -1.-r, center=(-x, -1.))
    cutter = path.close().extrude(12.).rotate(0., 0., angle).translate(10.+shift, 7.5, -1.)
    return m.compile(m.cube(20., 15., 10.)-cutter)


def cases():
    for i, (r, length, angle) in enumerate(product((.6, 1.4), (4., 7.),
                                                 (0., 1e-5, -.04, 22.5, -34., 90.))):
        yield dict(index=i, q=[r, length, angle, (-1)**i*.35])


def rectangle(row, path):
    p = rounded(row["spec"])
    t = p.initial_theta(dtype=torch.float64)
    r, length, _, shift = t.detach().tolist()
    # Offset a length-by-two rectangle by a disk of radius r.
    removed = 10*(2*length+2*r*(length+2)+math.pi*r*r)
    target = 3000-removed
    rates = [-20*(length+2+math.pi*r), -20*(1+r), 0., 0.]
    slots.probe(row, p, t, target, rates, NAMES, MIX)
    handle = p.capture(t, circle_segments=48)
    for name in ("direct", "retained"):
        try:
            if name == "direct":
                p.export_step(t, path)
            else:
                path.write_bytes(handle.export_step_bytes())
            row[name] = inspect(path, target)
        except Exception as exc:
            row[name+"_error"] = repr(exc)[:240]
    row["center"] = [10.-removed*shift/target, 7.5, 5.]


def triangles(f):
    # Keep orientation, ignoring only cyclic shifts and triangle order.
    return Counter(min((a, b, c), (b, c, a), (c, a, b)) for a, b, c in f.tolist())


def changes(base, fresh, positions):
    removed = triangles(base)-triangles(fresh)
    caps = sum(count for tri, count in removed.items()
               if float(positions[list(tri), 2].max()-positions[list(tri), 2].min()) < 1e-8)
    return dict(rows=int((base != fresh).any(dim=1).sum()), removed=removed.total(), caps=caps)


def index(row, *, detached=False):
    p = slots.plan(row["spec"], pose=True)
    t = p.initial_theta(dtype=torch.float64, requires_grad=not detached)

    def build(q):
        return p.forward_with_normals(q, circle_segments=48, mesh_dtype=q.dtype, retain_handle=True)

    v, f, _, _, _, meta = build(t)
    v, t = v.detach(), t.detach()
    h = meta.handle
    row.update(vertices=len(v), triangles=len(f), edits=[])
    native = vectors(h.forward_velocities_bytes(2))
    centered = v-t.new_tensor([10., 7.5, 0.])
    a = math.radians(row["spec"]["angle"])
    x = centered[:, 0]*math.cos(a)+centered[:, 1]*math.sin(a)
    y = centered[:, 1]*math.cos(a)-centered[:, 0]*math.sin(a)
    radius, length = row["spec"]["q"]
    rim = (torch.hypot((x.abs()-length/2).clamp(min=0.), y)-radius).abs() < 1e-8
    rigid = torch.stack((-centered[:, 1], centered[:, 0], 0.*y), dim=1)*math.pi/180.
    row.update(rim=int(rim.sum()), rigid=float((native-rigid)[rim].abs().max()))
    directions = zip((*NAMES, "mixed"), (*torch.eye(4, dtype=t.dtype), t.new_tensor(MIX)), strict=True)
    for name, direction in directions:
        for step, sign in product((1e-5, 5e-6), (1, -1)):
            q = t+sign*step*direction
            edit = dict(name=name, step=sign*step)
            row["edits"].append(edit)
            try:
                w, g, _, _, _, other = build(q)
                frozen = vectors(h.evaluate_frozen_f64_bytes(q.tolist()))
                edit.update(layout=h.same_mesh_layout(other.handle), signature=meta.signature == other.signature)
                if w.shape == v.shape and g.shape == f.shape:
                    edit.update(changes(f, g, v), distance=float((w-frozen).abs().max()))
                if name == "angle":
                    fd = (frozen-v)/(sign*step)
                    diff = torch.linalg.vector_norm(fd-native, dim=1)
                    edit.update(worst=float(diff.max()), misses=int((diff > 1e-6).sum()),
                                outliers=[dict(vertex=j, native=native[j].tolist(), side=fd[j].tolist())
                                          for j in (diff > 1e-6).nonzero().flatten().tolist()])
            except Exception as exc:
                edit["error"] = repr(exc)[:240]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--study", choices=("index", "detached", "rectangle"))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        for key in ([args.study] if args.study else ("index", "detached", "rectangle")):
            inputs = cases() if key == "rectangle" else (dict(s, shift=0.) for s in slots.cases())
            data = dict(**slots.header(), rows=[])
            for i, s in enumerate(inputs):
                row = dict(spec=s)
                data["rows"].append(row)
                try:
                    if key == "rectangle":
                        rectangle(row, Path(tmp)/"opening.step")
                    else:
                        index(row, detached=key == "detached")
                except Exception as exc:
                    row["error"] = repr(exc)[:280]
                print(key, i, row.get("error", "done"), flush=True)
                (args.folder/(key+".json")).write_text(json.dumps(data, allow_nan=False)+"\n")
