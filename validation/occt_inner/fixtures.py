"""Audit the low-level Rust fixtures in CadQuery/OCCT, including raw STEP adjacency."""
from collections import Counter
from pathlib import Path
import hashlib
import json
import math
import platform
import re
import subprocess
import sys

import cadquery as cq
import numpy as np
import OCP


def reference(name):
    def cylinder(r, h, z=0):
        return cq.Solid.makeCylinder(r, h, (0, 0, z))

    if name == "plate":
        return cq.Solid.makeBox(40, 40, 10).cut(cylinder(8, 30, -5).translate((20, 20, 0)))
    if name in ("gear", "overhang"):
        z = 0.5 if name == "overhang" else 0
        tooth = cq.Solid.makeBox(1.2, 0.7, 8+2*z, (17.3, -0.42, -z))
        return cylinder(17.35, 8).fuse(*[
            tooth.rotate((0, 0, 0), (0, 0, 1), 360*i/16) for i in range(16)
        ]).clean()
    z = -15 if name == "separated" else 0
    flange = cylinder(35, 6, z)
    for i in range(6):
        a = math.tau*i/6
        flange = flange.cut(cylinder(4, 10, z-2).translate((25*math.cos(a), 25*math.sin(a), 0)))
    return flange.fuse(cylinder(15, 30)).cut(cylinder(6, 40, -5)).clean()


def adjacency(path):
    ent = {int(k): (t, [int(x) for x in re.findall(r"#(\d+)", b)], b)
           for k, t, b in re.findall(r"^#(\d+) = (\w+)\((.*)\);", path.read_text(), re.M)}
    counts = Counter()
    gaps = []
    for i, (kind, refs, _) in ent.items():
        if kind != "EDGE_LOOP":
            continue
        walk = []
        for oe in refs:
            edge = ent[oe][1][0]
            counts[edge] += 1
            a, b, _ = ent[edge][1]
            walk.append((b, a) if ent[oe][2].endswith(".F.") else (a, b))
        for (_, a), (b, _) in zip(walk, walk[1:]+walk[:1]):
            if a != b:
                gaps.append([i, a, b])
    return dict(incidence=dict(Counter(counts.values())), loop_gaps=len(gaps),
                gap_examples=gaps[:4], wrong_use=sum(c != 2 for c in counts.values()))


def mesh(path, ref):
    v = np.fromfile(path.with_suffix(".f32"), "<f4").astype(float).reshape(-1, 3)
    f = np.fromfile(path.with_suffix(".u32"), "<u4").reshape(-1, 3)
    a, b, c = v[f].transpose(1, 0, 2)
    cross = np.cross(b-a, c-a)
    areas = np.linalg.norm(cross, axis=1)/2
    volume = float((cross*a).sum()/6)
    counts = Counter((i, j) for tri in f.tolist() for i, j in zip(tri, tri[1:]+tri[:1]))
    bad = sum(n != 1 or counts[j, i] != 1 for (i, j), n in counts.items())
    return dict(vertices=len(v), triangles=len(f), bad_directed_edges=bad,
                degenerate=int((areas < 1e-10).sum()), min_mm2=float(areas.min()),
                max_mm2=float(areas.max()), smallest=v[f[areas.argmin()]].tolist(),
                signed_mm3=volume, volume_rel=abs(volume/ref.Volume()-1),
                area_rel=abs(float(areas.sum())/ref.Area()-1))


def metrics(shape):
    b = shape.BoundingBox()
    return dict(valid=shape.isValid(), solids=len(shape.Solids()), shells=len(shape.Shells()),
                faces=len(shape.Faces()), area_mm2=shape.Area(),
                volume_mm3=sum(s.Volume() for s in shape.Solids()),
                bbox_mm=[b.xmin, b.ymin, b.zmin, b.xmax, b.ymax, b.zmax])


def boundary(source, dest):
    # Project onto the shell, since distance to the solid vanishes inside.
    shells = cq.Compound.makeCompound(dest.Shells())
    samples = [v.Center() for v in source.Vertices()]
    samples.extend(e.positionAt(0.5) for e in source.Edges() if e.Length() > 1e-8)
    samples = samples[::math.ceil(len(samples)/96)]
    return dict(n=len(samples), max_mm=max(
        shells.distance(cq.Vertex.makeVertex(*p.toTuple())) for p in samples))


def case(folder, name):
    path = (folder/name).with_suffix(".step")
    ref = reference(name)
    assert ref.isValid() and len(ref.Solids()) == (2 if name == "separated" else 1)
    target = metrics(ref)
    row = dict(name=name, reference=target, mesh=mesh(path, ref), step_ok=False)
    if path.with_suffix(".error").exists():
        return dict(row, export_error=path.with_suffix(".error").read_text())
    graph = adjacency(path)
    shape = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
    step = metrics(shape)
    if name == "plate":
        step["rims"] = [dict(closed=e.IsClosed(), radius=e.radius(), length=e.Length(),
                             center=e.arcCenter().toTuple())
                        for e in shape.Edges() if e.geomType() == "CIRCLE"]
    row.update(step=step, graph=graph)
    if not step["valid"] or any(step[k] != target[k] for k in ("solids", "shells")):
        return row
    err = dict(volume_rel=abs(step["volume_mm3"]/target["volume_mm3"]-1),
               area_rel=abs(step["area_mm2"]/target["area_mm2"]-1),
               bbox_mm=float(np.max(np.abs(np.subtract(step["bbox_mm"], target["bbox_mm"])))),
               from_ref=boundary(ref, shape), to_ref=boundary(shape, ref))
    ok = (not graph["wrong_use"] and not graph["loop_gaps"] and
          max(err["volume_rel"], err["area_rel"]) < 1e-7 and
          max(err["bbox_mm"], err["from_ref"]["max_mm"], err["to_ref"]["max_mm"]) < 1e-5)
    return dict(row, errors=err, step_ok=ok)


if __name__ == "__main__":
    folder = Path("target/occt_inner/fixtures") / sys.argv[1]
    binary = Path("target/occt_inner/cargo/release/occt-fixtures.exe")
    data = dict(head=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                python=platform.python_version(), cadquery=cq.__version__, ocp=OCP.__version__,
                numpy=np.__version__, sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                cases=[case(folder, n) for n in ("plate", "gear", "overhang", "separated", "joined")])
    Path(sys.argv[2]).write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    for row in data["cases"]:
        print(row["name"], row["step_ok"], row.get("graph"), row.get("errors"),
              row["mesh"]["bad_directed_edges"], row["mesh"]["degenerate"])
