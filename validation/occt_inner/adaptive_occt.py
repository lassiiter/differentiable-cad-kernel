"""Check frozen-plan closure, derivatives and meshes against a fresh OCCT solid."""
from collections import Counter
from pathlib import Path
import hashlib
import json
import platform
import sys

import cadquery as cq
import numpy as np
import OCP
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

from fixture_summary import text
from geometry import samples, to_mesh, to_shell
from models import serialize


ROOT = Path("target/occt_inner")
OUT = Path("docs/results/occt_inner/fixtures")
LIMITS = dict(volume=1e-4, velocity=1e-8, acceleration=1e-8, first=1e-7, second=1e-7,
              boundary=0.002, area=1e-4)


def shape(a, b, side, op):
    cone = cq.Solid.makeCone(a, b, 40.)
    block = cq.Solid.makeBox(23., 8., 6., (12., side, 17.))
    body = cone.fuse(block) if op == "Union" else cone.cut(block)
    assert body.isValid() and len(body.Solids()) == len(body.Shells()) == 1
    mass = GProp_GProps()
    BRepGProp.VolumeProperties_s(body.wrapped, mass, 1e-11)
    return body, mass.Mass()


def check_mesh(path, body, volume):
    with path.open() as f:
        nv, nf = map(int, f.readline().split())
        vertices = np.loadtxt(f, max_rows=nv)
        faces = np.loadtxt(f, dtype=int)
    assert len(faces) == nf and len(vertices) == nv
    tri = vertices[faces]
    a, b, c = tri.transpose(1, 0, 2)
    areas = np.linalg.norm(np.cross(b - a, c - a), axis=1) / 2
    signed = np.einsum("ij,ij->", a, np.cross(b, c)) / 6.
    assert abs(signed - volume) < 1e-7
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    counts = Counter(map(tuple, edges))
    bad = sum(n != 1 or counts[j, i] != 1 for (i, j), n in counts.items())
    chi = nv - len(counts) / 2 + nf
    pts = np.unique(np.vstack([vertices, vertices[edges].mean(1), tri.mean(1)]), axis=0)
    forward = to_shell(pts, body)
    reverse = to_mesh(samples(body), tri)
    boundary = max(forward["max_mm"], reverse["max_mm"])
    area = abs(areas.sum() / body.Area() - 1.)
    ok = (bad == 0 and chi == 2 and areas.min() > 1e-12 and signed > 0
          and len(np.unique(faces)) == nv and area < LIMITS["area"]
          and boundary < LIMITS["boundary"])
    return dict(triangles=nf, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                signed=signed, bad=bad, chi=chi, min_area=areas.min(), area=area, boundary=boundary,
                candidate_to_occt=forward, occt_to_candidate=reverse, ok=ok)


def main(log, dump):
    rows, seen, refs = [], set(), {}
    for line in text(log + ".log").splitlines():
        a, b, side, op, policy, n, open_edges, vol, v, d, dv, ddv = line.split()
        key = (int(a), int(b), int(side), op)
        if key not in refs:
            refs[key] = shape(*key)
        body, reference = refs[key]
        assert (key, policy) not in seen
        seen.add((key, policy))
        errors = dict(volume=abs(float(vol) / reference - 1.), velocity=float(v),
                      acceleration=float(d), first=abs(float(dv)), second=abs(float(ddv)))
        ok = int(open_edges) == 0 and all(x < LIMITS[k] for k, x in errors.items())
        row = dict(case=key, policy=policy, nodes=int(n), open_edges=int(open_edges),
                   volume=float(vol), occt=reference, errors=errors, raw=line, ok=ok)
        if dump and policy == "both":
            name = "_".join(map(str, key)) + ".txt"
            mesh = check_mesh(ROOT / dump / name, body, float(vol))
            row["mesh"] = mesh
            row["ok"] &= bool(mesh["ok"])
            print(name, errors["volume"], mesh["area"], mesh["boundary"], row["ok"], flush=True)
        rows.append(row)
    assert len(rows) == 48 and len(refs) == 12
    for key in refs:
        assert {policy for case, policy in seen if case == key} == {"fixed", "chord", "angle", "both"}
    data = dict(log=log, dump=dump, limits=LIMITS, python=platform.python_version(),
                numpy=np.__version__, cadquery=cq.__version__, OCP=OCP.__version__, rows=rows)
    (OUT / (log + ".json")).write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False) + "\n")
    print("total passed", sum(r["ok"] for r in rows))
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)))
