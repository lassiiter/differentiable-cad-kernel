"""Check cutter frames and blind floors in base and edited four-cut STEP exports."""

import argparse
import hashlib
import json
from pathlib import Path
import tempfile

import cadquery as cq
import numpy as np
import torch

from inspect_drill_supports import cylinder_errors, trig
from probe_four_drill_motion import header, histories, MIX, model
from probe_separated_drills import measure, reference
from validate_cross_drill import branches, topology
from validate_drill_frames import cases


def inspect(path, data, spec, x):
    path.write_bytes(data)
    shape, = cq.importers.importStep(str(path)).vals()
    supports = [(5., 1., np.zeros(3), np.array([0., 0., 1.]))]
    planes = [(5., np.zeros(3), np.array([0., 0., -1.])),
              (5., np.array([0., 0., 16.]), np.array([0., 0., 1.]))]
    tools, openings = [], []
    for i in range(4):
        r, y, z, _, end = x[i*5:i*5+5]
        angle = i*spec["angle"]
        a, b = trig(angle)
        axis = np.array([a, b, 0.])
        center = np.array([-b*y, a*y, z])
        supports.append((r, -1., center, axis))
        tools.append([r, y, z, end, angle])
        blind = spec["blind"][i]
        openings.append(branches(shape, y, r, angle, center=z, entrance=-1 if blind else None, select_radius=True))
        if blind:
            planes.append((r, center+end*axis, -axis))
    goal = reference(dict(spec, tools=tools))
    rec = measure(shape, goal["volume"])
    rec.update(target=goal, sha256=hashlib.sha256(data).hexdigest(), openings=openings,
               shared=topology(data, 4), supports=cylinder_errors(shape, supports), planes=[])
    faces = [f for f in shape.Faces() if f.geomType() == "PLANE"]
    for r, center, normal in planes:
        f = min(faces, key=lambda f: np.linalg.norm(f.Center().toTuple()-center))
        faces.remove(f)
        rec["planes"].append(dict(center=float(np.linalg.norm(f.Center().toTuple()-center)),
                                  normal=float(np.linalg.norm(f.normalAt().toTuple()-normal)),
                                  area=abs(f.Area()/(np.pi*r*r)-1.),
                                  circles=all(e.geomType() == "CIRCLE" for e in f.Edges())))
    rec["ok"] &= (not faces and rec["shared"] and all(b["ok"] for b in openings)
                  and {s["i"] for s in rec["supports"]} == set(range(5))
                  and all(max(s[k] for k in ("origin", "normal", "axis", "radius")) < 1e-7
                          for s in rec["supports"])
                  and all(q["circles"] and max(q["center"], q["normal"], q["area"]) < 1e-7
                          for q in rec["planes"]))
    return rec


def fixtures():
    base = list(histories())
    for j in (32, 56, 80, 81, 82, 104, 105, 106):
        yield "orders", j, base[j]
    for j, spec in enumerate(cases()):
        yield "sample", j, spec


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for mode, j, spec in fixtures():
            program, _ = model(spec)
            t = program.initial_theta(dtype=torch.float64)
            for edit in (0., 1e-4):
                u = (t.detach()+edit*t.new_tensor(MIX)).tolist()
                row = dict(mode=mode, id=j, edit=edit, x=u, ok=False)
                try:
                    h = program.capture(u, circle_segments=48, height_segments=1)
                    row.update(inspect(Path(folder)/"part.step", h.export_step_bytes(), spec, u))
                except Exception as exc:
                    row["error"] = repr(exc)[:300]
                data["rows"].append(row)
                print(mode, j, edit, row["ok"], row.get("error", ""), flush=True)
                args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
