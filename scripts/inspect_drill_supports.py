"""Compare STEP cylinder orientation and placement in the physical part frame."""

import argparse
import hashlib
import json
from pathlib import Path
import tempfile

import cadquery as cq
import numpy as np
import torch

from validate_separated_motion import header, inputs, MIX, model, ORIGIN, tool, trig


def inspect(shape, x):
    big, _, pose, tx = x[:4]
    shape = shape.translate((-tx, 0., 0.)).rotate(ORIGIN, (1., 0., 0.), -pose)
    expected = [(big, 1., np.zeros(3), np.array([0., 0., 1.]))]
    for i in range(2):
        r, y, z, _, tilt, _, _, angle = tool(x, i)
        c, s = trig(tilt)
        a, b = trig(angle)
        expected.append((r, -1., np.array([-b*y, a*y, z]), np.array([a*c, b*c, s])))
    return cylinder_errors(shape, expected)


def cylinder_errors(shape, expected):
    records = []
    for face in shape.Faces():
        if face.geomType() != "CYLINDER":
            continue
        cylinder = face._geomAdaptor().Cylinder()
        r = cylinder.Radius()
        i = min(range(len(expected)), key=lambda j: abs(expected[j][0]-r))
        radius, sign, center, axis = expected[i]
        origin = np.array(cylinder.Location().Coord())
        direction = np.array(cylinder.Axis().Direction().Coord())
        # Evaluate the oriented support itself. The trim need not contain
        # its parametric origin. Radius and axis only specify the carrier.
        normal, p = face.normalAt(0., 0.)
        arm = np.array(p.toTuple())-center
        unit = (arm-axis*np.dot(axis, arm))/radius
        records.append(dict(i=i, radius=abs(r-radius), origin=float(np.linalg.norm(np.cross(origin-center, axis))),
                            axis=float(np.linalg.norm(np.cross(direction, axis))),
                            normal=float(np.linalg.norm(normal.toTuple()-sign*unit))))
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"bar.step"
        for name in ("motion", "draws", "confirmation"):
            for j, (x, order) in enumerate(inputs(name == "draws", name == "confirmation")):
                p = model(x, order)
                t = p.initial_theta(dtype=torch.float64)
                for index, u in enumerate((t.detach(), t.detach()+t.new_tensor(MIX)*1e-4)):
                    row = dict(name=name, id=j, edit=index)
                    try:
                        p.export_step(u, path)
                        row["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
                        shape, = cq.importers.importStep(str(path)).vals()
                        row["supports"] = inspect(shape, u.tolist())
                    except Exception as exc:
                        row["error"] = repr(exc)[:300]
                    result["rows"].append(row)
                    print(name, j, index, row.get("error", ""), flush=True)
                    args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")
