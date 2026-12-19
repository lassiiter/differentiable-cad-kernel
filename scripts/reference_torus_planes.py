"""Independent Open CASCADE reference for the cases in validate_torus_planes.py."""

import importlib.metadata
import json
import math
from pathlib import Path
import sys

import cadquery as cq


def reference(case):
    s = case["scale"]
    torus = cq.Solid.makeTorus(5 * s, 2 * s)
    if case["control"] == "hole":
        box = cq.Solid.makeBox(4*s, 4*s, 4*s, (-2*s, -2*s, -2*s))
    else:
        origin = (-15*s, -15*s, (case["offset"] - 20)*s)
        box = cq.Solid.makeBox(30*s, 30*s, 20*s, origin)
        box = box.rotate((0, 0, 0), (1, 0, 0), case["tilt"])
    cut = box.intersect(torus) if case["reverse"] else torus.intersect(box)
    expected = case["expected_mm3"]
    volume = cut.Volume()
    refined = cut.Volume(1e-9)
    valid = cut.isValid()
    count = len(cut.Solids())
    topology_ok = valid and count == int(expected > 0)
    return dict(volume_mm3=volume, refined_mm3=refined, solids=count, valid=valid,
                default_ok=topology_ok and math.isclose(volume, expected, rel_tol=1e-6),
                ok=topology_ok and math.isclose(refined, expected, rel_tol=1e-6))


def run(source, output):
    rows = []
    for case in json.loads(Path(source).read_text())["rows"]:
        row = {k: case[k] for k in ("scale", "tilt", "offset", "reverse", "control", "expected_mm3")}
        try:
            row.update(reference(case))
        except Exception as exc:
            row.update(ok=False, default_ok=False, error=repr(exc))
        rows.append(row)
    versions = {k: importlib.metadata.version(k) for k in ("cadquery", "cadquery-ocp")}
    Path(output).write_text(json.dumps(dict(versions=versions, rows=rows),
                                      allow_nan=False, indent=2) + "\n")
    for group in (False, True):
        subset = [r for r in rows if bool(r["control"]) == group]
        print("controls" if group else "cuts", sum(r["ok"] for r in subset), "/", len(subset))
    return len(rows) == 54 and all(r["ok"] for r in rows)


if __name__ == "__main__":
    sys.exit(0 if run(*sys.argv[1:]) else 1)
