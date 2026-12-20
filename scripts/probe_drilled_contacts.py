"""Check continuity of normals on shared cap strips using independently imported STEP."""
import argparse
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq

from probe_drilled_edges import chain_cases, header, model, reference


def contacts(shape, spec):
    # Every edge of each torus should be tangent, including the
    # meridians shared with the four horizontal cylinders. On a
    # chamfer only the line generators meet their neighbors smoothly.
    kind = "CONE" if spec["style"] == "chamfer" else "TORUS"
    corners = [f for f in shape.Faces() if f.geomType() == kind]
    if len(corners) != 4:
        raise ValueError("missing corner patches")
    seams = []
    for f in corners:
        for e in f.Edges():
            if kind == "CONE" and e.geomType() != "LINE":
                continue
            other, = [a for a in e.ancestors(shape, "Face").Faces() if not f.isSame(a)]
            errors = []
            for t in (.25, .5, .75):
                p = e.positionAt(t)
                errors.append(math.dist(f.normalAt(p).toTuple(), other.normalAt(p).toTuple()))
            seams.append(dict(kind=e.geomType(), neighbor=other.geomType(), errors=errors))
    return seams


def good(spec, seams):
    bevel = spec["style"] == "chamfer"
    return (len(seams) == (8 if bevel else 16)
            and sum(s["neighbor"] == "PLANE" for s in seams) == (8 if bevel else 4)
            and all(s["kind"] == ("LINE" if bevel else "CIRCLE")
                    and s["neighbor"] in ("PLANE", "CYLINDER") and len(s["errors"]) == 3
                    and max(s["errors"]) < 1e-7 for s in seams))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"cap.step"
        for group in (False, True):
            for spec in chain_cases(group):
                row = dict(spec=spec, ok=False)
                try:
                    p = model(spec)
                    p.export_step(p.initial_theta(), path)
                    row["direct"] = contacts(cq.importers.importStep(str(path)).val(), spec)
                    row["reference"] = contacts(reference(spec, spec["values"]), spec)
                    row["ok"] = all(good(spec, row[label]) for label in ("direct", "reference"))
                except Exception as exc:
                    row["error"] = repr(exc)[:300]
                print(len(data["rows"]), row["ok"], row.get("error", ""), flush=True)
                data["rows"].append(row)
        args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
