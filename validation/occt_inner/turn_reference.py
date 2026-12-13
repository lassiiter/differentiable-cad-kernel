"""Compare workplane and explicit conical OCCT constructions to the exact volume."""
import json
import sys

import cadquery as cq
import numpy as np

from axial_scale import geometry, OUT
from models import environment, SCRATCH, serialize
from operations import attempt
from turn_rates import program, reference


def run(version):
    rates = json.loads((OUT/f"turn_rates{version}.json").read_text())
    doc = dict(environment=environment(), rows=[])
    assert rates["environment"]["sha256"] == doc["environment"]["sha256"]
    SCRATCH.mkdir(parents=True, exist_ok=True)
    for i, row in enumerate(rates["rows"]):
        x = row["x"]
        a, b, h, yaw, tilt, dx, *sweep = x
        angle = sweep[0] if sweep else 360.
        expected = np.pi*h*(a*a+a*b+b*b)/3*angle/360
        cone = (cq.Solid.makeCone(a, b, h, angleDegrees=angle)
                .rotate((0, 0, 0), (0, 0, 1), np.rad2deg(yaw))
                .rotate((0, 0, 0), (1, 0, 0), np.rad2deg(tilt)).translate((dx, -2., 1.)))
        assert cone.isValid() and len(cone.Solids()) == len(cone.Shells()) == 1
        workplane = reference(x)
        def compare(shape):
            return dict(surfaces=[f.geomType() for f in shape.Faces()], volume=shape.Volume(),
                        error=abs(shape.Volume()-expected))
        step = attempt(lambda: geometry(program(x), np.array(x), SCRATCH/f"explicit{version}_{i}.step", cone))
        ok = step["ok"] and abs(cone.Volume()-expected) < 1e-7
        doc["rows"].append(dict(x=x, expected=expected, cone=compare(cone), revolve=compare(workplane),
                                step=step, ok=ok))
        print(i, ok, compare(workplane)["surfaces"], compare(workplane)["error"])
    (OUT/f"turn_reference{version}.json").write_text(
        json.dumps(doc, default=serialize, allow_nan=False, indent=2)+"\n")
    return all(a["ok"] for a in doc["rows"])


if __name__ == "__main__":
    raise SystemExit(int(not run(sys.argv[1])))
