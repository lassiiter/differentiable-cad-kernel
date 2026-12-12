"""Reproducible OCCT-written assembly controls with independent world geometry."""
import hashlib
import json
from pathlib import Path
import re

import cadquery as cq
import numpy as np
from models import environment
from rational_reference import OUT

ROOT = Path("target/occt_inner/assemblies169")


def build():
    ROOT.mkdir(exist_ok=True)
    block = cq.Solid.makeBox(7, 5, 3)
    repeat = cq.Assembly(name="Main")
    for i in range(3):
        repeat.add(block, name=f"Block{i}", loc=cq.Location((10*i, 2*i, 3*i), (0, 0, 1), 30*i))
    repeat.export(str(ROOT/"repeat.step"))
    nested = cq.Assembly(name="Root")
    nested.add(repeat, name="Arm", loc=cq.Location((-5, 6, 17), (1, 2, 0), 47))
    nested.add(block, name="Foot", loc=cq.Location((11, -21, 4), (1, 0, 0), 90))
    nested.export(str(ROOT/"nested.step"))
    scattered = cq.Assembly(name="Many")
    rng = np.random.default_rng(169)
    for i in range(12):
        xyz = tuple(rng.uniform(-200, 200, 3))
        axis = tuple(rng.normal(size=3))
        loc = cq.Location(xyz, axis, rng.uniform(-179, 179))
        scattered.add(block, name=f"member{i}", loc=loc)
    scattered.export(str(ROOT/"scattered.step"))

    # Keep the original geometry. Change only assembly references in variants.
    txt = (ROOT/"repeat.step").read_text()
    assert txt.count("REPRESENTATION_RELATIONSHIP('','',#40,#10)") == 3
    assert txt.count("ITEM_DEFINED_TRANSFORMATION('','',#11,") == 3
    # Child reference rotated 90 degrees about Y and translated.
    child = """#501 = CARTESIAN_POINT('',(2.,-3.,5.));
#502 = DIRECTION('',(1.,0.,0.));
#503 = DIRECTION('',(0.,0.,-1.));
#504 = AXIS2_PLACEMENT_3D('',#501,#502,#503);
"""
    changed = txt.replace("ENDSEC;\nEND-ISO", child+"ENDSEC;\nEND-ISO")
    changed = changed.replace("(#11,#41)", "(#504,#41)")
    changed = changed.replace("ITEM_DEFINED_TRANSFORMATION('','',#11,", "ITEM_DEFINED_TRANSFORMATION('','',#504,")
    (ROOT/"child.step").write_text(changed, encoding="ascii")
    (ROOT/"second.step").write_text(changed.replace("(#504,#41)", "(#11,#504,#41)"), encoding="ascii")
    # The context links define which copy gets which transform.
    permuted = txt.replace("#377,#379", "#377,#390").replace("#388,#390", "#388,#379")
    assert permuted != txt
    (ROOT/"permuted.step").write_text(permuted, encoding="ascii")
    # Swap relationship direction and the paired placement items together.
    flipped = changed.replace("RELATIONSHIP('','',#40,#10)", "RELATIONSHIP('','',#10,#40)")
    flipped = re.sub(r"(ITEM_DEFINED_TRANSFORMATION\('','',)#504,(#\d+)", r"\1\2,#504", flipped)
    (ROOT/"parent.step").write_text(flipped, encoding="ascii")
    metr = txt.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT($,.METRE.)")
    assert metr != txt
    (ROOT/"metres.step").write_text(metr, encoding="ascii")


def measure(path):
    shapes = cq.importers.importStep(str(path)).vals()
    solids = [s for shape in shapes for s in shape.Solids()]
    assert all(s.isValid() and len(s.Vertices()) == 8 and s.Volume() > 0 for s in solids)
    return dict(hash=hashlib.sha256(path.read_bytes()).hexdigest(),
                centers=[s.Center().toTuple() for s in solids], volumes=[s.Volume() for s in solids],
                vertices=[sorted(v.toTuple() for v in s.Vertices()) for s in solids])


if __name__ == "__main__":
    build()
    cases = {f.name: measure(f) for f in sorted(ROOT.glob("*.step"))}
    for name, case in cases.items():
        print(name, len(case["centers"]), np.round(case["centers"][:3], 5).tolist())
    (OUT/"assembly_reference169.json").write_text(json.dumps(
        dict(environment=environment(), cases=cases), indent=2, allow_nan=False)+"\n")
