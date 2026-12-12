"""Create independent STEP files in CadQuery for the native reader regression."""
from pathlib import Path
import json
import sys

import cadquery as cq

from offset_shells import ref
from models import SCRATCH, environment

if __name__ == "__main__":
    folder = SCRATCH/"void_reference"
    folder.mkdir(exist_ok=True)
    rows = []
    for kind in ("block", "sphere", "torus", "cylinder", "bore", "multiple"):
        if kind == "multiple":
            obj = cq.Solid.makeBox(40., 24., 18.)
            for center in [(10., 12., 9.), (30., 12., 9.)]:
                obj = obj.cut(cq.Solid.makeSphere(6., center, angleDegrees1=-90))
        else:
            obj = ref(kind, [8., 14., 1.25])
        path = folder/f"{kind}.step"
        obj.exportStep(str(path))
        s = cq.importers.importStep(str(path)).val()
        assert s.isValid() and len(s.Solids()) == 1 and len(s.Shells()) == len(obj.Shells())
        assert abs(s.Volume()/obj.Volume()-1) < 1e-10
        txt = path.read_text()
        row = dict(kind=kind, volume=obj.Volume(), imported=s.Volume(), shells=len(s.Shells()),
                   faces=len(s.Faces()), voids=txt.count("BREP_WITH_VOIDS"),
                   oriented_shells=txt.count("ORIENTED_CLOSED_SHELL"))
        print(row, flush=True)
        rows.append(row)
    Path(sys.argv[1]).write_text(json.dumps(dict(environment=environment(), cases=rows),
                                            indent=2, allow_nan=False)+"\n")
