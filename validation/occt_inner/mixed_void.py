"""OCCT enclosure with two complete spherical voids and a toroidal void."""
from math import pi
from pathlib import Path
import json
import sys

import cadquery as cq

from models import SCRATCH, environment

if __name__ == "__main__":
    obj = cq.Solid.makeBox(64., 42., 28.)
    for center in [(50., 11., 14.), (50., 31., 14.)]:
        obj = obj.cut(cq.Solid.makeSphere(6., center, angleDegrees1=-90))
    obj = obj.cut(cq.Solid.makeTorus(11., 3., (22., 21., 14.)))
    path = SCRATCH/"void_reference"/"mixed.step"
    obj.exportStep(str(path))
    read = cq.importers.importStep(str(path)).val()
    expected = 64*42*28-8*pi*6**3/3-2*pi*pi*11*3**2
    for solid in (obj, read):
        assert solid.isValid() and len(solid.Solids()) == 1 and len(solid.Shells()) == 4
        assert abs(solid.Volume()/expected-1) < 1e-10
    row = dict(environment=environment(), expected=expected, actual=obj.Volume(),
               read=read.Volume(), shells=len(read.Shells()), faces=len(read.Faces()))
    Path(sys.argv[1]).write_text(json.dumps(row, indent=2, allow_nan=False)+"\n")
    print(expected, obj.Volume(), read.Volume())
