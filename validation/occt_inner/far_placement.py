"""Diagnostic AP214 single-instance wrapper for a local native export."""
import json
from pathlib import Path
import re
import sys

import cadquery as cq
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRep import BRep_Tool

from far_frame import inspect
from far_profiles import OUT, environment, finite


def place(src, dest, offset):
    txt = src.read_text()
    # The local dcad STEP export contains exactly one Product.
    def entity(name):
        ids = re.findall(r"^#(\d+) = "+name+r"\(", txt, re.M)
        assert len(ids) == 1
        return "#"+ids[0]
    pc = entity("PRODUCT_CONTEXT")
    pdc = entity("PRODUCT_DEFINITION_CONTEXT")
    child = entity("PRODUCT_DEFINITION")
    rep = entity("ADVANCED_BREP_SHAPE_REPRESENTATION")
    ctx = re.search(r"^"+rep+r" = .*?,(#\d+)\);", txt, re.M)[1]
    serial = max(int(i) for i in re.findall(r"^#(\d+) =", txt, re.M))
    added = []

    def emit(data):
        key = f"#{serial+len(added)+1}"
        added.append(f"{key} = {data};")
        return key

    def point(xyz):
        data = ", ".join(f"{x:.16E}" for x in xyz)
        return emit(f"CARTESIAN_POINT('',({data}))")

    origin = point([0, 0, 0])
    move = point(offset)
    z = emit("DIRECTION('',(0.,0.,1.))")
    x = emit("DIRECTION('',(1.,0.,0.))")
    base = emit(f"AXIS2_PLACEMENT_3D('',{origin},{z},{x})")
    world = emit(f"AXIS2_PLACEMENT_3D('',{move},{z},{x})")
    prod = emit(f"PRODUCT('Placed','Placed','',({pc}))")
    emit(f"PRODUCT_RELATED_PRODUCT_CATEGORY('part','',({prod}))")
    form = emit(f"PRODUCT_DEFINITION_FORMATION('','',{prod})")
    parent = emit(f"PRODUCT_DEFINITION('design','',{form},{pdc})")
    pshape = emit(f"PRODUCT_DEFINITION_SHAPE('','',{parent})")
    parent_rep = emit(f"SHAPE_REPRESENTATION('',({base},{world}),{ctx})")
    emit(f"SHAPE_DEFINITION_REPRESENTATION({pshape},{parent_rep})")
    nauo = emit(f"NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','Solid','',{parent},{child},$)")
    usage = emit(f"PRODUCT_DEFINITION_SHAPE('Placement','',{nauo})")
    xf = emit(f"ITEM_DEFINED_TRANSFORMATION('','',{base},{world})")
    rel = emit(f"( REPRESENTATION_RELATIONSHIP('','',{rep},{parent_rep}) "
               f"REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION({xf}) SHAPE_REPRESENTATION_RELATIONSHIP() )")
    emit(f"CONTEXT_DEPENDENT_SHAPE_REPRESENTATION({rel},{usage})")
    txt = txt.replace(rep+" = ADVANCED_BREP_SHAPE_REPRESENTATION('',(",
                      rep+f" = ADVANCED_BREP_SHAPE_REPRESENTATION('',({base},")
    dest.write_text(txt.replace("ENDSEC;\nEND-ISO", "\n".join(added)+"\nENDSEC;\nEND-ISO"), encoding="ascii")


def main(version):
    fit = json.loads((OUT/f"far_fit{version}.json").read_bytes())["trials"]
    root = Path(f"target/occt_inner/far_step{version}")
    rows = []
    for i, trial in enumerate(fit):
        t = trial["t"]
        if t == 0:
            continue
        dest = root/f"placed{i}.step"
        offset = (t, -2*t, 3*t)
        place(root/f"fit{i}_0.step", dest, offset)
        q = inspect(dest, offset)
        solid = cq.importers.importStep(str(dest)).val().Solids()[0]
        location = solid.location().toTuple()
        assert location[0] == offset
        detached = solid.located(cq.Location())
        analyzer = BRepCheck_Analyzer(solid.wrapped)
        q.update(location=location, detached_valid=detached.isValid(),
                 detached_volume=detached.Volume(),
                 edge_tolerance=max(BRep_Tool.Tolerance_s(e.wrapped) for e in solid.Edges()),
                 face_status=[e.name for face in solid.Faces()
                              for e in analyzer.Result(face.wrapped).Status()])
        print(i, q)
        rows.append(dict(index=i, t=t, **q))
    (OUT/f"far_placement{version}.json").write_text(json.dumps(
        dict(environment=environment(), rows=finite(rows)), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
