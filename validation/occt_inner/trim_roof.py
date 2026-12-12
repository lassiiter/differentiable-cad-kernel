"""Independent trimmed roof fixtures from OCCT."""
import cadquery as cq
from pathlib import Path
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from rational_reference import weighted

ROOT=Path("target/occt_inner/trim")
ROOT.mkdir(exist_ok=True)


def build(mode, z=2., x=3., y=3., w=5., d=4.):
    net = [[(4.*i,10.*j/3,8.+(16*z/9 if i in (1,2) and j in (1,2) else 0.),1.)
            for j in range(4)] for i in range(4)]
    roof=weighted(net,[0.,1.],[0.,1.],3,3)
    f=cq.Face(BRepBuilderAPI_MakeFace(roof,1e-8).Face())
    sides=[s for s in cq.Solid.makeBox(12,10,8).Faces() if s.Center().z<7.99]
    part=cq.Solid.makeSolid(cq.Shell.makeShell(sides+[f]))
    if mode=="rect":
        part=part.cut(cq.Solid.makeBox(w,d,18,(x,y,-1)))
    if mode=="slot":
        part=part.cut(cq.Solid.makeBox(w,12,18,(x,-1,-1)))
    if mode=="notch":
        part=part.cut(cq.Solid.makeBox(w,y+d+1,18,(x,-1,-1)))
    if mode=="round":
        part=part.cut(cq.Solid.makeCylinder(2.,18,(5.5,5,-1)))
    return part


if __name__=="__main__":
    for name in ["whole","rect","notch","round","slot","nurbcyl","metres"]:
        if name=="nurbcyl":
            s=cq.Solid.makeCylinder(3.,6.).toNURBS()
        elif name=="metres":
            s=build("rect").scale(.001)
        else:
            s=build(name)
        p=ROOT/(name+".step")
        s.exportStep(str(p))
        if name=="metres":
            step=p.read_text()
            assert step.count("SI_UNIT(.MILLI.,.METRE.)")==1
            p.write_text(step.replace("SI_UNIT(.MILLI.,.METRE.)","SI_UNIT($,.METRE.)"))
        r=cq.importers.importStep(str(p)).val()
        print(name,s.isValid(),s.Volume(),r.isValid(),r.Volume(),len(r.Solids()),len(r.Faces()))
