"""Compare OCCT entity tolerances after native and CadQuery STEP round trips."""
import json
from pathlib import Path
import sys

import cadquery as cq
import solidgrad
from OCP.BRep import BRep_Tool

from models import SCRATCH, environment, serialize
from operations import START, attempt, build, reference

SCREEN_MM = 1e-5


def inspect(body):
    stats = {}
    for label, entities in [("vertex", body.Vertices()), ("edge", body.Edges()),
                            ("face", body.Faces())]:
        values = [BRep_Tool.Tolerance_s(e.wrapped) for e in entities]
        worst = entities[values.index(max(values))]
        stats[label] = dict(n=len(values), above=sum(v > SCREEN_MM for v in values),
                            max_mm=max(values), worst_kind=worst.geomType(),
                            worst_center=worst.Center().toTuple())
    return dict(valid=body.isValid(), solids=len(body.Solids()), shells=len(body.Shells()),
                stats=stats, max_mm=max(t["max_mm"] for t in stats.values()))


def compare(kind, v):
    m = solidgrad.Model()
    p = m.compile(build(kind, m.param("t", v), m))
    ref = reference(kind, v)
    source = inspect(ref)
    def read(path):
        return inspect(cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals()))
    path = SCRATCH/f"tol_{kind}.step"
    cq.exporters.export(ref, str(path))
    occt = read(path)
    p.export_step([v], path)
    native = read(path)
    valid = all(d["valid"] and d["solids"] == source["solids"] and d["shells"] == source["shells"]
                for d in (occt, native))
    return dict(source=source, occt=occt, native=native, valid=valid,
                ok=valid and native["max_mm"] <= SCREEN_MM)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    data = dict(environment=environment(), screen_mm=SCREEN_MM, cases=[])
    for kind, v in START.items():
        row = attempt(lambda: compare(kind, v))
        row.update(kind=kind, parameter=v)
        data["cases"].append(row)
        print(kind, row["ok"], row.get("exception", ""),
              [row.get(k, {}).get("max_mm") for k in ("source", "occt", "native")], flush=True)
        out.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in data["cases"])))
