"""Isolate STEP import orientation from native mesh winding and coordinate encoding."""
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import re
import sys

import cadquery as cq
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.gp import gp_Pnt

from far_profiles import OUT, environment, finite, reference


def shift(src, dest, offset, digits):
    # Only for these simple fixtures. No 2-D pcurves or nested placements.
    def change(match):
        xyz = [Decimal(x) for x in match[1].split(",")]
        assert len(xyz) == 3
        moved = [f"{float(v+delta):.{digits}E}" for v, delta in zip(xyz, offset)]
        return "CARTESIAN_POINT('', ("+", ".join(moved)+"))"
    raw = src.read_text()
    data, count = re.subn(r"CARTESIAN_POINT\('', \(([^)]+)\)\)", change, raw)
    assert count == raw.count("CARTESIAN_POINT") > 0
    dest.write_text(data, encoding="ascii")


def inspect(path, o):
    q = dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    try:
        s = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
        local = s.translate(tuple(-v for v in o))
        q.update(valid=s.isValid(), solids=len(s.Solids()), raw=s.Volume(), local=local.Volume())
        classifier = BRepClass3d_SolidClassifier(local.wrapped)
        for k, pt in [("material", (1, 3, 2)), ("outside", (30, 30, 2))]:
            classifier.Perform(gp_Pnt(*pt), 1e-6)
            q[k] = classifier.State().name
        classifier.PerformInfinitePoint(1e-6)
        q["infinite"] = classifier.State().name
    except Exception as exc:
        q["exception"] = repr(exc)
    return q


def main(version):
    source = json.loads((OUT/f"far_fit{version}.json").read_bytes())["trials"]
    root = Path(f"target/occt_inner/far_step{version}")
    rows = []
    for i, trial in enumerate(source):
        if trial["t"] != 1e9:
            continue
        kind = trial["kind"]
        ctrl = reference(kind, trial["steps"][-1]["x"])
        offset = (10**9, -2*10**9, 3*10**9)
        base = root/f"fit{i}_0.step"
        far = root/f"fit{i}_1000000000.step"
        shifted = root/f"shift{i}.step"
        shift(far, shifted, tuple(-x for x in offset), 16)
        compare = dict(native=inspect(far, offset), local_native=inspect(base, (0,0,0)),
                       shifted=inspect(shifted, (0,0,0)))
        for digits in (15, 16, 17):
            copy = root/f"move{i}_{digits}.step"
            shift(base, copy, offset, digits)
            compare[f"move_{digits+1}"] = inspect(copy, offset)
        cqpath = root/f"cq{i}.step"
        ctrl.translate(offset).exportStep(str(cqpath))
        compare["occt"] = inspect(cqpath, offset)
        rows.append(dict(index=i, kind=kind, expected=ctrl.Volume(), compare=compare))
        print(i, {name: (round(q.get("local",0), 5),q.get("infinite")) for name,q in compare.items()})
    (OUT/f"far_frame{version}.json").write_text(json.dumps(
        dict(environment=environment(), rows=finite(rows)), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
