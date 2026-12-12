"""Score the fourth STEP generation against rebuilt OCCT controls in two frames."""
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import tempfile

from far_local import check, single, recenter
from far_profiles import OUT, cq, environment, reference


def boundary(a, b):
    shell = cq.Compound.makeCompound(b.Faces())
    pts = list(a.Vertices())
    for e in a.Edges():
        for t in (.25, .5, .75):
            pts.append(cq.Vertex.makeVertex(*e.positionAt(t).toTuple()))
    return dict(samples=len(pts), max_mm=max(v.distance(shell) for v in pts))


def main(version):
    root = Path(f"target/occt_inner/far_export{version}_4")
    fit = json.loads((OUT/"far_fit167.json").read_bytes())["trials"]
    data = json.loads((OUT/f"assembly_repeat{version}.json").read_bytes())["rows"]
    assert len(data) == 100
    rows = []
    with tempfile.TemporaryDirectory(dir=root) as scratch:
        for row in data:
            name = row["name"]
            kind, idx, arg = re.fullmatch(r"(fit|cq|move|shift)(\d+)(?:_(\d+))?\.step", name).groups()
            t = int(arg) if kind == "fit" else (0 if kind == "shift" else 10**9)
            src = root/name
            digest = sha256(src.read_bytes()).hexdigest()
            assert digest == row["hashes"][-1]
            o = (t, -2*t, 3*t)
            rec = dict(name=name, group=kind, t=t, source=digest)
            rows.append(rec)
            try:
                rec["raw"] = check(single(src), o)
            except Exception as err:
                rec["raw"] = dict(ok=False, exception=repr(err))
            dst = Path(scratch)/name
            origin = recenter(src, dst)
            solid = single(dst)
            delta = tuple(float(Decimal(v)-u) for u, v in zip(origin, o))
            trial = fit[int(idx)]
            ctrl = reference(trial["kind"], trial["steps"][-1]["x"]).translate(delta)
            rec.update(offset=list(map(str, origin)), local=check(solid, delta),
                       to_control=boundary(solid, ctrl), from_control=boundary(ctrl, solid),
                       control_volume=ctrl.Volume(), volume_error=solid.Volume()-ctrl.Volume())
    summary = {}
    for group in ("fit", "cq", "move", "shift"):
        b = [q for q in rows if q["group"] == group]
        summary[group] = dict(n=len(b), raw=sum(q["raw"]["ok"] for q in b),
                              local=sum(q["local"]["ok"] for q in b),
                              volume=max(abs(q["volume_error"]) for q in b),
                              samples=sum(q[k]["samples"] for q in b for k in ("to_control", "from_control")),
                              gap=max(q[k]["max_mm"] for q in b for k in ("to_control", "from_control")))
    print(summary)
    (OUT/f"assembly_fourth{version}.json").write_text(json.dumps(
        dict(environment=environment(), summary=summary, rows=rows), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
