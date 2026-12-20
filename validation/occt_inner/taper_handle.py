"""Independent frustum subtraction and handle fusion versus actual STEP output."""
from collections import Counter
import json
from pathlib import Path
import sys
from hashlib import sha256

import cadquery as cq
import solidgrad

from far_axes import environment, OUT, single


def parts(trial):
    p = trial["p"]
    a, b, h = p["base_radius"], p["rim_radius"], p["height"]
    exact = cq.Solid.makeCone(a, b, h).cut(cq.Solid.makeCone(a-3, b-3, h-4, (0, 0, 4)))
    wire = cq.Workplane("XZ", origin=(0, 5, 0)).polyline(trial["outline"]).close().val()
    grip = cq.Solid.extrudeLinear(wire, [], (0, -10, 0))
    m = solidgrad.Model()
    body = m.revolve(trial["section"])
    handle = m.extrude(trial["outline"], (0, -10, 0), origin=(0, 5, 0),
                       x_dir=(1, 0, 0), y_dir=(0, 0, 1))
    return m, body, handle, exact, grip


def stats(s):
    return dict(valid=s.isValid(), solids=len(s.Solids()), shells=len(s.Shells()), volume=s.Volume(),
                area=s.Area(), faces=Counter(f.geomType() for f in s.Faces()),
                edges=Counter(e.geomType() for e in s.Edges()))


def main(n):
    records = []
    for i, case in enumerate(json.loads(Path(__file__).with_name("handle218.json").read_bytes())["trials"]):
        m, body, handle, stock, grip = parts(case)
        ref = stock.fuse(grip)
        for name, part, oracle in [("cup", body, stock), ("grip", handle, grip),
                                   ("join", body.union(handle), ref),
                                   ("reverse", handle.union(body), ref)]:
            path = Path(f"target/occt_inner/handle{n}_{i}_{name}.step")
            row = dict(i=i, name=name, reference=stats(oracle))
            assert row["reference"]["valid"] and row["reference"]["solids"] == 1
            try:
                program = m.compile(part)
                program.export_step([], path)
                row["hash"] = sha256(path.read_bytes()).hexdigest()
                s = single(path)
                row["actual"] = stats(s)
                row["error"] = s.Volume()/oracle.Volume()-1
                row["ok"] = row["actual"]["valid"] and abs(row["error"]) < .0001
                row["mesh"] = [program.capture([], circle_segments=k).volume for k in [96, 192, 384]]
            except Exception as e:
                row.update(exception=repr(e), ok=False)
            records.append(row)
            print(i, name, oracle.Volume(), row.get("actual",{}), row.get("exception","")[:220], flush=True)
    (OUT/f"handle{n}.json").write_text(json.dumps(dict(environment=environment(),rows=records),
                                             indent=2,allow_nan=False)+"\n")
    return all(r["ok"] for r in records)


if __name__ == "__main__":
    raise SystemExit(int(not main(int(sys.argv[1]))))
