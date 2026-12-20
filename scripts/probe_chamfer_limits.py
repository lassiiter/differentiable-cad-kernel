"""Test the edge-collapse boundary and queries outside the regular chamfer domain."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import numpy as np

import solidgrad as dc
import solidgrad._solidgrad


def cases():
    for axis in range(3):
        direction = [float(i == axis) for i in range(3)]
        near = [a*b/2 for a, b in zip(direction, (12., 10., 8.))]
        width = min(d for i, d in enumerate((12., 10., 8.)) if i != axis)
        for count, query, bound in ((1, dict(near=near), width), (4, dict(direction=direction), width/2)):
            for reason, d in (("negative", -.5), ("zero", 0.), ("collapse", bound), ("overcut", bound+.001)):
                yield dict(axis=axis, count=count, query=query, reason=reason, size_mm=d)
    yield dict(axis=None, count=0, query=dict(direction=[1., 1., 1.]), reason="no edges", size_mm=1.)


def evaluate(r, path):
    m = dc.Model()
    d = m.param("setback", r["size_mm"])
    p = m.compile(m.cube(12., 10., 8.).chamfer_edges(d, **r["query"]))
    x = [r["size_mm"]]
    for name, action in (("capture", lambda: p.capture(x, retain_for_grad=False)),
                         ("step", lambda: p.export_step(x, path))):
        try:
            result = action()
            q = r[name] = dict(accepted=True, ok=False)
            try:
                if name == "step":
                    shape = cq.importers.importStep(str(result)).val()
                    points = np.array([v.Center().toTuple() for v in shape.Vertices()])
                    q.update(valid=shape.isValid(), solids=len(shape.Solids()), faces=len(shape.Faces()),
                             mm3=shape.Volume(1e-9))
                else:
                    points = np.frombuffer(result.vertices_f64_bytes(), np.float64).reshape(-1, 3)
                q["outside_stock_mm"] = float(max(0., (-points).max(), (points-[12., 10., 8.]).max()))
            except Exception as exc:
                q["inspection_error"] = repr(exc)[:480]
        except dc.CadBuildError as exc:
            r[name] = dict(accepted=False, error=str(exc)[:480], ok=True)
        except Exception as exc:
            r[name] = dict(ok=False, error=repr(exc)[:480])
    return r["capture"]["ok"] and r["step"]["ok"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for j, row in enumerate(cases()):
            row["ok"] = evaluate(row, Path(tmp)/f"{j}.step")
            report["rows"].append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(j, row["axis"], row["count"], row["reason"], row["ok"], flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))
