"""Inspect tangent box fillets and selective radius limits before changing routing."""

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
from probe_chamfer_limits import cases
from validate_bore_arrays import motion
from validate_opening_replay import measure
import torch


def selection(r):
    m = dc.Model()
    x = r["x"]
    t = [m.param(f"x{i}", v) for i, v in enumerate(x)]
    stock = m.cube(*t[:3]).rotate(t[4], 0., 0.).rotate(0., 0., t[5]).translate(*t[6:])
    return m.compile(stock.fillet_edges(t[3], **r["query"]))


def fixtures():
    for c in cases():
        if c["reason"] == "negative":
            yield dict(axis=c["axis"], count=c["count"], query=c["query"],
                       x=[12., 10., 8., 1.25, 0., 0., 0., 0., 0.], reason="regular")
        elif c["reason"] in ("collapse", "overcut"):
            yield dict(axis=c["axis"], count=c["count"], query=c["query"],
                       x=[12., 10., 8., c["size_mm"], 0., 0., 0., 0., 0.], reason=c["reason"])


def evaluate(row, path):
    p = selection(row)
    x = row["x"]
    for name, action in (("capture", lambda: p.capture(x, retain_for_grad=False)),
                         ("step", lambda: p.export_step(x, path))):
        try:
            result = action()
        except dc.CadBuildError as exc:
            row[name] = dict(accepted=False, error=str(exc)[:400])
            continue
        q = row[name] = dict(accepted=True)
        try:
            if name == "step":
                solid = cq.importers.importStep(str(result)).val()
                pts = np.array([v.Center().toTuple() for v in solid.Vertices()])
                q.update(valid=solid.isValid(), solids=len(solid.Solids()), faces=len(solid.Faces()),
                         edges=len(solid.Edges()), vertices=len(pts), mm3=solid.Volume(1e-9),
                         cylinders=sum(f.geomType() == "CYLINDER" for f in solid.Faces()))
            else:
                t = p.initial_theta(dtype=torch.float64).detach()
                v, f, m, a, *_ = p.forward_with_normals(t, mesh_dtype=t.dtype)
                pts = v.numpy()
                q["mesh"] = measure(v, f, m, a)
            q["outside_mm"] = float(max(0., (-pts).max(), (pts-x[:3]).max()))
        except Exception as exc:
            q["inspection_error"] = repr(exc)[:480]
    if row["reason"] != "regular":
        return not row["capture"]["accepted"] and not row["step"]["accepted"]
    mass = np.prod(x[:3])-row["count"]*x[row["axis"]]*(1-np.pi/4)*x[3]**2
    step = row["step"]
    row["reference_mm3"] = float(mass)
    row["step_ok"] = bool(step.get("valid") and step["solids"] == 1
                          and step["faces"] == 6+row["count"] and step["cylinders"] == row["count"]
                          and abs(step["mm3"]/mass-1) < 1e-8)
    row["segments"] = 24
    return motion(row, p, 24, indices=range(9), check_rounding=True) and row["step_ok"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for j, r in enumerate(fixtures()):
            try:
                r["ok"] = evaluate(r, Path(folder)/f"sel{j}.step")
            except Exception as exc:
                r.update(ok=False, error=repr(exc)[:400])
            data["rows"].append(r)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
            print(j, r["reason"], r["ok"], r.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in data["rows"])))
