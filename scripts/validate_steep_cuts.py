"""Check the outside edges of steep graph stock with a centered opening."""

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import resource
import subprocess
import tempfile

import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_bicubic_block import cases, rotation
from validate_loft_motion import motion_errors
from validate_roof_cuts import moments
from validate_spline_exchange import compare


def program(x, circle):
    width, depth, h, a, b, c, d, angle = x
    r = .18*min(width, depth)
    m = dc.Model()
    lift = m.param("lift", a)
    pose = m.param("pose", angle)
    stock = m.bicubic_block(width, depth, h, [lift, b, c, d])
    if circle:
        tool = m.cylinder(r, 3*h).translate(width/2, depth/2, -h/2)
    else:
        tool = m.cube(2*r, 2*r, 3*h).translate(width/2-r, depth/2-r, -h/2)
    return m.compile(stock.difference(tool).rotate(0, pose, 0))


def check(row, path):
    x, circle = row["x"], row["circle"]
    width, depth, h, a, b, c, d, angle = x
    r = .18*min(width, depth)
    p = program(x, circle)
    for key, lift, pose in (("edit", a+.1*h, angle+5), ("step", a, angle)):
        vol, center = moments([h, lift, b, c, d, width/2, depth/2, r, 0., 0.],
                              circle, width, depth)
        row[key] = compare(p.export_step([lift, pose], path), vol, rotation(pose) @ center)
    row["volume_mm3"] = vol
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u, count=24):
        v, f, n, attr, _, meta = p.forward_with_normals(
            u, circle_segments=count, mesh_dtype=u.dtype, retain_handle=True)
        if u is t:
            with torch.no_grad():
                a, b, c = v[f.long()].unbind(1)
                tri = torch.cross(b-a, c-a, dim=1)
                length = tri.norm(dim=1)
                cos = ((tri[:, None]*n[attr.long()]).sum(-1)
                       / length.clamp_min(1e-300)[:, None]).min(1).values
                if not torch.isfinite(cos).all():
                    raise ValueError("nonfinite corner comparison")
                volume = float((a*tri).sum()/6)
                edges = torch.cat([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).long()
                idx = edges[:, 0]*len(v)+edges[:, 1]
                rev = edges[:, 1]*len(v)+edges[:, 0]
                row[str(count)] = dict(
                    vertices=len(v), triangles=len(f),
                    closed=torch.equal(idx.sort().values, rev.sort().values) and len(idx.unique()) == len(idx),
                    min_area_mm2=length.min().item()/2, min_cos=cos.min().item(),
                    bad=int((cos <= 0).sum()), positive=volume > 0., mesh_rel=abs(volume/vol-1))
        return v, f, n, meta

    base = sample(t)
    sample(t, 48)
    sample(t, 96)
    row["differences"] = motion_errors(sample, t, *base)
    return (row["step"]["ok"] and row["edit"]["ok"] and row["48"]["mesh_rel"] < .01
            and all(row[n]["closed"] and row[n]["positive"] and row[n]["min_area_mm2"] > 0
                    and row[n]["bad"] == 0 for n in ("24", "48", "96"))
            and all(e < 1e-6 for s in row["differences"] for k, e in s.items() if k != "delta"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    seed = 653117 if args.reserved else 317293
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), seed=seed, rows=[])
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for i, x in enumerate(cases(True, seed)):
            for circle in (False, True):
                row = dict(id=i, circle=circle, x=x, ok=False)
                try:
                    row["ok"] = check(row, Path(tmp)/"cut.step")
                except Exception as exc:
                    row["error"] = repr(exc)[:400]
                report["rows"].append(row)
                report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
                print(i, circle, row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))
