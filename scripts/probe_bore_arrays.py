"""Screen deeper through-cut histories on well-separated hole patterns."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
import solidgrad._solidgrad
from validate_opening_replay import measure, valid
from validate_roof_cuts import moments
from validate_spline_exchange import compare


def cases():
    for nx, ny in ((2, 2), (3, 2), (3, 3), (4, 3)):
        centers = [(12*(i+.5)/nx, 10*(j+.5)/ny) for j in range(ny) for i in range(nx)]
        for count in ([3, 4] if nx == 2 else [len(centers)]):
            for pose in (False, True):
                x = [8., *([1., -.5, 1.8, -1.2] if pose else [2.]*4)]
                for a, b in centers[:count]:
                    x.extend([a, b, .75])
                x.extend([27., -31.] if pose else [0., 0.])
                yield dict(grid=[nx, ny], x=x, order=list(range(count)))


def model(x, order, *, blind=False):
    m = dc.Model()
    p = [m.param(f"p{i}", v) for i, v in enumerate(x)]
    part = m.bicubic_block(12., 10., p[0], p[1:5])
    for i in order:
        a, b, r = p[5+3*i:8+3*i]
        part = part.difference(m.cylinder(r, 9. if blind and i == order[-1] else 30.).translate(a, b, -5.))
    return m.compile(part.rotate(p[-2], 0., 0.).rotate(0., 0., p[-1]))


def reference(x):
    def single(tool):
        return moments([*x[:5], *tool, *x[-2:]], True)

    # Each one-hole integral includes the full stock once.
    full, center = single([0., 0., 0.])
    volume = (1-(len(x)-7)//3)*full
    first = volume*center
    for i in range(5, len(x)-2, 3):
        v, c = single(x[i:i+3])
        volume += v
        first += v*c
    return volume, first/volume


def screen(row, path):
    x, order = row["x"], row["order"]
    p = model(x, order)
    volume, center = reference(x)
    row["expected_mm3"] = float(volume)
    try:
        step = p.export_step(x, path)
        q = row["step"] = compare(step, volume, center)
        solid = cq.importers.importStep(str(step)).val()
        q["wires"] = sorted(len(f.innerWires()) for f in solid.Faces() if f.innerWires())
        q["ok"] = q["ok"] and q["wires"] == [len(order)]*2
    except Exception as exc:
        row["step"] = dict(ok=False, error=repr(exc)[:400])
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    for n in (24, 48):
        try:
            v, f, normals, attr, _, meta = p.forward_with_normals(
                t, circle_segments=n, mesh_dtype=t.dtype, retain_handle=True)
            stats = meta.handle.analytical_seeding_stats()
            q = measure(v.detach(), f, normals.detach(), attr)
            rel = abs(q["signed_mm3"]/volume-1)
            row[str(n)] = dict(**q, seeding=stats, volume_rel=float(rel),
                               ok=valid(q) and rel < .01 and stats["local_probe_steps"] == 0
                               and stats["full_fallback_params"] == 0)
        except Exception as exc:
            row[str(n)] = dict(ok=False, error=repr(exc)[:400])
    return all(row[key]["ok"] for key in ("step", "24", "48"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, row in enumerate(cases()):
            row["ok"] = screen(row, Path(tmp)/f"{i}.step")
            report["rows"].append(row)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(i, len(row["order"]), row["ok"], row["24"].get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in report["rows"])))
