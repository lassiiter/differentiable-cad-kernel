"""Check parallel ruled lofts against the determinant of their section maps."""

import argparse
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import random
import resource
import statistics
import subprocess
import tempfile
import time

import cadquery as cq
import torch

import solidgrad as dc
import solidgrad._solidgrad


def cases(reserved):
    if not reserved:
        for scale, ratio, n in [(.25, .35, 3), (1., 2.2, 4), (10., .72, 7)]:
            for angle in [0., 90., 173., 180., None]:
                yield n, scale, ratio, angle, 0., 0., 0., 0.
        return
    rng = random.Random(961075)
    for _ in range(12):
        n = rng.randint(3, 8)
        scale = 10**rng.uniform(-.6, 1.)
        ratio = rng.uniform(.3, 2.5)
        pose = [rng.uniform(-60, 60), rng.uniform(-60, 60),
                rng.uniform(-4, 4), rng.uniform(-4, 4)]
        for angle in (rng.uniform(-150, 150), rng.uniform(166, 178), 180., None):
            yield n, scale, ratio, angle, *pose


def model(x):
    n, scale, ratio, angle, ax, ay, dx, dy = x
    m = dc.Model()
    h = m.param("height", 10.*scale)
    base = [(3*scale*math.cos(math.tau*i/n), 2*scale*math.sin(math.tau*i/n))
            for i in range(n)]
    if angle is None:
        upper = [(ratio*u, -ratio*v) for u, v in base]
    else:
        c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
        upper = [(ratio*(c*u-s*v), ratio*(s*u+c*v)) for u, v in base]
    shape = m.loft([dict(points=base),
                    dict(points=upper, origin=(dx*scale, dy*scale, h))])
    return m.compile(shape.rotate(ax, 0, 0).rotate(0, ay, 0))


def check(folder, x):
    n, scale, ratio, angle = x[:4]
    regular = angle is not None and angle != 180.
    row = dict(x=x, regular=regular, ok=False)
    if regular:
        # Integrate det((1-t)I + t s R) over [0,1].
        area = 3*n*scale**2*math.sin(math.tau/n)
        dh = area*(1+ratio**2+ratio*math.cos(math.radians(angle)))/3
        row["expected_dh"] = dh
    else:
        row["collapse_fraction"] = 1/(1+ratio)
    p = model(x)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    times = []
    for _ in range(6):
        start = time.perf_counter()
        try:
            v, f, meta = p.forward(t, circle_segments=32, mesh_dtype=torch.float64,
                                   retain_handle=True)
        except dc.CadBuildError as exc:
            row["build_error"] = str(exc)
        times.append(1000*(time.perf_counter()-start))
    row["forward_ms"] = statistics.median(times[1:])
    if "build_error" not in row:
        a, b, c = v[f.long()].unbind(1)
        volume = (a*torch.cross(b, c, dim=1)).sum()/6
        row.update(mesh_mm3=volume.item(), vertices=len(v), triangles=len(f))
        if regular:
            row["mesh_rel"] = abs(volume.item()/(dh*t.item())-1)
            try:
                grad = torch.autograd.grad(volume, t)[0].item()
                row.update(dh=grad, dh_rel=abs(grad/dh-1))
                edit = t.detach()*1.125
                p.forward(edit, circle_segments=32, expected_signature=meta.signature)
            except dc.SolidGradError as exc:
                row["motion_error"] = str(exc)
    for key, factor in [("step", 1.), ("edited", 1.125)]:
        try:
            path = p.export_step(t.detach()*factor, folder / "loft.step")
            if regular:
                part = cq.importers.importStep(str(path)).val()
                error = abs(part.Volume(1e-9)/(dh*t.item()*factor)-1)
                row[key] = dict(valid=part.isValid(), solids=len(part.Solids()), volume_rel=error)
            else:
                row[key] = dict(exported=True)
        except dc.CadBuildError as exc:
            row[key] = dict(build_error=str(exc))
        except Exception as exc:
            row[key] = dict(transfer_error=repr(exc))
    if regular:
        row["ok"] = ("motion_error" not in row and
                     max(row.get("mesh_rel", 1.), row.get("dh_rel", 1.)) < .01 and
                     all(r.get("valid") and r["solids"] == 1 and r["volume_rel"] < 1e-6
                         for r in (row["step"], row["edited"])))
    else:
        row["ok"] = all("build_error" in item for item in (row, row["step"], row["edited"]))
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    rows = []
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), reserved=args.reserved, rows=rows)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for x in cases(args.reserved):
            rows.append(check(Path(tmp), x))
            report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    for regular in [True, False]:
        group = [row for row in rows if row["regular"] == regular]
        print("valid" if regular else "collapsed", sum(r["ok"] for r in group), "/", len(group))
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not main()))
