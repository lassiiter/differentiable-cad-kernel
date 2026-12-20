"""Multi-parameter cross-drill derivatives, including the extra tool seam."""

import argparse
import json
import math
from pathlib import Path
import random
import tempfile

import cadquery as cq
from scipy.integrate import quad
import torch

import solidgrad as dc
from probe_cross_drill import header, measure as step_measure
from validate_bore_arrays import analytical, measure, valid, vectors
from validate_cross_drill import topology

NAMES = ("stock", "radius", "offset", "height", "spin", "pose", "tx")
MIXED = (.3, -.7, .4, .25, 1.1, -.8, .6)
SEED = 582017


def cases(reserved):
    if not reserved:
        for y, sign in ((.35, 1), (-3.4, -1), (3.49, 1), (-.35, -1)):
            yield [5., 1.5, y, 8., 19., 13., -2.], sign
        return
    draw = random.Random(SEED).uniform
    for i in range(12):
        stock, r = draw(4.65, 5.8), draw(1.1, 1.55)
        y = (-1)**(i//2)*draw(.12, .75)*(stock-r)
        yield [stock, r, y, draw(5., 11.), draw(10., 60.), draw(-40., 40.), draw(-4., 4.)], (-1)**i


def model(x, sign):
    m = dc.Model()
    stock, r, y, z, spin, angle, tx = [m.param(k, v) for k, v in zip(NAMES, x, strict=True)]
    body = m.cylinder(stock, 16., segments=48)
    drill = m.cylinder(r, 14., segments=48).rotate(0., sign*90., spin).translate(-7.*sign, y, z)
    return m.compile((body-drill).rotate(angle, 0., 0.).translate(tx, 0., 0.))


def expected(x):
    big, r, y = x[:3]
    def f(t):
        return math.cos(t)**2*math.sqrt(big*big-(y+r*math.sin(t))**2)
    return 16*math.pi*big*big-4*r*r*quad(f, -math.pi/2, math.pi/2, epsabs=1e-12, epsrel=1e-13)[0]


def oracle(x, sign, v, velocity, direction):
    big, r, y, z, spin, pose, tx = x
    db, dr, dy, dz, ds, dp, dt = direction
    c, s = math.cos(math.radians(pose)), math.sin(math.radians(pose))
    a, b, h = v.T
    u, w, l = a-tx, c*b+s*h, c*h-s*b
    mask = ((torch.hypot(u, w)-big).abs() < 1e-8) & ((torch.hypot(w-y, l-z)-r).abs() < 1e-8)
    u, w, l = u[mask], w[mask], l[mask]
    # Only the extra tool station rotates about the drill axis.
    ny, nz = (w-y)/r, (l-z)/r
    seam = torch.hypot(ny-math.sin(math.radians(spin)), nz+sign*math.cos(math.radians(spin))) < 1e-8
    rate = sign*math.radians(ds)*seam.to(v.dtype)
    dw, dl = dy+dr*ny-rate*r*nz, dz+dr*nz+rate*r*ny
    du = (big*db-w*dw)/u
    angular = math.radians(dp)
    predicted = torch.stack((du+dt, c*dw-s*dl-angular*h[mask], s*dw+c*dl+angular*b[mask]), dim=1)
    return dict(trim=len(u), seams=int(seam.sum()), error=float((velocity[mask]-predicted).abs().max()))


def run(row, path):
    x, sign, n = row["x"], row["sign"], row["segments"]
    p = model(x, sign)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=n, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, m, a, _, meta = sample(t)
    handle = meta.handle
    row["mesh"] = measure(v.detach(), f, m.detach(), a)
    row["seeding"] = handle.analytical_seeding_stats()
    row["steps"] = []
    mix = t.new_tensor(MIXED)
    for u in (t.detach(), t.detach()+mix*1e-4):
        step = dict(ok=False)
        row["steps"].append(step)
        try:
            p.export_step(u, path)
            step.update(step_measure(cq.importers.importStep(str(path)).val(), expected(u.tolist())))
            step["shared"] = topology(path.read_bytes())
            step["ok"] &= step["shared"]
        except Exception as exc:
            step["error"] = repr(exc)[:300]

    probe_directions(row, t, (v, f, m, a), meta, sample, NAMES, mix, oracle)


def probe_directions(row, t, mesh, meta, sample, names, mix, oracle, *, seams=2):
    """Compare the same mesh contractions, handles and layouts across drill families."""
    x, sign = row["x"], row["sign"]
    v, f, m, a = mesh
    handle = meta.handle
    rng = torch.Generator().manual_seed(289)
    w, z = [torch.randn(q.shape, dtype=t.dtype, generator=rng)/len(q) for q in (v, m)]
    gv, = torch.autograd.grad((v*w).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((m*z).sum(), t)
    rates = torch.stack([vectors(handle.forward_velocities_bytes(i)) for i in range(len(x))])
    row["probes"] = []
    for label, direction in zip((*names, "mixed"), (*torch.eye(len(x), dtype=t.dtype), mix), strict=True):
        velocity = (rates*direction[:, None, None]).sum(0)
        ref = oracle(x, sign, v.detach(), velocity, direction.tolist())
        for h in (5e-6, 1e-6):
            q = dict(name=label, h=h, reference=ref, ends=[], ok=False)
            row["probes"].append(q)
            data = []
            for side in (1, -1):
                u = t.detach()+side*h*direction
                e = dict(side=side, ok=False)
                q["ends"].append(e)
                try:
                    fresh = sample(u)
                    e.update(mesh=valid(measure(*fresh[:4])), layout=handle.same_mesh_layout(fresh[-1].handle),
                             signature=meta.signature == fresh[-1].signature)
                    fv = vectors(handle.evaluate_frozen_f64_bytes(u.tolist()))
                    fn = vectors(handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
                    e["replay"] = valid(measure(fv, f, fn, a))
                    if e["layout"]:
                        e.update(position=float((fresh[0]-fv).abs().max()), normal=float((fresh[2]-fn).abs().max()))
                        e["ok"] = (e["mesh"] and e["replay"] and e["signature"] and
                                   max(e["position"], e["normal"]) < 1e-7)
                    data.append((fresh[0], fresh[2], fv, fn))
                except Exception as exc:
                    e["error"] = repr(exc)[:300]
            if not all(e["ok"] for e in q["ends"]):
                continue
            errors = q["errors"] = dict(adjoint=float(abs(gv@direction-(w*velocity).sum())))
            for i, prefix in [(0, "fresh"), (2, "frozen")]:
                dv, dn = [(data[0][j]-data[1][j])/(2*h) for j in (i, i+1)]
                errors[prefix+"_velocity"] = float((velocity-dv).abs().max())
                errors[prefix+"_position"] = float(abs(gv@direction-(w*dv).sum()))
                errors[prefix+"_normal"] = float(abs(gn@direction-(z*dn).sum()))
            q["ok"] = max(errors.values()) < 1e-6 and ref["seams"] == seams and ref["error"] < 1e-6
    row["ok"] = (valid(row["mesh"]) and analytical(row["seeding"]) and
                 all(q["ok"] for q in row["probes"]+row["steps"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    result = dict(**header(), seed=SEED if args.reserved else None, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for index, (params, sign) in enumerate(cases(args.reserved)):
            for resolution in (24, 48):
                item = dict(id=index, x=params, sign=sign, segments=resolution, ok=False)
                try:
                    run(item, Path(folder)/"part.step")
                except Exception as exc:
                    item["error"] = repr(exc)[:300]
                result["rows"].append(item)
                print(index, resolution, item["ok"], item.get("error", ""), flush=True)
                args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")
