"""Screen drill-radius gradients independently of STEP reconstruction."""

import argparse
import json
import math
from pathlib import Path

from scipy.integrate import quad
import torch

from probe_cross_drill import exact, header, model
from validate_bore_arrays import analytical, measure, valid, vectors
from validate_cross_drill import cases


def slope(y, r):
    # Integrate stock chord length over the drill circumference.
    if abs(y) > 5+r:
        return 0.
    return -2*r*quad(lambda t: math.sqrt(25-(y+r*math.sin(t))**2),
                     0, math.tau, epsabs=1e-11, epsrel=1e-12)[0]


def volume(v, f):
    a, b, c = v[f.long()].unbind(1)
    return (a*torch.cross(b, c, dim=1)).sum()/6


def probe(row, *, convergence=False, section=None):
    y, r, n = row["offset"], row["radius"], row["segments"]
    azimuth = row.get("azimuth", 0.)
    # The offset and radius in a row are expressed before scaling.
    # Differentiate with respect to the physical radius and normalize
    # only the coordinates used by the analytic trim check.
    scale = row.get("scale", 1.)
    p = model(y, row["direction"], row["spin"], azimuth, scale=scale)
    c, s = math.cos(math.radians(azimuth)), math.sin(math.radians(azimuth))
    t = torch.tensor([r*scale], dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=n, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, m, a, _, meta = sample(t)
    handle = meta.handle
    if section is not None:
        row["section"] = section(v, f)
    row["mesh"] = measure(v.detach(), f, m.detach(), a)
    row["seeding"] = handle.analytical_seeding_stats()
    row["target"] = slope(y, r)*scale**2
    row["volume_fd"] = [scale**2*(exact(y, r+h)[0]-exact(y, r-h)[0])/(2*h) for h in (5e-6, 1e-6)]
    (grad,) = torch.autograd.grad(volume(v, f), t, retain_graph=True)
    row["slope"] = grad.item()
    row["slope_error"] = abs(grad.item()-row["target"])/max(abs(row["target"]), 1.)
    rng = torch.Generator().manual_seed(289)
    w, z = [torch.randn(x.shape, dtype=t.dtype, generator=rng)/len(x) for x in (v, m)]
    gv, = torch.autograd.grad((v*w).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((m*z).sum(), t)
    velocity = vectors(handle.forward_velocities_bytes(0))
    # At the drill trim, resolving the axial coordinate at fixed drill
    # angle gives dy/dr = (y_vertex-y)/r, dz/dr = (z_vertex-8)/r.
    # The stock equation determines dx/dr. Test both surface rows and
    # the unconstrained tangential component separately.
    if abs(y) < 5+r:
        x0, y0, z0 = v.detach().T/scale
        x0, y0 = c*x0+s*y0, c*y0-s*x0
        mask = ((torch.hypot(x0, y0)-5).abs() < 1e-8) & ((torch.hypot(y0-y, z0-8)-r).abs() < 1e-8)
        x, b, z0 = x0[mask], y0[mask], z0[mask]
        dy, dz = (b-y)/r, (z0-8)/r
        dx = -b*dy/x
        fixed = torch.stack((c*dx-s*dy, s*dx+c*dy, dz), dim=1)
        vx, vy, vz = velocity[mask].T
        vx, vy = c*vx+s*vy, c*vy-s*vx
        row["trim"] = dict(count=len(x), stock=float(((x*vx+b*vy)/5).abs().max()),
                           drill=float((dy*vy+dz*vz-1).abs().max()),
                           phase=float((dz*vy-dy*vz).abs().max()),
                           velocity=float((velocity[mask]-fixed).abs().max()))
    row["adjoint"] = abs(gv.item()-(velocity*w).sum().item())
    row["probes"] = []
    previous = {}
    steps = (5e-6, 1e-6, 5e-7, 2.5e-7) if convergence else (5e-6, 1e-6)
    for step in steps:
        h = step*scale
        q = dict(h=h, ends=[], ok=False)
        row["probes"].append(q)
        data = []
        for sign in (1, -1):
            u = t.detach()+sign*h
            end = dict(sign=sign)
            q["ends"].append(end)
            try:
                fresh = sample(u)
                end.update(mesh=measure(*fresh[:4]), layout=handle.same_mesh_layout(fresh[-1].handle),
                           signature=meta.signature == fresh[-1].signature)
                fv = vectors(handle.evaluate_frozen_f64_bytes(u.tolist()))
                fn = vectors(handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
                end["replay"] = measure(fv, f, fn, a)
                if end["layout"]:
                    end.update(position=float((fresh[0]-fv).abs().max()),
                               normal=float((fresh[2]-fn).abs().max()))
                data.append((fresh[0], fresh[2], fv, fn))
            except Exception as exc:
                end["error"] = repr(exc)[:300]
        if len(data) != 2:
            continue
        for k, label in [(2, "frozen"), (0, "fresh")]:
            if k == 0 and not all(e["layout"] for e in q["ends"]):
                continue
            dv, dn = [(data[0][i]-data[1][i])/(2*h) for i in (k, k+1)]
            if label == "fresh" and "trim" in row:
                q["fixed_angle_error"] = float((dv[mask]-fixed).abs().max())
            q[label] = dict(velocity=float((velocity-dv).abs().max()),
                            position=abs(gv.item()-(dv*w).sum().item()),
                            normal=abs(gn.item()-(dn*z).sum().item()))
            # Estimate the zero-step limit separately. Keep both raw
            # centered differences and their original pass/fail decisions.
            if convergence and step <= 1e-6:
                if (label, 2*h) in previous:
                    a0, b0 = previous[label, 2*h]
                    rv, rn = (4*dv-a0)/3, (4*dn-b0)/3
                    q.setdefault("richardson", {})[label] = dict(
                        velocity=float((velocity-rv).abs().max()),
                        position=abs(gv.item()-(rv*w).sum().item()),
                        normal=abs(gn.item()-(rn*z).sum().item()))
                previous[label, h] = dv, dn
        q["ok"] = all(e["layout"] and e["signature"] and valid(e["mesh"]) and valid(e["replay"])
                      and max(e["position"], e["normal"]) < 1e-7 for e in q["ends"]) and all(
            max(q[label].values()) < 1e-6 for label in ("frozen", "fresh"))
    row["ok"] = (valid(row["mesh"]) and analytical(row["seeding"]) and row["adjoint"] < 1e-6
                 and row["slope_error"] < .01 and all(q["ok"] for q in row["probes"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = dict(**header(), rows=[])
    for y, direction, spin, r in cases():
        for n in (24, 48):
            item = dict(offset=y, direction=direction, spin=spin, radius=r, segments=n, ok=False)
            try:
                probe(item)
            except Exception as exc:
                item["error"] = repr(exc)[:300]
            result["rows"].append(item)
            print(y, direction, spin, r, n, item["ok"], item.get("slope_error"), flush=True)
            args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")
