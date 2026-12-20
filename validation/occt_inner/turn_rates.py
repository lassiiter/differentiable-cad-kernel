"""Probe-step sensitivity for exact frustum motion, including moved sketch frames."""
import json
import sys

import cadquery as cq
import solidgrad
from solidgrad.expr import cos, sin
import numpy as np
import torch

from axial_scale import geometry, OUT
from models import environment, SCRATCH, serialize
from operations import attempt, mesh_check
from trim_fields import check_model

NAMES = ["base", "rim", "height", "yaw_rad", "tilt_rad", "origin_x", "sweep_deg"]
STEPS = [1e-3, 1e-6, 1e-9]
TOL = 1e-6


def program(x):
    m = solidgrad.Model()
    a, b, h, yaw, tilt, dx, *sweep = [m.param(k, v) for k, v in zip(NAMES, x)]
    origin = (dx, -2., 1.)
    axis = (0., -sin(tilt), cos(tilt))
    radial = (cos(yaw), sin(yaw)*cos(tilt), sin(yaw)*sin(tilt))
    part = m.revolve([(0., 0.), (a, 0.), (b, h), (0., h)], origin=origin,
                     x_dir=radial, y_dir=axis, axis_origin=origin, axis_dir=axis,
                     angle_deg=sweep[0] if sweep else 360.)
    return m.compile(part)


def reference(x):
    a, b, h, yaw, tilt, dx, *sweep = x
    s = (cq.Workplane("XZ").polyline([(0., 0.), (a, 0.), (b, h), (0., h)])
         .close().revolve(sweep[0] if sweep else 360., (0, 0), (0, 1)).val()
         .rotate((0, 0, 0), (0, 0, 1), np.rad2deg(yaw))
         .rotate((0, 0, 0), (1, 0, 0), np.rad2deg(tilt)).translate((dx, -2., 1.)))
    assert s.isValid() and len(s.Solids()) == 1
    return s


def motion(x, v):
    a, b, h, yaw, tilt, dx, *sweep = x
    p = v - [dx, -2., 1.]
    axis = np.array([0., -np.sin(tilt), np.cos(tilt)])
    z = p @ axis
    radial = p - np.outer(z, axis)
    rho = np.linalg.norm(radial, axis=1)
    unit = np.zeros_like(radial)
    rim = rho > 1e-8
    unit[rim] = radial[rim]/rho[rim, None]
    t = z[:, None]/h
    assert abs(rho[rim] - (a+(b-a)*t[rim, 0])).max() < 1e-7
    spin = np.cross(axis, p)
    jac = [(1-t)*unit, t*unit, t*axis, spin, np.cross([1., 0., 0.], p),
           np.broadcast_to([1., 0., 0.], p.shape)]
    if sweep:
        start = np.array([np.cos(yaw), np.sin(yaw)*np.cos(tilt), np.sin(yaw)*np.sin(tilt)])
        angle = np.arctan2(unit @ np.cross(axis, start), unit @ start)
        angle[angle < -1e-8] += 2*np.pi
        fraction = angle/np.deg2rad(sweep[0])
        assert fraction.min() > -1e-7 and fraction.max() < 1+1e-7
        jac.append(spin * np.deg2rad(fraction[:, None]))
    return np.array(jac)


def check(p, x, step):
    q = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    v, _, meta = p(q, circle_segments=64, height_segments=2, mesh_dtype=torch.float64,
                   probe_h=step, retain_handle=True)
    expected = motion(x, v.detach().numpy())
    got = np.stack([np.frombuffer(meta.handle.forward_velocities_bytes(i, step), np.float64)
                    .reshape(-1, 3) for i in range(len(x))])
    diff = np.linalg.norm(got-expected, axis=2)
    ix = np.unravel_index(diff.argmax(), diff.shape)
    w = np.random.default_rng(37091).normal(size=(3, *v.shape))
    w /= np.linalg.norm(w, axis=(1, 2), keepdims=True)
    target = np.einsum("ijk,ljk->li", expected, w)
    jac = np.array([torch.autograd.grad((v*torch.tensor(row)).sum(), q,
                    retain_graph=True)[0].numpy() for row in w])
    return dict(count=len(v), max_by_param=diff.max(axis=1), worst=ix,
                analytical=expected[ix], native=got[ix], target=target, jac=jac,
                max_reverse=abs(jac-target).max(), ok=diff.max()<TOL and abs(jac-target).max()<TOL)


def run(version):
    rows = []
    SCRATCH.mkdir(parents=True, exist_ok=True)
    for b in (3., 7.95, 7.9995, 8.0005, 11.):
        for sweep in ([], [227.5]):
            x = np.array([8., b, 18., .27, -.42, 3.5, *sweep])
            p = program(x)
            ref = reference(x)
            path = SCRATCH / f"turn_rates{version}_{len(rows)}.step"
            row = dict(x=x, step=attempt(lambda: geometry(p, x, path, ref)),
                       mesh=attempt(lambda: mesh_check(p, x, ref)))
            row["rates"] = [attempt(lambda: check(p, x, step)) for step in STEPS]
            row["fields"] = attempt(lambda: check_model(dict(x=x), 64, "roundoff", p, NAMES[:len(x)],
                                                         steps=(1e-5, 5e-6)))
            checks = [row[k] for k in ("step", "mesh", "fields")] + row["rates"]
            row["ok"] = all(a["ok"] for a in checks)
            rows.append(row)
            print(b, sweep, [a["ok"] for a in checks], flush=True)
    data = dict(environment=environment(), names=NAMES, steps=STEPS, tolerance=TOL, rows=rows)
    (OUT/f"turn_rates{version}.json").write_text(
        json.dumps(data, default=serialize, allow_nan=False, indent=2)+"\n")
    return all(a["ok"] for a in rows)


if __name__ == "__main__":
    raise SystemExit(int(not run(sys.argv[1])))
