"""Check the M3 Rust optimizer's printed trajectory and a separate dcad program."""
import json
import math
from pathlib import Path
import re
import sys

import cadquery as cq
import solidgrad
import numpy as np
from scipy.optimize import brentq
import torch

from models import SCRATCH, environment, exact, moments, serialize
from operations import step_check
from fixture_summary import text


def analytic(x):
    a, b = x
    return math.pi*10*np.array([40**2-a*a-4*b*b,
                               (40**4-a**4-4*b**4-8*25**2*b*b)/2])


def derivative(x):
    a, b = x
    return -math.tau*10*np.array([[a, 4*b], [a**3, 4*b*(b*b+25**2)]])


def shape(x, m=None):
    def cylinder(r, h):
        return m.cylinder(r, h, segments=24) if m else cq.Solid.makeCylinder(float(r), h)

    part = cylinder(40., 10.)
    for r, u, v in [(x[0], 0., 0.), (x[1], 25., 0.), (x[1], 0., 25.),
                    (x[1], -25., 0.), (x[1], 0., -25.)]:
        cutter = cylinder(r, 12.)
        part = (part-cutter.translate(u, v, -1.) if m
                else part.cut(cutter.translate((u, v, -1.))))
    if not m:
        assert part.isValid() and len(part.Solids()) == 1
    return part


def props(y):
    # polar centroidal moment at unit density
    return [y[0], y[0]*(y[4]+y[7])]


def check(p, x, label):
    def native(t):
        v, f, _ = p(t, circle_segments=24, mesh_dtype=torch.float64)
        return torch.stack(props(moments(v, f))), f

    t = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    y, faces = native(t)
    jac = np.stack([torch.autograd.grad(q, t, retain_graph=True)[0].numpy() for q in y])
    cap = p.capture(x, circle_segments=24)
    triangles = torch.tensor(np.frombuffer(cap.triangles_u32_bytes(), np.uint32).reshape(-1, 3),
                             dtype=torch.long)
    assert torch.equal(faces.long(), triangles)

    def sample(z):
        value, f = native(torch.tensor(z, dtype=torch.float64))
        raw = cap.evaluate_frozen_f64_bytes(z.tolist())
        v = torch.tensor(np.frombuffer(raw, np.float64).reshape(-1, 3), dtype=torch.float64)
        return dict(x=z, same_indices=torch.equal(faces, f), fresh=value.numpy(),
                    frozen=torch.stack(props(moments(v, triangles))).numpy(),
                    occt=np.array(props(exact(shape(z)))))

    ref = shape(x)
    smooth = analytic(x)
    vel = derivative(x)
    step = step_check(p, x, SCRATCH/f"wheel_{label}.step", ref)
    probes = []
    for h in [1e-4, 5e-5]:
        for k in range(2):
            d = h*np.eye(2)[k]
            plus, minus = sample(x+d), sample(x-d)
            fd = {key: (plus[key]-minus[key])/(2*h) for key in ("frozen", "fresh", "occt")}
            rel = {key: abs(jac[:, k]/z-1) for key, z in fd.items()}
            oracle = abs(fd["occt"]/vel[:, k]-1)
            ok = (max(rel["frozen"]) < 1e-5 and max(rel["fresh"]) < 1e-5
                  and max(rel["occt"]) < .002 and max(oracle) < 2e-6)
            probes.append(dict(h=h, k=k, plus=plus, minus=minus, fd=fd, relative=rel,
                               occt_vs_analytic=oracle, ok=ok))
            print(label, k, h, rel, flush=True)
    return dict(x=x, native=y.detach().numpy(), analytic=smooth, occt=props(exact(ref)),
                jacobian=jac, smooth_jacobian=vel, probes=probes, step=step,
                ok=step["ok"] and all(z["ok"] for z in probes))


def main(output, run=22):
    raw = text(f"fly{run}.log")
    assert "1 passed" in raw
    history = [dict(index=int(i), x=[float(a), float(b)], objective=float(j))
               for i, a, b, j in re.findall(r"iter (\d+): theta \(([\d.]+), ([\d.]+)\) J ([\d.]+)", raw)]
    start = np.array(history[0]["x"])
    end = np.array(history[-1]["x"])
    ref = analytic(start)[0]
    target = analytic([8., 5.])[1]

    def objective(x):
        mass, inertia = analytic(x)
        return mass/ref + 100*(inertia/target-1)**2

    def grad(x):
        dm, di = derivative(x)
        return dm/ref + 200*(analytic(x)[1]/target-1)*di/target

    # The smooth optimum lies at the upper bore bound. See the derivation in the report.
    optimum = np.array([12., brentq(lambda b: grad([12., b])[1], 2., 8.)])
    m = solidgrad.Model()
    p = m.compile(shape([m.param(k, v) for k, v in zip(["bore", "lightening"], start)], m))
    data = dict(environment=environment(), rust=dict(log=raw, history=history,
                exe_sha256=json.loads(text(f"fly{run}hash.json").lstrip("\ufeff"))["Hash"]),
                observables=["mass_at_unit_density", "Izz_centroid"], initial_mass=ref,
                analytic_target=target, optimum=optimum, optimum_gradient=grad(optimum),
                optimum_objective=objective(optimum), rounded_objective=objective(end),
                miss=analytic(end)[1]/target-1, mass_change=analytic(end)[0]/ref-1,
                rounded_error_mm=end-optimum)
    for label, x in [("start", start), ("rounded", end)]:
        data[label] = check(p, x, label)
        output.write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    return int(not (data["start"]["ok"] and data["rounded"]["ok"]))


if __name__ == "__main__":
    raise SystemExit(main(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv)>2 else 22))
