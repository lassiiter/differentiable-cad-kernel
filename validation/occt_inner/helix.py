"""CPU convergence of the public helix against OCCT and exact tube integrals."""

import json
import math

import solidgrad
import numpy as np
import torch

from models import SCRATCH, environment, exact, moments, serialize
from operations import LIMITS, SEGMENTS, mesh_check, reference


def analytic(x):
    r, radius, _, height, turns = x
    length = math.hypot(2*math.pi*radius*turns, height)
    volume = math.pi*r*r*length
    factor = volume/length**2
    jac = [2*volume/r, factor*radius*(2*math.pi*turns)**2, 0.,
           factor*height, factor*turns*(2*math.pi*radius)**2]
    return dict(volume=volume, area=2*math.pi*r*(length+r), dvolume=jac)


def program(x, profile, path):
    m = solidgrad.Model()
    params = [m.param(f"x{i}", v) for i, v in enumerate(x)]
    return m.compile(m.sweep_helix(*params, profile_segments=profile, path_segments=path))


def volume_grad(p, x):
    theta = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    v, f, _ = p(theta, circle_segments=SEGMENTS)
    return torch.autograd.grad(moments(v, f)[0], theta)[0].numpy()


def main():
    x = np.array([1., 8., 6., 12., 2.])
    truth = analytic(x)
    ref = reference("SweepHelix", x[0])
    data = dict(environment=environment(), parameters=["r", "R", "pitch", "height", "turns"],
                values=x, analytic=truth, occt=exact(ref), area_mm2=ref.Area(), limits=LIMITS,
                circle_segments=SEGMENTS, trials=[])
    SCRATCH.mkdir(parents=True, exist_ok=True)
    for profile, path in [(6, 32), (12, 64), (24, 128), (24, 256)]:
        p = program(x, profile, path)
        row = dict(profile_segments=profile, path_segments=path, mesh=mesh_check(p, x, ref))
        data["trials"].append(row)
        try:
            jac = volume_grad(p, x)
            err = abs(jac-truth["dvolume"])
            ratio = err/(LIMITS["occt"]["atol"]*10000 + LIMITS["occt"]["rtol"]*np.abs(truth["dvolume"]))
            row.update(dvolume=jac, ratio=ratio, derivative_ok=bool((ratio <= 1).all()))
        except solidgrad.SolidGradError as e:
            row.update(exception=str(e), derivative_ok=False)
        print(profile, path, row["mesh"]["error"]["volume_rel"], row["mesh"]["bad_directed_edges"],
              row.get("ratio", row.get("exception")), flush=True)
        (SCRATCH/"helix.json").write_text(json.dumps(data, indent=2, default=serialize,
                                                      allow_nan=False)+"\n", encoding="utf8")
    assert all(t["mesh"]["bad_directed_edges"] == 0 for t in data["trials"])
    assert row["mesh"]["ok"] and row["derivative_ok"]


if __name__ == "__main__":
    main()
