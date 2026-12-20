"""Blind starts for width, thickness and a cut dimension from OCCT measurements."""
import json
import sys

import solidgrad
import numpy as np
import torch

from far_profiles import ANGLE, OUT, PARAMS, environment, program, reference


def observe(kind, dims):
    shape = reference(kind, dims)
    box = shape.rotate((0, 0, 0), (0, 0, 1), -ANGLE).BoundingBox()
    return np.array([box.xlen, box.zlen, shape.Volume()])


def solve(kind, t, n, start, observations):
    # The program's scalar defaults and the initial vector are identical.
    model = program(kind, t, start)
    radians = np.deg2rad(ANGLE)
    direction = torch.tensor([np.cos(radians), np.sin(radians), 0.], dtype=torch.float64)
    shift = torch.tensor([t, -2*t, 3*t], dtype=torch.float64)
    x = np.array(start, float)
    steps = []
    for it in range(10):
        params = torch.tensor(x, requires_grad=True)
        def mesh(count):
            v, f, _ = model.forward(params, circle_segments=count, height_segments=2, mesh_dtype=params.dtype)
            return v - shift, f

        local, faces = mesh(n if isinstance(n, int) else n[0])
        u = local @ direction
        z = local[:, 2]
        vol = solidgrad.mass_properties(local, faces)["volume"]
        if isinstance(n, list):
            # Only use on this known uniform arc subdivision with doubled
            # rim count. Cancel the leading O(1/n^2) chord-volume error.
            fine = solidgrad.mass_properties(*mesh(n[1]))["volume"]
            vol = (4*fine-vol)/3
        values = torch.stack([u.max()-u.min(), z.max()-z.min(), vol])
        error = values.detach().numpy() - observations
        steps.append(dict(x=x.tolist(), error=error.tolist()))
        if max(abs(error)/observations) < 2e-8 or it == 9:
            break
        jac = np.array([torch.autograd.grad(v, params, retain_graph=True)[0].numpy() for v in values])
        steps[-1]["jac"] = jac.tolist()
        change = np.linalg.solve(jac, error)
        # Limit each update to half its current dimension.
        x -= change / max(1., 2*max(abs(change)/x))
    return steps


def main(version):
    trials = []
    for kind in ("rect", "round"):
        target = observe(kind, PARAMS)
        for t in (0., 1e7, 1e9):
            for n in ((96,) if kind == "rect" else (48, 96, 192, [96, 192])):
                for start in ([12., 6., 1.6], [16., 3.5, .9]):
                    trial = dict(kind=kind, t=t, segments=n, target=target.tolist(), start=start)
                    steps = solve(kind, t, n, start, target)
                    x = np.array(steps[-1]["x"])
                    trial.update(steps=steps, parameter_error=(x-PARAMS).tolist(),
                                 reference_error=(observe(kind, x)-target).tolist())
                    trials.append(trial)
                    print(kind,t,n,len(steps),x,steps[-1]["error"])
    (OUT/f"far_fit{version}.json").write_text(json.dumps(
        dict(environment=environment(), reference=PARAMS.tolist(), trials=trials),
        indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
