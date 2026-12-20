"""Differentiate two quadratures of the same convex extruded rounded rectangle."""
import json
import sys

import solidgrad
import numpy as np
import torch

from models import LABELS, SCRATCH, UNITS, environment, exact, moments, serialize
from operations import LIMITS, STEPS, build, reference, step_check
from operation_fit import INITIAL, OUT, START, compare_fd, optimize


def outlines(vertices):
    # This fixture is a convex prism. Select the two cap rims by z, then
    # split the sorted samples at the four straight spans between corners.
    v = vertices.detach().numpy()
    rims = []
    coarse = []
    for z in (v[:, 2].min(), v[:, 2].max()):
        ids = np.flatnonzero(v[:, 2] == z)
        xy = v[ids, :2]
        u = xy - xy.mean(axis=0)
        ring = ids[np.argsort(np.arctan2(u[:, 1], u[:, 0]))]
        xy = v[ring, :2]
        lengths = np.linalg.norm(np.roll(xy, -1, axis=0)-xy, axis=1)
        straight = np.flatnonzero(lengths > 10*np.median(lengths))
        assert len(straight) == 4
        chains = np.roll(ring, -int(straight[0])-1).reshape(4, -1)
        assert len(chains[0]) % 2 and len(chains[0]) >= 5
        assert np.all(np.diff(np.r_[straight, straight[0]+len(ring)]) == len(chains[0]))
        rims.append(chains.reshape(-1))
        coarse.append(chains[:, ::2].reshape(-1))
    assert np.allclose(v[rims[0], :2], v[rims[1], :2], rtol=0, atol=1e-12)
    return rims, coarse


def integrate(v, rims):
    a, b = rims
    lo, hi = v[a], v[b]
    n = len(lo)
    # Closed polygonal prism with independent cap fans. The samples remain
    # attached to the original torch graph, including both cap centroids.
    points = torch.cat([lo, hi, lo.mean(0, keepdim=True), hi.mean(0, keepdim=True)])
    faces = []
    for i in range(n):
        j = (i+1) % n
        faces.extend([(2*n, j, i), (2*n+1, n+i, n+j),
                      (i, j, n+j), (i, n+j, n+i)])
    return moments(points, torch.tensor(faces))


def quadrature(program, x, segments, grad=False):
    theta = torch.tensor(x, dtype=torch.float64, requires_grad=grad)
    v, f, _ = program(theta, circle_segments=segments)
    fine_ids, coarse_ids = outlines(v)
    fine = moments(v, f)
    fine_check = integrate(v, fine_ids)
    assert torch.allclose(fine, fine_check, rtol=1e-12, atol=1e-10)
    y = (4*fine-integrate(v, coarse_ids))/3
    if not grad:
        return y.detach().numpy()
    jac = torch.stack([torch.autograd.grad(z, theta, retain_graph=True)[0] for z in y])
    return y.detach().numpy(), jac.numpy()


def main(version):
    kind = "EdgeBlend"
    ref = reference(kind, START[kind])
    target = exact(ref)
    rows = []
    for i, initial in enumerate(INITIAL[kind]):
        m = solidgrad.Model()
        program = m.compile(build(kind, m.param("t", initial), m))
        row = optimize(program, target, initial, 128, evaluator=quadrature)
        a, b = row["history"][0], row["history"][-1]
        x = b["x"]
        step = step_check(program, [x], SCRATCH/f"blend{version}_{i}.step", reference(kind, x))
        samples = []
        for item in (a, b):
            fd = compare_fd(program, item, 128, evaluator=quadrature)
            v, f, _ = program(torch.tensor([item["x"]], dtype=torch.float64), circle_segments=128)
            fine, coarse = outlines(v)
            truth = exact(reference(kind, item["x"]))
            samples.append(dict(fd=fd, x=item["x"], rim_sizes=[len(fine[0]), len(coarse[0])],
                                raw=moments(v, f).numpy(), actual=item["y"], expected=truth))
        row.update(initial=initial, checks=samples, step=step,
                   relative=(x-START[kind])/START[kind])
        rows.append(row)
        print(initial, x, row["relative"], row["reason"], step["ok"],
              [(s["rim_sizes"], s["fd"]["max_ratio"]) for s in samples])
    data = dict(environment=environment(), target=target, reference_parameter=START[kind],
                labels=LABELS, scales=UNITS, fd_steps=STEPS, limits=LIMITS, rows=rows)
    (OUT/f"blend_quadrature{version}.json").write_text(
        json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
