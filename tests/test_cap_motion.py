"""A planar cut subdivides the stock beyond the ends of its chord."""
import math

import pytest
import torch

import solidgrad as dc


def intersections(cx, cy, angle, offset):
    """Trace of the rotated line y=offset and derivatives in degrees and mm."""
    a = math.radians(angle)
    c, s = math.cos(a), math.sin(a)
    for x in (0., 12.):
        y = cy + ((x - cx)*s + offset)/c
        if 0. < y < 10.:
            rates = (math.radians((x - cx + offset*s)/c**2), -s/c, 1.)
            yield (x, y), [[0., rate, 0.] for rate in rates]
    for y in (0., 10.):
        x = cx + ((y - cy)*c - offset)/s
        if 0. < x < 12.:
            rates = (math.radians((cy - y + offset*c)/s**2), 1., -c/s)
            yield (x, y), [[rate, 0., 0.] for rate in rates]


def vectors(data):
    return torch.frombuffer(bytearray(data), dtype=torch.float64).reshape(-1, 3)


@pytest.mark.parametrize("angle,offset", [(-37., 0.), (17., 0.), (52., 0.), (28., .2)])
def test_sliding_cap_vertices(angle, offset):
    model = dc.Model()
    cx, cy = 6.35, 4.73
    a = model.param("angle", angle)
    x = model.param("x", cx)
    y = model.param("y", cy)
    radius = .85
    dx = math.sqrt(radius**2 - offset**2)
    # Clockwise sketch processes the closing wall before the curved walls.
    path = model.sketch().move_to(-dx, offset)
    phi = math.radians(48.)
    path.arc_to(radius*math.cos(phi), radius*math.sin(phi), center=(0., 0.), ccw=False)
    path.arc_to(dx, offset, center=(0., 0.), ccw=False).close()
    tool = path.extrude(12.).rotate(0., 0., a).translate(x, y, -1.)
    program = model.compile(model.cube(12., 10., 10.) - tool)
    t = program.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = program.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    points, rates = zip(*[((u, w, z), dv) for (u, w), dv in intersections(cx, cy, angle, offset)
                          for z in (0., 10.)], strict=True)
    assert len(points) == 4
    dist, idx = torch.cdist(t.new_tensor(points), v.detach(), compute_mode="donot_use_mm_for_euclid_dist").min(1)
    assert dist.max() < 1e-8
    jac = t.new_tensor(rates)
    for i in range(3):
        direct = vectors(h.forward_velocities_bytes(i))[idx]
        torch.testing.assert_close(direct, jac[:, i], rtol=0., atol=1e-9)
        step = torch.zeros_like(t)
        step[i] = 1e-5
        plus, minus = [vectors(h.evaluate_frozen_f64_bytes(q.tolist()))[idx] for q in (t+step, t-step)]
        torch.testing.assert_close((plus-minus)/2e-5, jac[:, i], rtol=0., atol=1e-7)
    weights = torch.arange(1., 13., dtype=t.dtype).reshape(4, 3)
    grad, = torch.autograd.grad((v[idx]*weights).sum(), t)
    torch.testing.assert_close(grad, (jac*weights[:, None]).sum((0, 2)), rtol=0., atol=1e-8)
