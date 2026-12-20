"""An untrimmed plane near a circular rim need not constrain its motion."""
import math

import pytest
import torch

import dcad as dc


def cut(gap, reverse, scale=1., shift=0., angle=-21.):
    model = dc.Model()
    radius = 1.7*scale
    r = model.param("radius", radius)
    x = model.param("x", 12.*scale-radius-gap)
    start = -r if reverse else r
    a = math.radians(73.)
    path = model.sketch().move_to(start, 0.)
    path.arc_to(r*math.cos(a), r*math.sin(a), center=(0., 0.), ccw=not reverse)
    path.arc_to(-start, 0., center=(0., 0.), ccw=not reverse).close()
    tool = path.extrude(12.*scale).rotate(0., 0., angle).translate(x, 5.*scale+shift, -scale)
    return model.compile(model.cube(12.*scale, 10.*scale, 10.*scale)-tool)


def vectors(data):
    return torch.frombuffer(bytearray(data), dtype=torch.float64).reshape(-1, 3)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("gap", [5e-5, 1e-5, -1e-2])
def test_wall_clearance(gap, reverse):
    program = cut(gap, reverse)
    t = program.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = program.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    r, cx = t.detach().tolist()
    if gap > 0.:
        # At the rightmost point, changes of phase have no x component.
        point, component = [cx+r, 5., 0.], 0
        expected = [1., 1.]
    else:
        # At a crossing the stock limits x. The circle determines y.
        dy = math.sqrt(r*r - (12.-cx)**2)
        point, component = [12., 5.+dy, 0.], 1
        expected = [r/dy, (12.-cx)/dy]
    d, i = (v.detach()-t.new_tensor(point)).norm(dim=1).min(0)
    assert d < 1e-8
    grad, = torch.autograd.grad(v[i, component], t)
    torch.testing.assert_close(grad, t.new_tensor(expected), atol=1e-7, rtol=0.)
    for j in range(2):
        velocity = vectors(h.forward_velocities_bytes(j))[i]
        assert abs(float(velocity[component])-expected[j]) < 1e-7
        if gap < 0.:
            assert abs(float(velocity[0])) < 1e-9
        delta = torch.zeros_like(t)
        delta[j] = 1e-6
        plus, minus = [vectors(h.evaluate_frozen_f64_bytes(q.tolist()))[i, component]
                       for q in (t+delta, t-delta)]
        assert abs(float((plus-minus)/2e-6)-expected[j]) < 1e-6
