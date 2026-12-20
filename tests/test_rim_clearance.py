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


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("overlap,angle,shift", [
    (1e-5, -21., 0.), (5e-5, -21., 0.), (1e-4, -21., 0.),
    (6e-6, -17., .846609721826658), (6e-6, -39., .6611402336278323),
    (6e-6, -61., -.6617087201589023), (.1, -21., 0.),
])
def test_shallow_crossing_removes_strip_between_generators(overlap, reverse, angle, shift):
    from collections import Counter

    program = cut(-overlap, reverse, angle=angle, shift=shift)
    t = program.initial_theta(dtype=torch.float64)
    v, faces, _, _, _, meta = program.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    directed = Counter((a, b) for tri in faces.tolist() for a, b in zip(tri, tri[1:] + tri[:1]))
    assert all(a != b and n == 1 and directed[b, a] == 1 for (a, b), n in directed.items())
    # No triangle on the side plane may cover the mouth of the opening.
    r, cx = t.detach().tolist()
    d = 12.-cx
    dy = math.sqrt(r*r-d*d)
    triangles = v.detach()[faces.long()]
    side = triangles[((triangles[:, :, 0]-12.).abs() < 1e-9).all(1)]
    assert len(side) >= 4
    assert ((side[:, :, 1].mean(1)-(5.+shift)).abs() >= dy-1e-9).all()
    for sign in (-1., 1.):
        for z in (0., 10.):
            point = t.new_tensor([12., 5.+shift+sign*dy, z])
            dist, idx = (v.detach()-point).norm(dim=1).min(0)
            assert dist < 1e-8
            expected = sign*t.new_tensor([r/dy, d/dy])
            grad, = torch.autograd.grad(v[idx, 1], t, retain_graph=True)
            torch.testing.assert_close(grad, expected, atol=1e-7, rtol=0.)
            for i in range(2):
                speed = vectors(meta.handle.forward_velocities_bytes(i))[idx]
                torch.testing.assert_close(speed, t.new_tensor([0., expected[i], 0.]), atol=1e-7, rtol=0.)


@pytest.mark.parametrize("reverse", [False, True])
def test_open_stock_edge_rejected_before_backward(reverse):
    # Below the welding tolerance the cap still spans the opening.
    program = cut(-5e-7, reverse, angle=-18.666021677387555, shift=.6630107701912002)
    with pytest.raises(dc.CadBuildError, match="open boundary at the stock trim"):
        program.forward_with_normals(program.initial_theta(dtype=torch.float64), circle_segments=48,
                                     mesh_dtype=torch.float64, retain_handle=True)
