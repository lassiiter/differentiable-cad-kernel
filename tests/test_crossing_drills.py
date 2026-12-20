"""Motion at the mutual trim of intersecting through drills."""

import pytest
import torch

import dcad as dc


@pytest.mark.parametrize("distance", [0., .24, .26, 1., 2.24])
@pytest.mark.parametrize("order", [(0, 1), (1, 0)])
def test_intersecting_holes(distance, order):
    m = dc.Model()
    radius = m.param("radius", 1.25)
    height = m.param("height", 8.+distance/2)
    spin = m.param("spin", 19.)
    part = m.cylinder(5., 16., segments=48)
    for i in order:
        tool = m.cylinder(1. if i else radius, 14., segments=48).translate(0., 0., -7.)
        tool = tool.rotate(0., 90., spin if i else 19.)
        part = part-tool.translate(0., 0., height if i else 8.-distance/2).rotate(0., 0., 90.*i)
    p = m.compile(part)
    t = p.initial_theta(dtype=torch.float64)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, _, _, _, _, meta = sample(t)
    handle = meta.handle
    stats = handle.analytical_seeding_stats()
    assert stats["full_fallback_params"] == stats["local_probe_steps"] == 0
    assert b"B_SPLINE_CURVE_WITH_KNOTS" in handle.export_step_bytes()
    x, y, z = v.detach().T
    mutual = (((torch.hypot(y, z-(8.-distance/2))-1.25).abs() < 1e-9) &
              ((torch.hypot(x, z-(8.+distance/2))-1.).abs() < 1e-9))
    assert int(mutual.sum()) >= 128
    direction = t.new_tensor([.3, -.4, .7])
    vel = sum(torch.frombuffer(bytearray(handle.forward_velocities_bytes(i)), dtype=t.dtype)
              .reshape_as(v)*w for i, w in enumerate(direction))
    if distance > .25:
        fraction = (z[mutual]-(7.+distance/2))/(2.25-distance)
        torch.testing.assert_close(vel[mutual, 2], .3*fraction-.4*(1.-fraction), atol=1e-9, rtol=0.)
    weights = v.detach().sin()/len(v)
    grad, = torch.autograd.grad((v*weights).sum(), t)
    torch.testing.assert_close(grad@direction, (vel*weights).sum(), atol=1e-9, rtol=0.)
    sides = []
    for sign in (-1, 1):
        u = t.detach()+sign*direction*1e-6
        out = sample(u)
        assert handle.same_mesh_layout(out[-1].handle)
        replay = torch.frombuffer(bytearray(handle.evaluate_frozen_f64_bytes(u.tolist())), dtype=t.dtype)
        torch.testing.assert_close(replay.reshape_as(v), out[0], atol=1e-7, rtol=0.)
        sides.append(out[0])
    torch.testing.assert_close(vel, (sides[1]-sides[0])/2e-6, atol=1e-6, rtol=0.)


@pytest.mark.parametrize("distance", [.25, 2.25])
def test_tangent_drills_refuse(distance):
    m = dc.Model()
    r = m.param("radius", 1.25)
    part = m.cylinder(5., 16., segments=48)
    for i in (0, 1):
        tool = m.cylinder(1. if i else r, 14., segments=48).translate(0., 0., -7.).rotate(0., 90., 19.)
        part = part-tool.translate(0., 0., 8.+(i-.5)*distance).rotate(0., 0., 90.*i)
    p = m.compile(part)
    with pytest.raises(dc.CadBuildError):
        p.capture(p.initial_theta(dtype=torch.float64), circle_segments=48)
