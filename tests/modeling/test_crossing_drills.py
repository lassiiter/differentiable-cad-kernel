"""Motion at the mutual trim of intersecting through drills."""

import pytest
import torch

import solidgrad as dc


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
    assert int(mutual.sum()) >= 48
    direction = t.new_tensor([.3, -.4, .7])
    vel = sum(torch.frombuffer(bytearray(handle.forward_velocities_bytes(i)), dtype=t.dtype)
              .reshape_as(v)*w for i, w in enumerate(direction))
    # Points on both walls keep on both as the radius and the height change.
    where, speed = v.detach()[mutual], vel[mutual]
    for arm, rate in ((where-t.new_tensor([0., 0., 8.-distance/2]), .3*1.25),
                      (where-t.new_tensor([0., 0., 8.+distance/2]), 0.)):
        k = 0 if rate else 1
        lift = 0. if rate else -.4
        across = arm.clone()
        across[:, k] = 0.
        slip = speed-t.new_tensor([0., 0., lift])
        torch.testing.assert_close((slip*across).sum(1), torch.full_like(z[mutual], rate), atol=1e-9, rtol=0.)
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
def test_touching_drills(distance):
    m = dc.Model()
    d = m.param("distance", distance)
    part = m.cylinder(5., 16., segments=48)
    for i in (0, 1):
        tool = m.cylinder(1. if i else 1.25, 14., segments=48).translate(0., 0., -7.).rotate(0., 90., 19.)
        part = part-tool.translate(0., 0., 8.+(i-.5)*d).rotate(0., 0., 90.*i)
    p = m.compile(part)
    # The volume is smooth here, so the shapes on either side settle it.
    below, at, above = [p.capture([distance+x], circle_segments=48).plate_moments()[0]
                        for x in (-1e-3, 0., 1e-3)]
    assert at == pytest.approx((below+above)/2., rel=1e-7)


@pytest.mark.parametrize("angle", [60., 89.999, 90., 90.001, 120.])
@pytest.mark.parametrize("distance", [.24, 1., 2.26])
@pytest.mark.parametrize("rows", [2, 4])
def test_crossing_azimuth(angle, distance, rows):
    m = dc.Model()
    turn = m.param("angle", angle)
    part = m.cylinder(5., 16., segments=48)
    for i in (1, 0):
        tool = m.cylinder(1. if i else 1.25, 14., segments=48).translate(0., 0., -7.).rotate(0., 90., 19.)
        part = part-tool.translate(0., 0., 8.+(i-.5)*distance).rotate(0., 0., turn if i else 0.)
    p = m.compile(part)
    t = p.initial_theta(dtype=torch.float64)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=rows,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, _, _, _, meta = sample(t)
    handle = meta.handle
    coarse = p.forward_with_normals(t.detach(), circle_segments=48, height_segments=1, mesh_dtype=t.dtype)
    assert len(v) >= len(coarse[0])
    velocity = torch.frombuffer(bytearray(handle.forward_velocities_bytes(0)), dtype=t.dtype).reshape_as(v)
    minus, plus = sample(t.detach()-1e-6), sample(t.detach()+1e-6)
    assert all(handle.same_mesh_layout(q[-1].handle) for q in (minus, plus))
    torch.testing.assert_close(velocity, (plus[0]-minus[0])/2e-6, atol=1e-6, rtol=0.)
    assert b"B_SPLINE_CURVE_WITH_KNOTS" in handle.export_step_bytes()
    rate, = torch.autograd.grad(p.plate_moments(t)[0], t)
    if distance > 2.25 or angle == 90.:
        assert abs(float(rate[0])) < 1e-8


@pytest.mark.parametrize("distance", [.24, 1.])
def test_crossing_pose(distance):
    """The common normal rotates with the part for either kind of trim."""
    m = dc.Model()
    pose = m.param("pose", 23.)
    part = m.cylinder(5., 16., segments=48)
    for i in (0, 1):
        tool = m.cylinder(1. if i else 1.25, 14., segments=48).translate(0., 0., -7.).rotate(0., 90., 19.)
        part = part-tool.translate(0., 0., 8.+(i-.5)*distance).rotate(0., 0., 68.*i)
    p = m.compile(part.rotate(pose, 0., 0.))
    t = p.initial_theta(dtype=torch.float64)
    v, _, n, _, _, meta = p.forward_with_normals(t, circle_segments=48, height_segments=4,
                                                mesh_dtype=t.dtype, retain_handle=True)

    def rigid(q):
        x, y, z = q.detach().unbind(-1)
        return torch.stack((torch.zeros_like(x), -z, y), -1)*(torch.pi/180.)

    buf = meta.handle.forward_velocities_bytes(0)
    velocity = torch.frombuffer(bytearray(buf), dtype=t.dtype).reshape_as(v)
    torch.testing.assert_close(velocity, rigid(v), atol=1e-9, rtol=0.)
    for q in (v, n):
        weight = rigid(q)
        grad, = torch.autograd.grad((q*weight).sum(), t, retain_graph=True)
        torch.testing.assert_close(grad[0], weight.square().sum(), atol=1e-9, rtol=1e-9)


@pytest.mark.parametrize("order", [(0, 1), (1, 0)])
def test_crossing_strip_diagonal_is_stationary(order):
    """The cap interval used to flip when its diagonal spans nearly tied."""
    m = dc.Model()
    radius = m.param("radius", 1.272389238898729)
    radii = (radius, 0.9389530067087868)
    spins = (58.97629640391764, 35.933417173402546)
    part = m.cylinder(5., 16., segments=48)
    for i in order:
        z = 8.+(i-.5)*0.4612887734507704
        cutter = m.cylinder(radii[i], 14., segments=48).translate(0., 0., -7.).rotate(0., 90., spins[i])
        part = part-cutter.translate(0., 0., z).rotate(0., 0., i*83.3142187537888)
    p = m.compile(part)
    t = p.initial_theta(dtype=torch.float64)

    def build(q):
        return p.forward_with_normals(q, circle_segments=48, mesh_dtype=q.dtype, retain_handle=True)

    v, f, _, _, _, info = build(t)
    step = t.detach()-5e-6
    moved, g, _, _, _, other = build(step)
    assert info.handle.same_mesh_layout(other.handle)
    assert torch.equal(f, g)
    replay = info.handle.evaluate_frozen_f64_bytes(step.tolist())
    torch.testing.assert_close(torch.frombuffer(bytearray(replay), dtype=t.dtype).reshape_as(v),
                               moved, rtol=0., atol=1e-9)
