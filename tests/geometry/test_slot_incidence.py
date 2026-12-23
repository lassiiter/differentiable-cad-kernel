"""An arc sample near a tangent straight side must stay on the arc."""
import math

import solidgrad as dc
import pytest
import torch


@pytest.mark.parametrize("angle", [26.6, 27., -27.])
@pytest.mark.parametrize("split", [False, True])
def test_cut_preserves_tangent_endpoints_and_radial_motion(angle, split):
    m = dc.Model()
    r = m.param("radius", 1.)
    path = m.sketch().move_to(-3., -r).line_to(3., -r)
    for x, sign in [(3., 1.), (-3., -1.)]:
        if split:
            path.arc_to(x+sign*r, 0., center=(x, 0.))
        path.arc_to(x, sign*r, center=(x, 0.))
        if sign > 0.:
            path.line_to(-3., r)
    tool = path.extrude(12.).rotate(0., 0., angle).translate(10., 7.5, -1.)
    p = m.compile(m.cube(20., 15., 10.)-tool)
    q = p.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = p.forward_with_normals(
        q, circle_segments=48, mesh_dtype=q.dtype, retain_handle=True)
    h = meta.handle

    def vectors(data):
        return torch.frombuffer(bytearray(data), dtype=q.dtype).view(-1, 3)

    a = math.radians(angle)
    s, c = math.sin(a), math.cos(a)
    rot = q.new_tensor([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])
    xyz = (v.detach()-q.new_tensor([10., 7.5, 0.])) @ rot
    corners = torch.cartesian_prod(*[q.new_tensor(t) for t in ([-3., 3.], [-1., 1.], [0., 10.])])
    assert torch.cdist(corners, xyz, compute_mode="donot_use_mm_for_euclid_dist").min(1).values.max() < 1e-8
    radial = xyz.clone()
    radial[:, 0] -= torch.clamp(xyz[:, 0], -3., 3.)
    radial[:, 2] = 0.
    on_wall = (radial.norm(dim=1)-1.).abs() < 1e-8
    velocity = vectors(h.forward_velocities_bytes(0))
    torch.testing.assert_close(velocity[on_wall]@rot, radial[on_wall], atol=1e-6, rtol=0.)
    delta = 1e-5
    plus, minus = (vectors(h.evaluate_frozen_f64_bytes([1.+k*delta])) for k in (1., -1.))
    torch.testing.assert_close(velocity, (plus-minus)/(2*delta), atol=1e-6, rtol=0.)


@pytest.mark.parametrize("split", [False, True])
@pytest.mark.parametrize("radius", [1., 2.])
def test_cut_rim_follows_both_signs_of_rotation(split, radius):
    m = dc.Model()
    angle = m.param("angle", 0.)
    r = radius
    path = m.sketch().move_to(-3., -r).line_to(3., -r)
    for x, sign in [(3., 1.), (-3., -1.)]:
        if split:
            path.arc_to(x+sign*r, 0., center=(x, 0.))
        path.arc_to(x, sign*r, center=(x, 0.))
        if sign > 0.:
            path.line_to(-3., r)
    tool = path.extrude(12.).rotate(0., 0., angle).translate(10., 7.5, -1.)
    p = m.compile(m.cube(20., 15., 10.)-tool)
    t = p.initial_theta(dtype=torch.float64)
    v, f, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)

    def vectors(data):
        return torch.frombuffer(bytearray(data), dtype=t.dtype).view(-1, 3)

    xyz = v.detach()-t.new_tensor([10., 7.5, 0.])
    x, y, z = xyz.T
    rim = (torch.hypot(x-x.clamp(-3., 3.), y)-r).abs() < 1.e-8
    assert rim.sum() > 8
    rigid = torch.stack((-y, x, 0.*z), 1)[rim]*math.pi/180.
    velocity = vectors(meta.handle.forward_velocities_bytes(0))
    torch.testing.assert_close(velocity[rim], rigid, atol=1.e-7, rtol=0.)
    # A handle built without autograd uses the two perturbed solids
    # for its seeds. Keep the same material phase in both directions.
    light = p.capture(t.detach(), circle_segments=48, retain_for_grad=False)
    fd_velocity = vectors(light.forward_velocities_bytes(0))
    torch.testing.assert_close(fd_velocity, velocity, atol=1.e-7, rtol=0.)
    weights = torch.sin(torch.arange(v.numel(), dtype=t.dtype)).view_as(v)
    pullback, _ = light.backward_bytes(weights.numpy().tobytes())
    assert abs(pullback[0]-float((weights*velocity).sum())) < 1.e-7
    for step in (1.e-5, -1.e-5):
        moved = vectors(meta.handle.evaluate_frozen_f64_bytes([step]))
        torch.testing.assert_close(((moved-v.detach())/step)[rim], rigid, atol=1.e-7, rtol=0.)
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6.
    grad, = torch.autograd.grad(volume, t)
    assert abs(grad.item()) < 1.e-7


@pytest.mark.parametrize("cut", [False, True])
@pytest.mark.parametrize("split", [False, True])
@pytest.mark.parametrize("angle", [0., 27.])
def test_symmetric_slot_cap_indexing(cut, split, angle):
    m = dc.Model()
    r = m.param("radius", 1.)
    theta = m.param("angle", angle)
    path = m.sketch().move_to(-3., -r).line_to(3., -r)
    for x, sign in [(3., 1.), (-3., -1.)]:
        if split:
            path.arc_to(x+sign*r, 0., center=(x, 0.))
        path.arc_to(x, sign*r, center=(x, 0.))
        if sign > 0.:
            path.line_to(-3., r)
    tool = path.extrude(12.).rotate(0., 0., theta).translate(10., 7.5, -1.)
    p = m.compile(m.cube(20., 15., 10.)-tool if cut else tool)
    q = p.initial_theta(dtype=torch.float64)

    def build(t):
        return p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, a, _, meta = build(q)
    for d in torch.eye(2, dtype=q.dtype):
        for step in (1.e-5, -1.e-5):
            t = q.detach()+step*d
            w, g, o, b, _, moved = build(t)
            assert meta.handle.same_mesh_layout(moved.handle)
            assert torch.equal(f, g) and torch.equal(a, b)
            for replay, actual in ((meta.handle.evaluate_frozen_f64_bytes, w),
                                   (meta.handle.evaluate_frozen_normals_f64_bytes, o)):
                expected = torch.frombuffer(bytearray(replay(t.tolist())), dtype=q.dtype).view_as(actual)
                torch.testing.assert_close(actual, expected, atol=1.e-7, rtol=0.)

@pytest.mark.parametrize("split", [False, True])
@pytest.mark.parametrize("angle", [0., 23.])
def test_narrow_slot_has_no_stock_wall_velocity_constraint(split, angle):
    m = dc.Model()
    r = m.param("radius", 1.)
    x = m.param("x", 19.-3.*math.cos(math.radians(angle))-5.e-7)
    path = m.sketch().move_to(-3., -r).line_to(3., -r)
    for end, sign in [(3., 1.), (-3., -1.)]:
        if split:
            path.arc_to(end+sign*r, 0., center=(end, 0.))
        path.arc_to(end, sign*r, center=(end, 0.))
        if sign > 0.:
            path.line_to(-3., r)
    tool = path.extrude(12.).rotate(0., 0., angle).translate(x, 7.5, -1.)
    p = m.compile(m.cube(20., 15., 10.)-tool)
    q = p.initial_theta(dtype=torch.float64)
    v, f, _, _, _, meta = p.forward_with_normals(
        q, circle_segments=48, mesh_dtype=q.dtype, retain_handle=True)
    h = meta.handle
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6.
    grad, = torch.autograd.grad(volume, q)
    assert abs(float(grad[0])/(-10.*(12.+math.tau))-1.) < .01
    assert abs(float(grad[1])) < 1.e-7
    assert h.analytical_seeding_stats()["local_probe_steps"] == 0
    if angle == 0.:
        wall = v.detach()[:, 0]
        assert abs(float(wall[wall < 20.].max())-19.9999995) < 1.e-11
        with pytest.raises(dc.CadBuildError, match="float64"):
            h.vertices_f32_bytes()
    # The slot now touches the wall, give or take a rounding error.
    for dx in (5.e-7, 5.1e-7):
        moved = q.detach()+q.new_tensor([0., dx])
        touching = p.capture(moved, circle_segments=48).plate_moments()[0]
        assert touching == pytest.approx(3000.-10.*(12.+math.pi), rel=1e-10)
        with pytest.raises((dc.CadBuildError, dc.TopologyChangedError)):
            h.evaluate_frozen_f64_bytes(moved.tolist())
