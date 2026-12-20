"""The drill follows the analytic ring grid except at its own moving seam."""

import math

import pytest
import torch

import solidgrad as dc


@pytest.mark.parametrize("offset,sign", [(.35, 1), (-3.4, -1), (3.49, 1)])
def test_cross_drill_keeps_cap_indices_and_differentiates_the_tool_seam(offset, sign):
    m = dc.Model()
    big, r, y, spin, pose = [m.param(k, x) for k, x in (
        ("stock", 5.), ("radius", 1.5), ("offset", offset), ("spin", 19.), ("pose", 13.))]
    stock = m.cylinder(big, 16., segments=48)
    tool = m.cylinder(r, 14., segments=48).rotate(0., sign*90., spin).translate(-7.*sign, y, 8.)
    p = m.compile((stock-tool).rotate(pose, 0., 0.).translate(-2., 0., 0.))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, _, normals, _, _, meta = sample(t)
    handle = meta.handle
    stats = handle.analytical_seeding_stats()
    assert stats["full_fallback_params"] == stats["local_probe_steps"] == 0
    rng = torch.Generator().manual_seed(321)
    w, z = [torch.randn(x.shape, dtype=t.dtype, generator=rng)/len(x) for x in (v, normals)]
    gv, = torch.autograd.grad((v*w).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((normals*z).sum(), t)
    rates = torch.stack([
        torch.frombuffer(bytearray(handle.forward_velocities_bytes(i)), dtype=t.dtype).reshape_as(v)
        for i in range(len(t))
    ])
    # A rotation about the tool axis moves just one extra station on
    # each branch. Rotating the entire grid would change correspondence.
    assert int((rates[3].norm(dim=1) > 1e-9).sum()) == 2
    for direction in (t.new_tensor([0., 0., 0., 1., 0.]), t.new_tensor([.3, -.7, .4, 1.1, -.8])):
        h = 5e-6
        plus, minus = [sample(t.detach()+s*h*direction) for s in (1, -1)]
        assert all(handle.same_mesh_layout(end[-1].handle) for end in (plus, minus))
        dv, dn = [(plus[i]-minus[i])/(2*h) for i in (0, 2)]
        assert float((dv-(rates*direction[:, None, None]).sum(0)).detach().abs().max()) < 1e-6
        assert abs(float(gv@direction-(w*dv.detach()).sum())) < 1e-6
        assert abs(float(gn@direction-(z*dn.detach()).sum())) < 1e-6


@pytest.mark.parametrize("offset", [-1.5, 1.5])
@pytest.mark.parametrize("sign", [-1, 1])
def test_drill_radius_crosses_stock_seam_without_reindexing(offset, sign):
    m = dc.Model()
    r = m.param("radius", 1.5)
    stock = m.cylinder(5., 16., segments=48)
    tool = m.cylinder(r, 14., segments=48).rotate(0., sign*90., 0.).translate(-7.*sign, offset, 8.)
    p = m.compile(stock-tool)
    t = p.initial_theta(dtype=torch.float64)

    def sample(u, **kwargs):
        return p.forward_with_normals(u, circle_segments=24, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True, **kwargs)

    v, _, _, _, _, meta = sample(t)
    handle = meta.handle

    def decode(b):
        return torch.frombuffer(bytearray(b), dtype=t.dtype).reshape(-1, 3)

    rate = decode(handle.forward_velocities_bytes(0))
    assert rate.shape == v.shape
    for h in (1e-6, 5e-6):
        endpoints = []
        for u in (t+h, t-h):
            pos, _, normals, _, _, edited = sample(u, expected_signature=meta.signature)
            assert handle.same_mesh_layout(edited.handle)
            replay = decode(handle.evaluate_frozen_f64_bytes(u.tolist()))
            split = decode(handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
            torch.testing.assert_close(replay, pos, atol=1e-7, rtol=0.)
            torch.testing.assert_close(split, normals, atol=1e-7, rtol=0.)
            endpoints.append(pos)
        torch.testing.assert_close(rate, (endpoints[0]-endpoints[1])/(2*h), atol=1e-6, rtol=0.)
    # A larger edit changes the number of rim samples.
    with pytest.raises(dc.TopologyChangedError):
        sample(t+.15, expected_signature=meta.signature)


@pytest.mark.parametrize("side,sign", [(1, 1), (1, -1), (-1, 1), (-1, -1)])
def test_thin_cross_drill_preserves_ligament_and_analytic_extrema(side, sign):
    m = dc.Model()
    r = m.param("radius", 1.5)
    stock = m.cylinder(5., 16., segments=48)
    tool = m.cylinder(r, 14., segments=48).rotate(0., sign*90., 0.).translate(-7.*sign, side*3.4999, 8.)
    p = m.compile(stock-tool)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _, _, _, meta = p.forward_with_normals(t, circle_segments=48, height_segments=1,
                                                 mesh_dtype=t.dtype, retain_handle=True)
    # At each branch tip x² + (offset+r)² = 25. The two tips
    # move in opposite directions with a large axial speed.
    tips = ((v[:, 1]*side-4.9999).abs() < 1e-10) & ((v[:, 2]-8.).abs() < 1e-10)
    x, _ = v[tips, 0].sort()
    assert len(x) == 2 and x[0] < 0. < x[1]
    speed = torch.frombuffer(bytearray(meta.handle.forward_velocities_bytes(0)),
                             dtype=t.dtype).reshape_as(v)
    torch.testing.assert_close(speed[tips, 0], -4.9999/v[tips, 0], atol=1e-7, rtol=0.)
    cap = (v[:, 1]*side > 4.9999) & ((v[:, 2]-8.).abs() > 7.99)
    assert int(cap.sum()) >= 4
    # Independent integral over the drill circumference.
    a, b, c = v[f.long()].unbind(1)
    grad, = torch.autograd.grad((a*torch.cross(b, c, dim=1)).sum()/6, t)
    assert abs(float(grad)/-58.7056475778156-1.) < .01
    assert b"B_SPLINE_CURVE_WITH_KNOTS" in meta.handle.export_step_bytes()


@pytest.mark.parametrize("scale,angle", [(.25, 0.), (.5, 0.), (1., 17.), (2., 0.), (4., 0.)])
def test_thin_drill_replays_same_material_stations_across_scales(scale, angle):
    m = dc.Model()
    r = m.param("drill", 1.5*scale)
    bar = m.cylinder(5.*scale, 16.*scale, segments=48)
    drill = m.cylinder(r, 14.*scale, segments=48).rotate(0., 90., 0.)
    drill = drill.translate(-7.*scale, 3.4999*scale, 8.*scale)
    p = m.compile(bar-drill.rotate(0., 0., angle))
    t = p.initial_theta(dtype=torch.float64)

    def sample(u, **kwargs):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True, **kwargs)

    v, f, normal, attr, _, meta = sample(t)
    handle = meta.handle
    # A cap station on the wrong rail can leave three cap vertices
    # forming a triangle on the cylindrical stock wall.
    a, b, c = v[f.long()].unbind(1)
    tri = torch.cross(b-a, c-a, dim=1)
    assert torch.all((tri[:, None]*normal[attr.long()]).sum(-1) > 0.)
    # The two nearest samples on each side of a tip are distinct,
    # including the quarter-scale pairs less than 0.001 mm apart.
    if scale == .25:
        x, y, z = v.detach().T/scale
        on_cap = ((z-8.).abs()-8.).abs() < 1e-9
        on_trim = (torch.hypot(y-3.4999, z-8.)-1.5).abs() < 1e-9
        assert int((on_cap | on_trim).sum()) == meta.signature.vertices == 476
        assert len(v) == 476 + 220  # Interior stock samples only.
        torch.testing.assert_close(torch.hypot(x, y), torch.full_like(x, 5.), atol=1e-9, rtol=0.)

    def decode(b):
        return torch.frombuffer(bytearray(b), dtype=t.dtype).reshape(-1, 3)

    for h in (5e-6, -5e-6, 1e-6, -1e-6):
        u = t+h*scale
        pos, _, normals, _, _, edited = sample(u, expected_signature=meta.signature)
        assert handle.same_mesh_layout(edited.handle)
        torch.testing.assert_close(decode(handle.evaluate_frozen_f64_bytes(u.tolist())),
                                   pos, atol=1e-7, rtol=0.)
        torch.testing.assert_close(decode(handle.evaluate_frozen_normals_f64_bytes(u.tolist())),
                                   normals, atol=1e-7, rtol=0.)
    # Leave positive clearance but change the adaptive sampling level.
    with pytest.raises(dc.TopologyChangedError):
        handle.evaluate_frozen_f64_bytes((t-.001*scale).tolist())


@pytest.mark.parametrize("depth", range(2, 6))
def test_drill_radius_crosses_mid_level_without_changing_diagonals(depth):
    pitch = math.tau/(158*2**depth)
    m = dc.Model()
    r = m.param("drill", 1.5)
    bar = m.cylinder(5., 16., segments=48)
    drill = m.cylinder(r, 14., segments=48).rotate(0., 90., 0.)
    drill = drill.translate(-7., 5.*math.cos(6.*pitch)-1.5, 8.)
    p = m.compile(bar-drill)
    t = p.initial_theta(dtype=torch.float64)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    handle = sample(t)[-1].handle
    for h in (-5e-6, 5e-6):
        v, _, n, _, _, meta = sample(t+h)
        assert handle.same_mesh_layout(meta.handle)
        for actual, replay in ((v, handle.evaluate_frozen_f64_bytes),
                               (n, handle.evaluate_frozen_normals_f64_bytes)):
            data = torch.frombuffer(bytearray(replay((t+h).tolist())), dtype=t.dtype)
            torch.testing.assert_close(data.reshape_as(actual), actual, atol=1e-7, rtol=0.)


@pytest.mark.parametrize("gap,angle,sign,slope", [
    (.00434311236206795, -121.71759834110952, -1, -58.92008953577679),
    (.0042774431557827735, -142.6072466776793, 1, -58.917096707486785),
])
def test_graded_strip_volume_rate(gap, angle, sign, slope):
    # Independent integral of the axial chord over the drill circle.
    m = dc.Model()
    r = m.param("drill", 1.5)
    bar = m.cylinder(5., 16., segments=48)
    drill = m.cylinder(r, 14., segments=48).rotate(0., sign*90., 0.)
    drill = drill.translate(-7.*sign, 3.5-gap, 8.).rotate(0., 0., angle)
    p = m.compile(bar-drill)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, *_ = p.forward_with_normals(t, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)
    a, b, c = v[f.long()].unbind(1)
    rate, = torch.autograd.grad((a*torch.cross(b, c, dim=1)).sum()/6, t)
    assert abs(float(rate)/slope-1.) < .01
