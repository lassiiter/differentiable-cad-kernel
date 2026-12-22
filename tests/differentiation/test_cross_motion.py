"""The drill follows the analytic ring grid except at its own moving seam."""

import math

import pytest
import torch

import solidgrad as dc
from tests.shapes import check


@pytest.mark.parametrize("offset,sign", [(.35, 1), (-3.4, -1), (3.49, 1)])
def test_cross_drill_keeps_its_layout_and_rates(offset, sign):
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

    check(p, [1.5*scale], segments=48, rows=1, step=2e-7*scale, atol=1e-4)
