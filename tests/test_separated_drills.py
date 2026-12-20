"""Retain both cutter frames and a moving circular divider in a drilling history."""

import math

import pytest
import torch

import solidgrad as dc


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("angle,pose", [(0., 0.), (37., 0.), (-35., -60.)])
def test_two_transverse_drills(reverse, angle, pose):
    m = dc.Model()
    length = m.param("length", 16.)
    r = m.param("radius", 1.25)
    depth = m.param("depth", -.7)
    stock = m.cylinder(5., length, segments=48)
    lower = (m.cylinder(r, 14., segments=48).translate(0., 0., -7.)
             .rotate(0., 90., 19.).translate(0., .25, 4.))
    upper = (m.cylinder(1., 7.+depth, segments=48).translate(0., 0., -7.)
             .rotate(0., 90., 19.).translate(0., -.3, 12.).rotate(0., 0., angle))
    result = stock-upper-lower if reverse else stock-lower-upper
    p = m.compile(result.rotate(pose, 0., 0.))
    t = p.initial_theta(dtype=torch.float64)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, _, _, _, meta = sample(t)
    handle = meta.handle
    stats = handle.analytical_seeding_stats()
    assert stats["full_fallback_params"] == stats["local_probe_steps"] == 0
    a, b, c = v[f.long()].unbind(1)
    rates, = torch.autograd.grad((a*torch.cross(b, c, dim=1)).sum()/6, t)
    assert abs(float(rates[0])/(25.*math.pi)-1.) < .01
    assert abs(float(rates[1])/(-77.19472091254696)-1.) < .01  # circumference integral
    assert abs(float(rates[2])/(-math.pi)-1.) < .01
    axis = t.new_tensor([0., -math.sin(math.radians(pose)), math.cos(math.radians(pose))])
    z = v.detach() @ axis
    ring = (z-8.).abs() < 1e-9
    assert int(ring.sum()) >= 48
    for i in range(3):
        vel = torch.frombuffer(bytearray(handle.forward_velocities_bytes(i)), dtype=t.dtype).reshape_as(v)
        if i == 0:
            assert (vel[ring] @ axis-.5).abs().max() < 1e-10
        else:
            assert vel[z >= 8. if i == 1 else z <= 8.].abs().max() < 1e-10
        step = torch.eye(3, dtype=t.dtype)[i]*1e-6
        minus, plus = sample(t.detach()-step), sample(t.detach()+step)
        assert all(handle.same_mesh_layout(q[-1].handle) for q in (minus, plus))
        torch.testing.assert_close(vel, (plus[0]-minus[0])/2e-6, atol=1e-6, rtol=0.)
    assert b"B_SPLINE_CURVE_WITH_KNOTS" in handle.export_step_bytes()


@pytest.mark.parametrize("order", [(0, 1, 2, 3), (3, 0, 2, 1)])
@pytest.mark.parametrize("azimuth", [0., 37.])
def test_moving_seam_survives_later_drills(order, azimuth):
    m = dc.Model()
    length = m.param("length", 16.)
    spin = m.param("spin", 19.)
    part = m.cylinder(5., length, segments=48)
    for i in order:
        r, offset, depth = [(1.25, .25, 7.), (1., -.3, -.7), (.875, 0., 7.), (1.125, .15, .8)][i]
        tool = (m.cylinder(r, 7.+depth, segments=48).translate(0., 0., -7.)
                .rotate(0., 90., spin if i == 0 else 19.).translate(0., offset, 2.+4.*i))
        part = part-tool.rotate(0., 0., i*azimuth)
    p = m.compile(part)
    t = p.initial_theta(dtype=torch.float64)
    v, f, normals, a, _, meta = p.forward_with_normals(t, mesh_dtype=t.dtype, height_segments=1,
                                                        retain_handle=True)
    h = meta.handle
    vel = torch.frombuffer(bytearray(h.forward_velocities_bytes(0)), dtype=t.dtype).reshape_as(v)
    for z in (4., 8., 12.):
        ids = (v.detach()[:, 2]-z).abs() < 1e-9
        assert int(ids.sum()) >= 48
        assert (vel[ids, 2]-z/16.).abs().max() < 1e-9

    # Differentiate the inward normal at the first cutter's entrance.
    c, s = math.cos(math.radians(19.)), math.sin(math.radians(19.))
    y = .25+1.25*s
    anchor = t.new_tensor([-math.sqrt(25.-y*y), y, 2.-1.25*c])
    point = (v.detach()-anchor).abs().amax(1) < 1e-8
    side = (normals.detach()-t.new_tensor([0., -s, c])).abs().amax(1) < 1e-8
    idx = a[point[f.long()] & side[a.long()]].long().unique()
    assert len(idx)
    tangent = t.new_tensor([0., -c, -s])
    grad, = torch.autograd.grad(normals[idx].mean(0)@tangent, t)
    assert abs(float(grad[1])-math.pi/180.) < 1e-9
    step = t.new_tensor([0., 1e-6])
    ends = []
    for u in (t.detach()+step, t.detach()-step):
        fresh = p.forward_with_normals(u, mesh_dtype=t.dtype, height_segments=1, retain_handle=True)
        assert h.same_mesh_layout(fresh[-1].handle)
        ends.append(fresh[2][idx].mean(0)@tangent)
    assert abs(float((ends[0]-ends[1])/2e-6)-math.pi/180.) < 1e-6


def test_switching_drill_divider_invalidates_replay():
    m = dc.Model()
    start = 7.-11e-6
    stop = 7.-9e-6
    z = m.param("station", start)
    part = m.cylinder(5., 16., segments=48)
    for pos in (z, 12.):
        part = part-(m.cylinder(1., 14., segments=48).translate(0., 0., -7.)
                     .rotate(0., 90., 19.).translate(0., .25, pos))
    p = m.compile(part)
    for u, v in ((start, stop), (stop, start)):
        base = p.capture([u], height_segments=1)
        fresh = p.capture([v], height_segments=1)
        assert base.signature == fresh.signature
        with pytest.raises(dc.DiffError, match="divider changed"):
            base.evaluate_frozen_f64_bytes([v])
        with pytest.raises(dc.DiffError, match="divider changed"):
            base.evaluate_frozen_normals_f64_bytes([v])
