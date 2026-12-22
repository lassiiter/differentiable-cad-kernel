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
    rates, = torch.autograd.grad(p.plate_moments(t)[0], t)
    # The second is an integral over the drill's circumference.
    assert rates.tolist() == pytest.approx([25.*math.pi, -77.19472091254696, -math.pi], rel=1e-8)
    for i in range(3):
        vel = torch.frombuffer(bytearray(handle.forward_velocities_bytes(i)), dtype=t.dtype).reshape_as(v)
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
