"""Retain both cutter frames and a moving circular divider in a drilling history."""

import math

import pytest
import torch

import dcad as dc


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
