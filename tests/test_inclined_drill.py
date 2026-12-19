"""A through drill keeps both intersection branches as its axis tilts."""

import math

import pytest
import torch

import dcad as dc


@pytest.mark.parametrize("tilt,sign", [(0., 1), (30., 1), (-30., -1), (math.degrees(5e-7), -1)])
def test_centered_drill_tilt_and_offset(tilt, sign):
    m = dc.Model()
    angle = m.param("tilt", tilt)
    offset = m.param("offset", 0.)
    bar = m.cylinder(5., 16., segments=48)
    tool = m.cylinder(1.5, 20., segments=48).translate(0., 0., -10.)
    tool = tool.rotate(0., sign*90.-angle, 19.).translate(0., offset, 8.)
    p = m.compile(bar-tool)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, _, _, _, meta = sample(t)
    handle = meta.handle
    assert b"B_SPLINE_CURVE_WITH_KNOTS" in handle.export_step_bytes()
    stats = handle.analytical_seeding_stats()
    assert stats["full_fallback_params"] == stats["local_probe_steps"] == 0
    x, y, z = v.detach().T
    z = z-8.
    trim = z.abs() < 7.
    assert int(trim.sum()) == 178
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    assert (torch.hypot(x[trim], y[trim])-5.).abs().max() < 1e-9
    assert (torch.hypot(y[trim], c*z[trim]-s*x[trim])-1.5).abs().max() < 1e-9
    speed = torch.frombuffer(bytearray(handle.forward_velocities_bytes(0)), dtype=t.dtype).reshape_as(v)
    dz = (x+z*s/c)*math.radians(1.)
    torch.testing.assert_close(speed[trim, 2], dz[trim], atol=1e-9, rtol=0.)
    assert speed[trim, :2].abs().max() < 1e-9
    a, b, d = v[f.long()].unbind(1)
    grad, = torch.autograd.grad((a*torch.cross(b, d, dim=1)).sum()/6, t)
    assert torch.isfinite(grad).all()
    if tilt == 0.:
        assert abs(float(grad[0])) < 1e-6
    elif abs(tilt) == 30.:
        assert abs(float(grad[0])/(-math.copysign(.8131071371562242, tilt))-1.) < .01
    for delta in (t.new_tensor([0., 1.]), t.new_tensor([.9, .4])):
        ends = [sample(t.detach()+h*delta) for h in (1e-6, -1e-6)]
        assert all(handle.same_mesh_layout(q[-1].handle) for q in ends)
        dv = (ends[0][0]-ends[1][0])/2e-6
        other = torch.frombuffer(bytearray(handle.forward_velocities_bytes(1)), dtype=t.dtype).reshape_as(v)
        torch.testing.assert_close(dv, speed*delta[0]+other*delta[1], atol=1e-6, rtol=0.)
