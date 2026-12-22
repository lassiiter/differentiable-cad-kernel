"""A through drill keeps both intersection branches as its axis tilts."""

import math

import pytest
import torch

import solidgrad as dc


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
    trim = (z.abs() < 7.) & ((torch.hypot(y, math.cos(math.radians(tilt))*z-math.sin(math.radians(tilt))*x)-1.5).abs() < 1e-9)
    trim &= (torch.hypot(x, y)-5.).abs() < 1e-9
    assert trim.sum() >= 48
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    assert (torch.hypot(x[trim], y[trim])-5.).abs().max() < 1e-9
    assert (torch.hypot(y[trim], c*z[trim]-s*x[trim])-1.5).abs().max() < 1e-9
    speed = torch.frombuffer(bytearray(handle.forward_velocities_bytes(0)), dtype=t.dtype).reshape_as(v)
    # Rim points stay on the bar.
    assert (speed[trim, 0]*x[trim]+speed[trim, 1]*y[trim]).abs().max() < 1e-9
    # The two rims' points keep to equal shares of their length.
    grad, = torch.autograd.grad(p.plate_moments(t)[0], t)
    assert torch.isfinite(grad).all()
    if tilt == 0.:
        assert abs(float(grad[0])) < 1e-6
    elif abs(tilt) == 30.:
        assert float(grad[0]) == pytest.approx(-math.copysign(.8131071371562242, tilt), rel=1e-8)
    for delta in (t.new_tensor([0., 1.]), t.new_tensor([.9, .4])):
        ends = [sample(t.detach()+h*delta) for h in (1e-6, -1e-6)]
        assert all(handle.same_mesh_layout(q[-1].handle) for q in ends)
        dv = (ends[0][0]-ends[1][0])/2e-6
        other = torch.frombuffer(bytearray(handle.forward_velocities_bytes(1)), dtype=t.dtype).reshape_as(v)
        torch.testing.assert_close(dv, speed*delta[0]+other*delta[1], atol=1e-6, rtol=0.)


@pytest.mark.parametrize("tilt,sign", [(0., 1), (30., -1), (-30., 1)])
@torch.no_grad()
def test_uniform_cap_diagonal_at_equal_angular_midpoints(tilt, sign):
    # asin(y/5) + asin((y + r sin(2π/88))/5) = 2π/158.
    # These intervals align inside the strip, away from its ends.
    m = dc.Model()
    r = m.param("radius", 1.5)
    y = m.param("offset", sign*.045900856799443515)
    stock = m.cylinder(5., 16., segments=48)
    drill = m.cylinder(r, 20., segments=48).translate(0., 0., -10.)
    drill = drill.rotate(0., sign*90.-tilt, 19.).translate(0., y, 8.)
    p = m.compile((stock-drill).rotate(13., 0., 0.).translate(-2., 0., 0.))
    t = p.initial_theta(dtype=torch.float64)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, _, _, _, meta = sample(t)
    for i in (0, 1):
        for h in (5e-6, -5e-6, 1e-6, -1e-6):
            u = t.clone()
            u[i] += h
            w, g, _, _, _, fresh = sample(u)
            assert meta.signature == fresh.signature
            assert meta.handle.same_mesh_layout(fresh.handle)
            assert torch.equal(f, g)
            frozen = meta.handle.evaluate_frozen_f64_bytes(u.tolist())
            replay = torch.frombuffer(bytearray(frozen), dtype=t.dtype).reshape_as(w)
            torch.testing.assert_close(replay, w, atol=1e-7, rtol=0.)


@pytest.mark.parametrize("tilt,sign", [(30., 1), (-30., -1)])
def test_finite_ends_do_not_move_the_cut_until_contact(tilt, sign):
    # True extrema from independent 1D section maxima. Both the
    # lower stock end and the two drill ends are inside the old
    # independent-radius bound, with a positive 0.05 mm margin.
    z_limit, tool_limit = 4.290485398952377, 6.163658128758524
    m = dc.Model()
    z = m.param("height", z_limit+.05)
    start = m.param("start", tool_limit+.05)
    finish = m.param("finish", tool_limit+.05)
    bar = m.cylinder(5., 16., segments=48)
    tool = m.cylinder(1.5, start+finish, segments=48).translate(0., 0., -start)
    tool = tool.rotate(0., sign*90.-tilt, 19.).translate(0., 2.5, z)
    p = m.compile(bar-tool)
    t = p.initial_theta(dtype=torch.float64)
    v, f, n, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
    handle = meta.handle
    assert b"B_SPLINE_CURVE_WITH_KNOTS" in handle.export_step_bytes()
    assert handle.all_analytic()
    grad, = torch.autograd.grad(v.square().sum()+n.sum(), t)
    assert grad[1:].abs().max() < 1e-8
    for i in (1, 2):
        speed = torch.frombuffer(bytearray(handle.forward_velocities_bytes(i)), dtype=t.dtype)
        assert speed.abs().max() < 1e-9
        u = t.detach().clone()
        u[i] -= .04
        w, g, *_ = p.forward_with_normals(u, circle_segments=48, height_segments=1, mesh_dtype=t.dtype)
        torch.testing.assert_close(w, v, atol=1e-8, rtol=0.)
        assert torch.equal(g, f)
    for i in range(3):
        u = t.detach().clone()
        u[i] -= .06
        # Past contact the part gains a face and needs a new capture.
        assert p.capture(u, circle_segments=48, height_segments=1).signature != meta.signature
        with pytest.raises(dc.SolidGradError):
            handle.evaluate_frozen_f64_bytes(u.tolist())
        with pytest.raises(dc.SolidGradError):
            handle.evaluate_frozen_normals_f64_bytes(u.tolist())


@pytest.mark.parametrize("sign", [-1, 1])
@pytest.mark.parametrize("gap", [.001, 1e-6])
def test_cap_near_drill_preserves_shared_edges(sign, gap):
    m = dc.Model()
    extent = 4.290485398952377
    z = m.param("height", extent+gap if sign > 0 else 16.-extent-gap)
    bar = m.cylinder(5., 16., segments=48)
    tool = m.cylinder(1.5, 20., segments=48).translate(0., 0., -10.)
    tool = tool.rotate(0., sign*60., 19.).translate(0., sign*2.5, z)
    p = m.compile((bar-tool).rotate(13., 0., 0.).translate(-2., 0., 0.))
    t = p.initial_theta(dtype=torch.float64)
    v, f, normals, attr, _, meta = p.forward_with_normals(
        t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
    directed = torch.cat([f[:, [i, (i+1) % 3]] for i in range(3)]).long()
    ids = directed[:, 0]*len(v)+directed[:, 1]
    opposite = directed[:, 1]*len(v)+directed[:, 0]
    assert len(ids.unique()) == len(ids)
    assert torch.equal(ids.sort().values, opposite.sort().values)
    a, b, c = v[f.long()].unbind(1)
    area = torch.cross(b-a, c-a, dim=1)
    assert ((area[:, None]*normals[attr.long()]).sum(-1) > 0.).all()
    rate, = torch.autograd.grad((a*area).sum()/6, t)
    assert rate.isfinite().all()
