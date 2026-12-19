"""Verify the opening and material floor on a finite cylinder subtraction."""

import math

import pytest
import torch

import dcad as dc


@pytest.mark.parametrize("tilt,sign", [(0., 1), (0., -1), (30., 1), (-30., -1)])
@pytest.mark.parametrize("reverse", [False, True])
def test_blind_floor_motion(tilt, sign, reverse):
    m = dc.Model()
    floor = m.param("floor", 0.)
    angle = m.param("tilt", tilt)
    spin = m.param("spin", 19.)
    entrance = m.param("entrance", 10.)
    r = m.param("radius", 1.5)
    bar = m.cylinder(5., 16., segments=48)
    tool = m.cylinder(r, entrance+floor, segments=48)
    tool = tool.translate(0., 0., -floor if reverse else -entrance)
    axis = -sign if reverse else sign
    tool = tool.rotate(0., axis*90.-angle, spin).translate(0., .35, 8.)
    p = m.compile(bar-tool)
    t = p.initial_theta(dtype=torch.float64)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, a, _, meta = sample(t)
    handle = meta.handle
    assert b"B_SPLINE_CURVE_WITH_KNOTS" in handle.export_step_bytes()
    stats = handle.analytical_seeding_stats()
    assert stats["full_fallback_params"] == stats["local_probe_steps"] == 0
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    x, y, z = v.detach().T
    z = z-8.
    disk = torch.hypot(x, y) < 5.-1e-8
    opening = (~disk) & (z.abs() < 7.)
    assert int(disk.sum()) == 88 and int(opening.sum()) == 89
    assert (sign*x[opening] < 0.).all()
    assert (x[disk]*c+z[disk]*s).abs().max() < 1e-9
    on_tool = torch.hypot(y-.35, c*z-s*x)
    assert (on_tool[disk | opening]-1.5).abs().max() < 1e-9
    a0, b0, c0 = v[f.long()].unbind(1)
    grad, = torch.autograd.grad((a0*torch.cross(b0, c0, dim=1)).sum()/6, t)
    assert abs(float(grad[0])/(-math.pi*1.5**2)-1.) < .01
    assert abs(float(grad[3])) < 1e-9
    for i in range(len(t)):
        speed = torch.frombuffer(bytearray(handle.forward_velocities_bytes(i)), dtype=t.dtype).reshape_as(v)
        if i == 0:
            assert speed[~disk].abs().max() < 1e-9
            torch.testing.assert_close(speed[disk], t.new_tensor([sign*c, 0., sign*s]).expand_as(speed[disk]),
                                       atol=1e-9, rtol=0.)
        if i == 2:
            expected = torch.stack((s*(.35-y), s*x-c*z, c*(y-.35)), dim=1)*math.radians(axis)
            torch.testing.assert_close(speed[disk], expected[disk], atol=1e-9, rtol=0.)
        samples = []
        for side in (1, -1):
            u = t.detach().clone()
            u[i] += side*1e-6
            w, g, normals, indices, _, fresh = sample(u)
            assert meta.signature == fresh.signature and handle.same_mesh_layout(fresh.handle)
            assert torch.equal(g, f) and torch.equal(indices, a)
            for raw, actual in [(handle.evaluate_frozen_f64_bytes(u.tolist()), w),
                                (handle.evaluate_frozen_normals_f64_bytes(u.tolist()), normals)]:
                frozen = torch.frombuffer(bytearray(raw), dtype=t.dtype).reshape_as(actual)
                torch.testing.assert_close(frozen, actual, atol=1e-7, rtol=0.)
            samples.append(w)
        torch.testing.assert_close(speed, (samples[0]-samples[1])/2e-6, atol=1e-6, rtol=0.)
