"""Face selection and correspondence on an oriented open box."""

import math

import pytest
import torch

import solidgrad as dc


def test_rotated_open_face_references_and_layout():
    m = dc.Model()
    width = m.param("width", 24.)
    depth = m.param("depth", 1.5)
    box = m.cube(30., width, 12.).rotate(27., 0., 0.).rotate(0., 0., -43.)
    angle = math.radians(-43.)
    normal = [-depth*math.cos(angle), -depth*math.sin(angle), 0.]
    named = m.compile(box.shell_open(depth, [{"name": "n0:left"}]))
    oriented = m.compile(box.shell_open(depth, [{"normal": normal}]))
    t = named.initial_theta(dtype=torch.float64, requires_grad=False)
    base = named.capture(t.tolist())
    for delta in (0., 1e-5, -1e-5):
        u = [24.+delta, 1.5]
        expected = named.capture(u)
        actual = oriented.capture(u)
        assert actual.vertices_f64_bytes() == expected.vertices_f64_bytes()
        assert base.same_mesh_layout(expected)
        assert expected.triangles_u32_bytes() == actual.triangles_u32_bytes()
        assert expected.attr_triangles_u32_bytes() == actual.attr_triangles_u32_bytes()
        assert expected.triangle_faces_u32_bytes() == actual.triangle_faces_u32_bytes()


@pytest.mark.parametrize("selector,reason", [
    ({"normal": [0., 0., 0.]}, "finite and nonzero"),
    ({"normal": [0., 1., 1.]}, "no planar face"),
    ({"name": "cube:top", "normal": [0., 0., 1.]}, "cube:top"),
])
def test_invalid_reference(selector, reason):
    m = dc.Model()
    box = m.cube(30., 24., 12.)
    p = m.compile(box.shell_open(m.param("depth", 1.5), [selector]))
    with pytest.raises(dc.CadBuildError, match=reason):
        p.capture([1.5])


def test_capture_seeding_counts():
    m = dc.Model()
    p = m.compile(m.cube(30., 24., m.param("height", 12.)))
    stats = p.capture([12.]).analytical_seeding_stats()
    assert stats == dict(analytical_steps=1, boolean_provenance_steps=0,
                         local_probe_steps=0, full_fallback_params=0)
    with pytest.raises(dc.SolidGradError, match="retain_for_grad"):
        p.capture([12.], retain_for_grad=False).analytical_seeding_stats()


@pytest.mark.parametrize("openings", [
    [{"name": "n0:top"}],
    [{"name": "n0:top"}, {"name": "n0:bottom"}],
])
def test_moving_plane_derivatives(openings):
    m = dc.Model()
    angle = m.param("angle", 24.)
    t = m.param("thickness", 1.5)
    box = m.cube(30., 24., 12.).rotate(angle, 0., 0.).translate(4., -7., 3.)
    p = m.compile(box.shell_open(t, openings))
    x = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, _, n, _, _, meta = p.forward_with_normals(x, mesh_dtype=x.dtype, retain_handle=True)
    stats = meta.handle.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    # Select a wall with a moving normal and check its exact angular velocity.
    i = n[:, 2].argmax()
    rate, = torch.autograd.grad(n[i, 1], x)
    assert rate.tolist() == pytest.approx([-math.pi/180*n[i, 2].item(), 0.], abs=1e-12)
    for k in range(2):
        data = meta.handle.forward_velocities_bytes(k, 1e-8)
        assert data == meta.handle.forward_velocities_bytes(k, 1e-4)
        velocity = torch.frombuffer(bytearray(data), dtype=x.dtype).reshape_as(v)
        step = torch.eye(2, dtype=x.dtype)[k]*1e-5
        plus, minus = [p.forward_with_normals(u, mesh_dtype=x.dtype)[0] for u in (x+step, x-step)]
        torch.testing.assert_close(velocity, (plus-minus)/2e-5, atol=1e-8, rtol=0.)


def test_shell_probes_curves_and_moving_selectors():
    m = dc.Model()
    t = m.param("thickness", 1.5)
    tube = m.cylinder(10., 18.).shell_open(t, [{"normal": [0., 0., 1.]}])
    assert m.compile(tube).capture([1.5]).analytical_seeding_stats()["local_probe_steps"] == 1
    box = m.cube(30., 24., 12.).shell_open(t, [{"normal": [0., 0., t]}])
    assert m.compile(box).capture([1.5]).analytical_seeding_stats()["local_probe_steps"] == 1
