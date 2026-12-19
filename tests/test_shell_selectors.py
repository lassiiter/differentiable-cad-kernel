"""Face selection and correspondence on an oriented open box."""

import math

import pytest
import torch

import dcad as dc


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
    with pytest.raises(dc.DcadError, match="retain_for_grad"):
        p.capture([12.], retain_for_grad=False).analytical_seeding_stats()
