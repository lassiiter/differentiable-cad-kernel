"""Adjacent and partial turns of circular helical tubes."""

import math

import pytest

import dcad as dc


def tube(scale=1.):
    m = dc.Model()
    height = m.param("rise", 12.*scale)
    turns = m.param("turns", 2.)
    return m.compile(m.sweep_helix(scale, 8.*scale, 6.*scale, height, turns))


@pytest.mark.parametrize("rise,turns", [
    (3., 2.), (-3., 2.), (3., -2.), (4.002, 2.), (1.5, .99905), (1.5, .9995),
])
def test_helix_rejects_intersecting_disks(rise, turns, tmp_path):
    p = tube()
    path = tmp_path/"bad.step"
    with pytest.raises(dc.CadBuildError, match="sections intersect"):
        p.capture([rise, turns])
    with pytest.raises(dc.CadBuildError, match="sections intersect"):
        p.export_step([rise, turns], path)
    assert not path.exists()


@pytest.mark.parametrize("rise,turns", [(4.004, 2.), (1.5, .999), (0., .75), (-3., 0.)])
def test_helix_preserves_clear_limits(rise, turns):
    assert tube().capture([rise, turns]).volume > 0.


@pytest.mark.parametrize("scale", [.1, 1., 10.])
def test_helix_same_panel_count_replay_refuses_new_overlap(scale):
    p = tube(scale=scale)
    cap = p.capture([4.004*scale, 2.])
    for evaluate in (cap.evaluate_frozen_f64_bytes, cap.evaluate_frozen_normals_f64_bytes):
        with pytest.raises(dc.DcadError, match="sections intersect"):
            evaluate([4.002*scale, 2.])
    assert cap.export_step_bytes().startswith(b"ISO-10303-21")


def test_doubly_normal_chord_contact():
    # Choose the angular separation first. Solve for the rise that
    # makes the chord perpendicular to both tangent directions.
    u = 11*math.pi/12
    k = -math.sin(u)*math.cos(u)/u
    height = 4*math.pi*math.sqrt(k)
    r = math.hypot(math.sin(u), math.sqrt(k)*u)
    m = dc.Model()
    wire = m.param("wire", r)
    p = m.compile(m.sweep_helix(wire, 1., 6., height, 2.))
    with pytest.raises(dc.CadBuildError, match="sections intersect"):
        p.capture([r])
    assert p.capture([r-1e-4]).volume > 0.
