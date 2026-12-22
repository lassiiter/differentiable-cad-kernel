"""Adjacent and partial turns of circular helical tubes."""

import math

import pytest
import torch

import solidgrad as dc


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
    with pytest.raises(dc.CadBuildError, match="run into each other"):
        p.capture([rise, turns])
    with pytest.raises(dc.CadBuildError, match="run into each other"):
        p.export_step([rise, turns], path)
    assert not path.exists()


@pytest.mark.parametrize("rise,turns", [(4.01, 2.), (0., .75), (-3., 0.), (3., 0.)])
def test_helix_preserves_clear_limits(rise, turns):
    assert tube().capture([rise, turns]).volume > 0.


@pytest.mark.parametrize("scale", [.1, 1., 10.])
def test_helix_same_panel_count_replay_refuses_new_overlap(scale):
    p = tube(scale=scale)
    cap = p.capture([4.01*scale, 2.])
    for evaluate in (cap.evaluate_frozen_f64_bytes, cap.evaluate_frozen_normals_f64_bytes):
        with pytest.raises(dc.SolidGradError, match="run into each other"):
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
    with pytest.raises(dc.CadBuildError, match="run into each other"):
        p.capture([r])
    assert p.capture([.998*r]).volume > 0.


@pytest.mark.parametrize("height,turns", [(4.01, 2.), (-12., -2.), (1.5, .75)])
def test_helix_layout_and_volume_rates(height, turns):
    m = dc.Model()
    wire = m.param("wire", 1.)
    rise = m.param("rise", height)
    spin = m.param("turns", turns)
    p = m.compile(m.sweep_helix(wire, 8., 6., rise, spin))
    t = p.initial_theta(dtype=torch.float64)
    v, f, _, _, _, meta = p.forward_with_normals(t, circle_segments=48,
                                                 mesh_dtype=t.dtype, retain_handle=True)
    for step in (-1e-5, 1e-5):
        edited = t.detach()+step*t.new_tensor([1., 0., 0.])
        other = p.capture(edited, circle_segments=48)
        assert meta.handle.same_mesh_layout(other)
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.linalg.cross(b, c)).sum()/6.
    rates, = torch.autograd.grad(p.plate_moments(t, circle_segments=48, pre_captured=meta.handle)[0], t)
    length = math.hypot(height, math.tau*turns*8.)
    expected = math.pi*length
    assert abs(float(volume.detach())/expected-1.) < .02
    target = t.new_tensor([2*expected, math.pi*height/length, math.pi*(math.tau*8.)**2*turns/length])
    torch.testing.assert_close(rates, target, rtol=1e-8, atol=1e-9)
