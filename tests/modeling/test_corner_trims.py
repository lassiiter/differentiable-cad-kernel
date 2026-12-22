"""A parallel drill only intersects the extension of the corner cylinder."""
import math
import pytest
import torch
import solidgrad as dc


def build(corner, x, y, *, flipped=False, finish=False):
    m = dc.Model()
    r = m.param("radius", 1.)
    p = m.cube(12., 12., 10.).fillet_edges(corner, direction=(0., 0., 1.))
    cutter = m.cylinder(r, 12.)
    if flipped:
        cutter = cutter.rotate(180., 0., 0.)
    p = p-cutter.translate(x, y, 11. if flipped else -1.)
    if finish:
        p = p.chamfer_edges(.35, near=(x+1.25, y, 10.))
    return m.compile(p)


@pytest.mark.parametrize("flipped", [False, True])
@pytest.mark.parametrize("coordinate", [3., 9.])
def test_trim_survives_both_drill_directions(tmp_path, flipped, coordinate):
    p = build(1.5, coordinate, coordinate, flipped=flipped, finish=True)
    t = torch.tensor([1.25], dtype=torch.float64, requires_grad=True)
    h = p.capture(t, circle_segments=48)
    m = p.plate_moments(t, pre_captured=h, circle_segments=48)
    v = 10.*(144.-1.5**2*(4.-math.pi)-math.pi*1.25**2)-math.pi*.35**2*(1.25+.35/3.)
    assert m[0].item() == pytest.approx(v, abs=1e-9)
    assert torch.autograd.grad(m[0], t)[0].item() == pytest.approx(-math.pi*(25.+.35**2), abs=1e-9)
    p.export_step(t, tmp_path/"corner.step")
    assert h.export_step_bytes()


def test_contact_is_refused(tmp_path):
    p = build(3., 1., 6.)
    with pytest.raises(dc.CadBuildError, match="tangent"):
        p.capture([1.], circle_segments=48)
    with pytest.raises(dc.CadBuildError, match="tangent"):
        p.export_step([1.], tmp_path/"bad.step")
    assert not (tmp_path/"bad.step").exists()


@pytest.mark.parametrize("gap", [-1e-5, -.001, .001])
def test_drill_just_past_the_side(gap):
    p = build(3., 1.+gap, 6.)
    t = p.initial_theta(dtype=torch.float64)
    a = math.acos(1.+gap) if gap < 0. else 0.
    removed = 10.*(math.pi-a+math.sin(a)*math.cos(a))
    volume = p.plate_moments(t)[0]
    assert volume.item() == pytest.approx(10.*(144.-9.*(4.-math.pi))-removed, rel=1e-10)
    assert torch.autograd.grad(volume, t)[0].item() == pytest.approx(-20.*(math.pi-a), rel=1e-8)


@pytest.mark.parametrize("gap", [-.01, -.1, -.25])
def test_crossing_a_straight_side_is_still_a_cut(tmp_path, gap):
    p = build(3., 1.+gap, 6.)
    h = p.capture([1.], circle_segments=48)
    assert h.export_step_bytes()
    p.export_step([1.], tmp_path/"crossing.step")
