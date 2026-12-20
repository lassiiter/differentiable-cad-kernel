"""Analytical plane propagation and the limits of the line extrusion path."""

import pytest
import torch

import solidgrad as dc


def bracket(sign):
    m = dc.Model()
    w, s, h, t = [m.param(name, x) for name, x in zip(("w", "side", "height", "tilt"), (12., 2., sign*5., .2))]
    # Explicit line segments, clockwise profile, scalar depth along the raw
    # cross product. The sketch itself uses normalized coordinate axes.
    sketch = m.sketch(x_dir=(1., 0., t), y_dir=(0., 2., 0.))
    sketch.move_to(0, 0).line_to(0, 8).line_to(w, 8).line_to(w, 0).close()
    return m.compile(sketch.rect_hole(3, 2, s, s).extrude(h).rotate(14., -23., 9.))


@pytest.mark.parametrize("sign", [-1, 1])
def test_moving_frame_and_hole(sign):
    p = bracket(sign)
    x = p.initial_theta(dtype=torch.float64, requires_grad=True)
    w, s, h, t = x.unbind()
    volume = (8*w-s**2)*abs(h)*2*torch.sqrt(1+t**2)
    reference, = torch.autograd.grad(volume, x)
    for step in (1e-4, 1e-6, 1e-8):
        v, f, meta = p(x, probe_h=step, retain_handle=True)
        stats = meta.handle.analytical_seeding_stats(step)
        assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
        a, b, c = v[f.long()].unbind(1)
        actual = (a*torch.cross(b, c, dim=1)).sum()/6
        gradient, = torch.autograd.grad(actual, x)
        torch.testing.assert_close(actual, volume, rtol=0., atol=1e-9)
        torch.testing.assert_close(gradient, reference, rtol=0., atol=1e-9)


def test_explicit_hole_edges():
    m = dc.Model()
    side = m.param("side", 3.)
    points = [(2., 2.), (2.+side, 2.), (2.+side, 5.), (2., 5.)]
    encoded = [[dc.as_expr(z).to_dict() for z in point] for point in points]
    hole = dict(segments=[dict(kind="line", start=a, end=b)
                          for a, b in zip(encoded, encoded[1:]+encoded[:1])])
    p = m.compile(m.extrude([(0, 0), (10, 0), (10, 8), (0, 8)], (.5, 0., -4.), holes=[hole]))
    x = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, meta = p(x, retain_handle=True)
    stats = meta.handle.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    a, b, c = v[f.long()].unbind(1)
    gradient, = torch.autograd.grad((a*torch.cross(b, c, dim=1)).sum()/6, x)
    assert gradient.item() == pytest.approx(-12., abs=1e-9)


def test_arc_hole_still_uses_probes():
    m = dc.Model()
    radius = m.param("radius", 1.)
    s = m.sketch().move_to(0, 0).line_to(10, 0).line_to(10, 8).line_to(0, 8).close()
    p = m.compile(s.circle_hole(4, 4, radius).extrude(5.))
    stats = p.capture([1.]).analytical_seeding_stats()
    assert stats["local_probe_steps"] == 1 and stats["full_fallback_params"] == 0


def test_invalid_extrusion_and_stale_capture():
    p = bracket(1)
    x = p.initial_theta(dtype=torch.float64)
    base = p.capture(x)
    with pytest.raises(dc.SolidGradError, match="theta differs"):
        p.forward(x+1e-5, pre_captured=base)
    with pytest.raises(dc.SolidGradError):
        bracket(1).forward(x, pre_captured=base)
    with pytest.raises(dc.SolidGradError):
        p.forward(x, pre_captured=base, circle_segments=51)
    with pytest.raises(dc.SolidGradError):
        p.capture([12., 2., 0., .2])
