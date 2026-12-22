"""Continuous mass on certified plate captures."""

import math

import pytest
import torch

import solidgrad as dc


def drilled(rounded=False, finish=None):
    m = dc.Model()
    w = m.param("width", 20.)
    h = m.param("height", 10.)
    r = m.param("r", 2.)
    x = m.param("x", 7.)
    block = m.cube(w, 15., h)
    if rounded:
        block = block.fillet_edges(m.param("corner", 1.5), direction=(0., 0., 1.))
    part = block - m.cylinder(r, 14.).translate(x, 6., -2.)
    if finish:
        part = getattr(part, finish)(m.param("size", .5), near=(9., 6., 0.))
    part = part.rotate(m.param("angle", 33.), 0., 0.).translate(2., m.param("y", 4.), -6.)
    return m.compile(part)


@pytest.mark.parametrize("rounded", [False, True])
@pytest.mark.parametrize("finish", [None, "fillet_edges", "chamfer_edges"])
def test_values_and_rates(rounded, finish):
    p = drilled(rounded, finish)
    t = p.initial_theta(dtype=torch.float64).requires_grad_()
    moments = p.plate_moments(t)
    torch.testing.assert_close(p.plate_moments(t, circle_segments=64), moments, rtol=0., atol=1e-10)
    if not finish:
        stock = (20.*15. - rounded*(4.-math.pi)*1.5**2)*10.
        hole = math.pi*4.*10.
        a = math.radians(33.)
        y = (7.5*stock-6.*hole)/(stock-hole)
        ctr = [(10.*stock-7.*hole)/(stock-hole)+2., y*math.cos(a)-5.*math.sin(a)+4.,
               y*math.sin(a)+5.*math.cos(a)-6.]
        torch.testing.assert_close(moments[1:]/moments[0], t.new_tensor(ctr))
        assert moments[0].item() == pytest.approx(stock-hole)
    assert torch.autograd.gradcheck(p.plate_moments, t, eps=1e-5, atol=2e-6, rtol=1e-6)


def test_handle_and_grad_mode():
    p = drilled()
    t = p.initial_theta(dtype=torch.float32).requires_grad_()
    h = p.capture(t)
    out = p.plate_moments(t, pre_captured=h)
    assert out.dtype == t.dtype
    out.sum().backward()
    assert t.grad.isfinite().all()
    detached = p.capture(t, retain_for_grad=False)
    with torch.no_grad():
        torch.testing.assert_close(out, p.plate_moments(t, pre_captured=detached))
    for program, q, n, handle in [(drilled(), t, 24, h), (p, t+1., 24, h),
                                  (p, t, 32, h)]:
        with pytest.raises(dc.SolidGradError):
            program.plate_moments(q, circle_segments=n, pre_captured=handle)
    with pytest.raises(TypeError):
        p.plate_moments(t, pre_captured=object())
    with pytest.raises(TypeError):
        p.plate_moments(t.long())


def test_undrilled_stock():
    m = dc.Model()
    p = m.compile(m.cube(10., 5., m.param("h", 3.)))
    t = p.initial_theta(dtype=torch.float64)
    y = p.plate_moments(t)
    assert y.tolist() == pytest.approx([150., 750., 375., 225.])
    assert torch.autograd.grad(y.sum(), t)[0].item() == pytest.approx(50.+250.+125.+150.)
