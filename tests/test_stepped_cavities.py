"""Moving floors and shoulders must participate in both volume and first moments."""
import math

import dcad as dc
import pytest
import torch


@pytest.mark.parametrize("bottom", [False, True])
@pytest.mark.parametrize("through", [False, True])
def test_floor_and_shoulder_rates(bottom, through):
    m = dc.Model()
    depth = m.param("depth", 3.)
    h = m.param("height", 10.)
    x = m.param("x", 6.)
    stock = m.cube(20., 15., h)
    part = stock - m.cylinder(3., depth+1.).translate(x, 6., -1. if bottom else h-depth)
    if through:
        part = part - m.cylinder(1., h+2.).translate(x, 6., -1.)
    p = m.compile(part)
    t = p.initial_theta(dtype=torch.float64)
    a = p.plate_moments(t, circle_segments=24)
    b = p.plate_moments(t, circle_segments=48)
    torch.testing.assert_close(a, b, rtol=0., atol=1e-9)
    radius_sq = float(through)
    shoulder = math.pi*(9.-radius_sq)
    removed = math.pi*10.*radius_sq+3.*shoulder
    assert a[0].item() == pytest.approx(3000.-removed, abs=1e-9)
    dv, = torch.autograd.grad(a[0], t, retain_graph=True)
    assert dv.tolist() == pytest.approx([-shoulder, 300.-math.pi*radius_sq, 0.], abs=1e-9)
    mx, = torch.autograd.grad(a[1], t, retain_graph=True)
    mz, = torch.autograd.grad(a[3], t)
    assert mx[2].item() == pytest.approx(-removed, abs=1e-9)
    assert mz[0].item() == pytest.approx(-shoulder*(3. if bottom else 7.), abs=1e-9)
    assert torch.autograd.gradcheck(p.plate_moments, t, eps=1e-5, atol=1e-6)


@pytest.mark.parametrize("kind", ["side", "overlap", "clipped_floor"])
def test_partial_walls_cannot_supply_full_disk_moments(kind):
    m = dc.Model()
    r = m.param("r", 3.)
    part = m.cube(20., 15., 10.)
    part = part - m.cylinder(r, 4.).translate(1. if kind == "side" else 6., 6., 7.)
    if kind == "overlap":
        part = part - m.cylinder(2., 4.).translate(10., 6., 7.)
    elif kind == "clipped_floor":
        part = part - m.cube(2., 2., 12.).translate(5., 5., -1.)
    p = m.compile(part)
    with pytest.raises(dc.DcadError):
        p.plate_moments(p.initial_theta())
