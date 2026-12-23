"""Faces that were meant to meet can miss by rounding. A looser fit accepts them."""
import math

import pytest
import torch

import solidgrad as sg


def rods(gap, **options):
    m = sg.Model()
    r, h = m.param("radius", 5.), m.param("height", 8.)
    return m.compile(m.cylinder(r, h) | m.cylinder(r, h).translate(gap, 0., 0.), **options)


def test_a_near_miss_is_refused_unless_a_looser_fit_is_allowed():
    theta = torch.tensor([5., 8.], dtype=torch.float64, requires_grad=True)
    with pytest.raises(sg.CadBuildError):
        rods(1e-6).capture(theta.detach())
    p = rods(1e-6, fit=1e-6)
    h = p.capture(theta.detach())
    assert 1e-9 < h.fit <= 1e-6
    volume = p.plate_moments(theta, pre_captured=h)[0]
    assert volume.item() == pytest.approx(math.pi*25.*8., rel=1e-6)
    rates, = torch.autograd.grad(volume, theta)
    wanted = theta.new_tensor([math.pi*80., math.pi*25.])
    torch.testing.assert_close(rates, wanted, rtol=1e-5, atol=0.)


def test_the_finest_fit_is_used_where_it_works():
    theta = torch.tensor([5., 8.], dtype=torch.float64)
    exact, loose = (rods(3., **o).capture(theta) for o in ({}, {"fit": 5e-6}))
    assert exact.fit == loose.fit
    assert exact.plate_moments() == loose.plate_moments()


@pytest.mark.parametrize("fit", [0., -1e-6, 1e-5, math.nan])
def test_a_fit_has_limits(fit):
    with pytest.raises(ValueError, match="fit"):
        rods(1., fit=fit)
