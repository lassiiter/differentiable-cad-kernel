"""Continuous volume on supported joined captures."""

import math

import pytest
import torch

import solidgrad as dc
from solidgrad import _solidgrad

if not hasattr(_solidgrad, "capture_joined"):
    pytest.skip("requires the joined-bore-study extension", allow_module_level=True)


def model():
    m = dc.Model()
    h = m.param("height", 8.)
    k = m.param("shared", 1.)
    d = m.param("distance", 1.85)
    rx = m.param("tilt", 17.)
    m.param("unused", 0.)
    part = m.cube(12., 10., h).fillet(k*1.25)
    for x in (5., 5.+d):
        part = part.difference(m.cylinder(k*k, h+2., segments=48).translate(x, 5., -1.))
    return m.compile(part.rotate(rx, 0., 0.))


def test_continuous_volume_and_shared_gradient():
    p = model()
    t = p.initial_theta()
    q = p.capture_joined(t)
    volume = p.joined_volume(t, pre_captured=q)
    assert volume.item() == q.solid_volume == p.joined_volume(t, circle_segments=48).item()
    assert abs(volume.item()-q.volume) > .001
    upstream = -2.75
    g, = torch.autograd.grad(upstream*volume, t)
    assert g.tolist() == q.solid_volume_pullback(upstream)
    assert g[-2:].tolist() == [0., 0.]
    assert g[2].item() == pytest.approx(-upstream*8.*math.sqrt(4.-1.85**2))
    v = t.new_tensor([.3, -.2, .15, 2., 1.])
    assert g.dot(v).item() == pytest.approx(upstream*q.solid_volume_rate(v.tolist()))
    assert torch.autograd.gradcheck(p.joined_volume, t, eps=1e-5, atol=1e-6, rtol=0.)
    y = t.detach().clone()
    y[1] = 1.01
    y.requires_grad_()
    child = q.trial(y.tolist())
    got, = torch.autograd.grad(p.joined_volume(y, pre_captured=child), y)
    expected, = torch.autograd.grad(p.joined_volume(y), y)
    assert torch.equal(got, expected)
    assert child.solid_volume != q.solid_volume


def test_seed_and_context_guards():
    p = model()
    t = p.initial_theta()
    q = p.capture_joined(t)
    for seed in (math.inf, math.nan):
        with pytest.raises(dc.DiffError):
            q.solid_volume_pullback(seed)
        with pytest.raises(dc.DiffError):
            q.solid_volume_rate([seed]*len(t))
    with pytest.raises(dc.DiffError):
        q.solid_volume_rate([])
    with pytest.raises(dc.SolidGradError):
        model().joined_volume(t, pre_captured=q)
    with pytest.raises(dc.SolidGradError):
        p.joined_volume(t, pre_captured=q, circle_segments=48)
    different = t.detach().clone()
    different[-1] = 2.
    with pytest.raises(dc.SolidGradError):
        p.joined_volume(different, pre_captured=q)
    value_only = p.capture_joined(t, retain_for_grad=False)
    with pytest.raises(dc.SolidGradError):
        p.joined_volume(t, pre_captured=value_only)
    with torch.no_grad():
        assert p.joined_volume(t, pre_captured=value_only).item() == q.solid_volume
        assert p.joined_volume(t.float()).dtype == torch.float32
    with pytest.raises(TypeError):
        p.joined_volume(t.int())
    value = p.joined_volume(t, pre_captured=q)
    with torch.no_grad():
        t[0] += .25
    with pytest.raises(RuntimeError, match="modified by an inplace operation"):
        value.backward()
