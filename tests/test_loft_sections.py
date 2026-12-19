"""Ruled lofts preserve vertex correspondence through edits."""

import math

import pytest
import torch

import dcad as dc


@pytest.mark.parametrize("axis", [1., -1.])
def test_edit_to_collapsed_loft_is_rejected_on_rebuild_and_replay(axis, tmp_path):
    m = dc.Model()
    k = m.param("twist", .2)
    h = m.param("height", 8.)
    square = [(-1., -1.), (1., -1.), (1., 1.), (-1., 1.)]
    # A rotation plus scaling. k=0 shrinks the entire section to a point at t=1/4.
    top = [(-3*x-k*y, -3*y+k*x) for x, y in square]
    p = m.compile(m.loft([dict(points=square), dict(points=top, origin=(0., 0., h*axis))]))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, meta = p.forward(t, circle_segments=32, mesh_dtype=torch.float64, retain_handle=True)
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6
    # Integral of (1-4t)^2 + k^2 t^2 times base area and height.
    expected = 4*8*(7+.2**2)/3
    assert volume.item() == pytest.approx(expected, rel=.01)
    grad, = torch.autograd.grad(volume, t)
    assert grad[1].item() == pytest.approx(expected/8, rel=.01)
    assert grad[0].item() == pytest.approx(4*8*2*.2/3, rel=.01)
    pinched = [0., 8.]
    with pytest.raises(dc.CadBuildError, match="section collapses"):
        p.forward(t.new_tensor(pinched), expected_signature=meta.signature, circle_segments=32)
    with pytest.raises(dc.CadBuildError, match="section collapses"):
        p.export_step(pinched, tmp_path / "pinched.step")
    with pytest.raises(dc.DcadError, match="section collapses"):
        meta.handle.evaluate_frozen_f64_bytes(pinched)


def test_reflection_singular_away_from_midpoint():
    m = dc.Model()
    pentagon = [(math.cos(i*math.tau/5), math.sin(i*math.tau/5)) for i in range(5)]
    reflected = [(2*x, -2*y) for x, y in pentagon]
    p = m.compile(m.loft([dict(points=pentagon), dict(points=reflected, origin=(1, 2, 3))]))
    with pytest.raises(dc.CadBuildError, match="section collapses"):
        p.forward(p.initial_theta())


@pytest.mark.parametrize("r,k,step", [(2., 1e-6, 1e-6), (-2., 1e-4, 1e-4), (2., .5, 1e-8)])
def test_loft_motion_avoids_nearby_surface_changes(r, k, step):
    m = dc.Model()
    scale, twist, height = m.param("r", r), m.param("k", k), m.param("h", 10.)
    base = [(-3., -2.), (3., -2.), (3., 2.), (-3., 2.)]
    top = [(scale*x-twist*y, scale*y+twist*x) for x, y in base]
    p = m.compile(m.loft([dict(points=base), dict(points=top, origin=(0., 0., height))]))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _ = p.forward(t, circle_segments=32, mesh_dtype=t.dtype, probe_h=step)
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6
    g, = torch.autograd.grad(volume, t)
    expected = [80*(1+2*r), 160*k, 8*(1+r+r*r+k*k)]
    torch.testing.assert_close(g, t.new_tensor(expected), atol=1e-6, rtol=0.)


def test_loft_twist_changes_planar_support():
    m = dc.Model()
    k = m.param("k", 0.)
    base = [(-3., -2.), (3., -2.), (3., 2.), (-3., 2.)]
    top = [(x-k*y, y+k*x) for x, y in base]
    p = m.compile(m.loft([dict(points=base), dict(points=top, origin=(0., 0., 5.))]))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, _, _ = p.forward(t, circle_segments=32, mesh_dtype=t.dtype)
    with pytest.raises(dc.TopologyChangedError):
        torch.autograd.grad(v.sum(), t)


def test_loft_moving_normalized_frames_across_three_sections():
    m = dc.Model()
    tilt = m.param("tilt", .4)
    base = [(-3., -2.), (3., -2.), (3., 2.), (-3., 2.)]
    profiles = [dict(points=[(x-k*y, y+k*x) for x, y in base],
                     x_dir=(2., 0., tilt), y_dir=(0., 3., 0.), origin=(0., 0., h))
                for k, h in [(0., 0.), (.4, 5.), (-.2, 10.)]]
    p = m.compile(m.loft(profiles))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        v, f, n, _, _, _ = p.forward_with_normals(u, circle_segments=32, mesh_dtype=u.dtype)
        return v, f, n

    v, f, n = sample(t)
    step = 1e-5
    a, fa, b = sample(t.detach()+step)
    c, fc, e = sample(t.detach()-step)
    assert torch.equal(f, fa) and torch.equal(f, fc)
    rng = torch.Generator().manual_seed(14)
    for u, delta in [(v, a-c), (n, b-e)]:
        w = torch.randn(u.shape, generator=rng, dtype=t.dtype)/len(u)
        g, = torch.autograd.grad((u*w).sum(), t, retain_graph=True)
        assert g.item() == pytest.approx((delta*w).sum().item()/(2*step), abs=1e-7)


def test_twisted_loft_boolean_refuses_uncertified_bilinear_ssi():
    # Exact Booleans must not approximate a twisted bilinear loft side as a
    # plane: the cut is refused explicitly instead of sewing around a moved
    # intersection curve. The planar (untwisted) control still succeeds.
    def cut(k):
        m = dc.Model()
        base = [(-3., -2.), (3., -2.), (3., 2.), (-3., 2.)]
        top = [(x - k * y, y + k * x) for x, y in base]
        loft = m.loft([dict(points=base), dict(points=top, origin=(0., 0., 10.))])
        tool = m.cube(4., 2., 4.).translate(2., -1., 3.)
        p = m.compile(loft.difference(tool))
        return p.forward(p.initial_theta(dtype=torch.float64))

    with pytest.raises(dc.CadBuildError, match="uncertified.*Bilinear"):
        cut(.5)
    v, f, _ = cut(0.)
    a, b, c = v[f.long()].unbind(1)
    volume = float(((a * torch.cross(b, c, dim=1)).sum() / 6).detach())
    assert volume == pytest.approx(232.)
