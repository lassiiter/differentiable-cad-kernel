"""A second rim must not erase the first finish or consume its web."""
import math

import pytest
import torch

import solidgrad as dc


def plate(method_a, method_b, *, lower=False, selector=False):
    m = dc.Model()
    x = m.param("x", 15.)
    a = m.param("size_a", .5)
    b = m.param("size_b", .35)
    cap = m.param("pick", 10.) if selector else 10.
    body = m.cube(20., 15., 10.) - m.cylinder(2., 12.).translate(8., 7., -1.)
    body = body - m.cylinder(1.5, 12.).translate(x, 7., -1.)
    body = getattr(body, method_a)(a, near=(10., 7., cap))
    body = getattr(body, method_b)(b, near=(x+1.5, 7., 0. if lower else 10.))
    return m.compile(body)


@pytest.mark.parametrize("a", ["fillet_edges", "chamfer_edges"])
@pytest.mark.parametrize("b", ["fillet_edges", "chamfer_edges"])
def test_both_moments_and_web(a, b, tmp_path):
    p = plate(a, b)
    t = p.initial_theta()
    h = p.capture(t, circle_segments=48)
    v = p.plate_moments(t, pre_captured=h, circle_segments=48)
    grad, = torch.autograd.grad(v[0], t)

    def slope(method, r, c):
        u, w = ((.5, 1./3.) if method == "chamfer_edges" else
                (1.-math.pi/4., 5./3.-math.pi/2.))
        return -math.pi*(4.*r*c*u+3.*c*c*w)

    assert grad.tolist() == pytest.approx([0., slope(a, 2., .5), slope(b, 1.5, .35)], abs=1e-9)
    # The two stems are separated even at a negative rim gap. The part is what a plate for
    # each of them has in common.
    m = dc.Model()
    x = m.param("x", 15.)
    single = [m.cube(20., 15., 10.) - m.cylinder(r, 12.).translate(at, 7., -1.)
              for r, at in ((2., 8.), (1.5, x))]
    single = [getattr(single[0], a)(.5, near=(10., 7., 10.)),
              getattr(single[1], b)(.35, near=(x+1.5, 7., 10.))]
    shared = m.compile(single[0] & single[1])
    for gap in (-.1, 0., 5e-9):
        if gap < 0. and a == b == "fillet_edges":
            continue  # the second ball rolls onto the first fillet, see below
        dims = [12.35+gap, .5, .35]
        if a == "chamfer_edges" or (b == "chamfer_edges" and gap >= 0.):
            got = p.capture(dims).plate_moments()[0]
            assert got == pytest.approx(shared.capture(dims[:1]).plate_moments()[0], rel=1e-12)
            continue
        with pytest.raises(dc.CadBuildError):
            p.capture(dims)
        with pytest.raises(dc.CadBuildError):
            p.export_step(dims, tmp_path/"invalid.step")
        assert not (tmp_path/"invalid.step").exists()
    assert p.capture([12.35001, .5, .35]).num_vertices > 0
    # Different end planes permit overlap in projection while both
    # enlarged ends still clear the opposing cylindrical stem.
    assert plate(a, b, lower=True).capture([12.25, .5, .35]).num_vertices > 0


def test_second_fillet_rolls_onto_the_first():
    p = plate("fillet_edges", "fillet_edges")
    x = [12.25, .5, .35]
    t = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    volume = p.plate_moments(t)[0]
    assert volume.item() == pytest.approx(2802.6718175, rel=5e-8)  # Open CASCADE
    grad, = torch.autograd.grad(volume, t)
    for k in range(3):
        ends = []
        for step in (-1e-4, 1e-4):
            y = list(x)
            y[k] += step
            ends.append(p.plate_moments(torch.tensor(y, dtype=torch.float64))[0].item())
        assert grad[k].item() == pytest.approx((ends[1]-ends[0])/2e-4, abs=1e-5)


def test_first_cap_switch_invalidates_paired_replay():
    p = plate("fillet_edges", "fillet_edges", selector=True)
    top = p.capture([15., .5, .35, 10.])
    bottom = p.capture([15., .5, .35, 0.])
    assert top.signature != bottom.signature
    t = p.initial_theta()
    stats = top.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    assert torch.autograd.gradcheck(p.plate_moments, t, eps=1e-5, atol=2e-6)
    assert torch.autograd.grad(p.plate_moments(t).sum(), t)[0][-1].item() == 0.
    with pytest.raises(dc.CadBuildError):
        p.capture([15., .5, .35, 5.])
    with pytest.raises(dc.SolidGradError):
        top.evaluate_frozen_f64_bytes([15., .5, .35, 0.])
