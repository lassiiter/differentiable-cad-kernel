"""Mass and native Jacobians of a stock block with a circular segment removed."""
import math

import pytest
import torch

import solidgrad as dc


def program(gap, reverse, chord=0., angle=-21., depth=12., tilt=13., shift=0., scale=1.):
    model = dc.Model()
    r = model.param("radius", 1.7*scale)
    cx = model.param("x", (12.-1.7)*scale-gap)
    cy = model.param("y", 5.*scale+shift)
    a = model.param("angle", angle)
    width = model.param("width", 12.*scale)
    height = model.param("height", 10.*scale)
    pose = model.param("tilt", tilt)
    offset = model.param("offset", 2.)
    start = (-1. if reverse else 1.)*math.sqrt(1.-chord**2)
    path = model.sketch().move_to(r*start, r*chord)
    phi = math.radians(73.)
    path.arc_to(r*math.cos(phi), r*math.sin(phi), center=(0., 0.), ccw=not reverse)
    path.arc_to(-r*start, r*chord, center=(0., 0.), ccw=not reverse).close()
    tool = path.extrude(depth*scale).rotate(0., 0., a).translate(cx, cy, -scale)
    part = model.cube(width, 10.*scale, height)-tool
    return model.compile(part.rotate(pose, 0., 0.).translate(offset, 0., 0.))


def reference(t, chord=0., scale=1.):
    # Independent segment formulas. The area beyond the stock wall, if
    # present, lies entirely above the chord in these test placements.
    r, x, y, angle, w, h, pose, shift = t
    depth = 10.*scale
    section = r**2*(math.acos(chord)-chord*math.sqrt(1.-chord**2))
    first = (2./3.)*r**3*(1.-chord**2)**1.5
    d = w-x
    extra = excess = t.new_zeros(())
    if float((d-r).detach()) < -1e-12:
        span = torch.sqrt(r*r-d*d)
        extra = r*r*torch.acos(d/r)-d*span
        excess = (2./3.)*span**3
    a, p = torch.deg2rad(angle), torch.deg2rad(pose)
    area = section-extra
    v = h*(w*depth-area)
    mx = h*(w*w*depth/2.-x*area+first*torch.sin(a)+excess)
    my = h*(w*depth**2/2.-y*area-first*torch.cos(a))
    mz = v*h/2.
    return torch.stack([v, mx+shift*v, my*torch.cos(p)-mz*torch.sin(p),
                        mz*torch.cos(p)+my*torch.sin(p)])


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("gap,chord", [(.2, .16), (5e-5, 0.), (-1e-5, 0.), (-.01, .12)])
def test_trimmed_moments(reverse, gap, chord):
    p = program(gap, reverse, chord)
    t = p.initial_theta(dtype=torch.float64)
    handle = p.capture(t, circle_segments=48)
    measured = p.plate_moments(t, circle_segments=48, pre_captured=handle)
    torch.testing.assert_close(measured, reference(t, chord), rtol=1e-11, atol=1e-8)
    actual = t.new_tensor(handle.plate_moments_jacobian()).T
    expected = torch.autograd.functional.jacobian(lambda q: reference(q, chord), t)
    torch.testing.assert_close(actual, expected, rtol=1e-8, atol=1e-7)
    weights = t.new_tensor([.2, -.5, .6, .1])
    grad, = torch.autograd.grad(measured@weights, t)
    torch.testing.assert_close(grad, weights@expected, rtol=1e-8, atol=1e-7)
    with torch.no_grad():
        value = p.plate_moments(t, circle_segments=128)
    torch.testing.assert_close(value, measured, rtol=1e-11, atol=1e-8)


def test_blind_cut():
    p = program(.2, False, depth=6., tilt=0.)
    volume = p.plate_moments(p.initial_theta(dtype=torch.float64))[0].item()
    # The tool starts one below the block, so it reaches five into it.
    assert volume == pytest.approx(1200.-5.*math.pi*1.7**2/2.)


def test_arc_touching_the_wall():
    p = program(0., False, tilt=0.)
    t = p.initial_theta(dtype=torch.float64)
    torch.testing.assert_close(p.plate_moments(t), reference(t), rtol=1e-11, atol=1e-8)
