"""Shallow openings must keep the sign of the solid's volume derivative."""
import math

import pytest
import torch

from tests.geometry.test_rim_clearance import cut, vectors


def signed_volume(v, f):
    a, b, c = v[f.long()].unbind(1)
    return (a * torch.cross(b, c, dim=1)).sum()/6


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("segments", [48, 128, 512])
@pytest.mark.parametrize("overlap", [1.e-5, .001])
def test_volume_tracks_circle_segment(reverse, segments, overlap):
    program = cut(-overlap, reverse)
    t = program.initial_theta(dtype=torch.float64)

    def build(q):
        return program.forward_with_normals(
            q, circle_segments=segments, mesh_dtype=t.dtype, retain_handle=True)

    v, f, _, _, _, meta = build(t)
    r, x = t.detach().tolist()
    d = 12. - x
    dy = math.sqrt((r-d)*(r+d))
    target = t.new_tensor([-10.*r*(math.pi-2.*math.atan2(dy, d)), 20.*dy])
    rate, = torch.autograd.grad(signed_volume(v, f), t)
    torch.testing.assert_close(rate, target, atol=0., rtol=.01)

    # Also differentiate the actual triangles, including midpoint motion.
    for i in range(2):
        h = 1.e-7
        direction = torch.zeros_like(t)
        direction[i] = h
        fresh, frozen = [], []
        for q in (t.detach()+direction, t.detach()-direction):
            w, g, *_ = build(q)
            fresh.append(signed_volume(w, g))
            moved = vectors(meta.handle.evaluate_frozen_f64_bytes(q.tolist()))
            frozen.append(signed_volume(moved, f))
        for plus, minus in (fresh, frozen):
            torch.testing.assert_close((plus-minus)/(2.*h), rate[i], atol=1.e-5, rtol=1.e-4)


@pytest.mark.parametrize("reverse", [False, True])
def test_changed_chord_sampling_needs_recapture(reverse):
    import solidgrad as dc

    # Four rail steps. The mean angular interval crosses the second
    # bin edge even though the sketch and its topology stay the same.
    depth = .001
    beta = math.acos(1. - depth/1.7)
    angle = -math.degrees(beta + 4.*(math.pi/32.)/1.25**2 + .00005)
    program = cut(-depth, reverse, angle=angle)
    t = program.initial_theta(dtype=torch.float64)
    plan = program.capture(t, circle_segments=128)
    changed = t.detach().clone()
    changed[1] += 1.e-5
    program.capture(changed, circle_segments=128)
    with pytest.raises(dc.DiffError, match="sampling changed, recapture"):
        plan.evaluate_frozen_f64_bytes(changed.tolist())


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("segments", [48, 128])
@pytest.mark.parametrize("angle,depth", [(-61., .00018), (-6., .00005), (-69., .00035)])
def test_short_crossing_preserves_volume_motion(reverse, segments, angle, depth):
    check_crossing_motion(reverse, segments, angle, depth)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("lower", [False, True])
@pytest.mark.parametrize("beta,width,segments", [(.1, .04, 48), (.17, .195, 128), (.27, .16, 48)])
def test_deep_crossing_preserves_volume_motion(reverse, lower, beta, width, segments):
    joint = math.degrees(beta+width)
    check_crossing_motion(reverse, segments, -joint if lower else joint-73.,
                          3.4*math.sin(beta/2.)**2)


def check_crossing_motion(reverse, segments, angle, depth):
    program = cut(-depth, reverse, angle=angle)
    t = program.initial_theta(dtype=torch.float64)
    r, x = t.detach().tolist()
    d = 12. - x
    dy = math.sqrt((r-d)*(r+d))
    beta = math.atan2(dy, d)
    expected = t.new_tensor([-10.*r*(math.pi-2.*beta), 20.*dy])
    v, f, _, _, _, meta = program.forward_with_normals(
        t, circle_segments=segments, mesh_dtype=t.dtype, retain_handle=True)
    grad, = torch.autograd.grad(signed_volume(v, f), t)
    torch.testing.assert_close(grad, expected, atol=0., rtol=.01)
    for j in range(2):
        delta = torch.zeros_like(t)
        delta[j] = 1.e-7
        diffs = []
        for u in (t.detach()-delta, t.detach()+delta):
            p = vectors(meta.handle.evaluate_frozen_f64_bytes(u.tolist()))
            diffs.append(signed_volume(p, f))
        torch.testing.assert_close((diffs[1]-diffs[0])/2.e-7, grad[j],
                                   atol=1.e-5, rtol=1.e-4)


@pytest.mark.parametrize("direction", [-1., 1.])
@pytest.mark.parametrize("beta,width,reuse", [
    (math.pi/32., .065, True),  # Both sides now use paired stations.
    (math.pi/32., .01, False),
    (.22, 2.*math.asin(math.sqrt(.076*2.)*math.sin(.22)/2.), False),
    (.012, 2.*math.asin(math.sqrt(2.e-7/1.7)), False),
])
def test_fan_to_strip_reuse(beta, width, reuse, direction):
    import solidgrad as dc

    def depth(offset):
        return 3.4*math.sin((beta+offset)/2.)**2

    h = direction*1.e-6
    program = cut(-depth(h), False, angle=math.degrees(beta+width)-73.)
    t = program.initial_theta(dtype=torch.float64)
    changed = t.detach().clone()
    changed[1] += depth(-h)-depth(h)
    plans = [program.capture(q, circle_segments=48) for q in (t, changed)]
    if reuse:
        assert plans[0].same_mesh_layout(plans[1])
        torch.testing.assert_close(vectors(plans[0].evaluate_frozen_f64_bytes(changed.tolist())),
                                   vectors(plans[1].evaluate_frozen_f64_bytes(changed.tolist())))
        return
    assert not plans[0].same_mesh_layout(plans[1])
    with pytest.raises(dc.DiffError, match="rail layout changed, recapture"):
        plans[0].evaluate_frozen_f64_bytes(changed.tolist())


@pytest.mark.parametrize("reverse", [False, True])
def test_two_fans_share_the_opening_error_budget(reverse):
    # Both short rails have equal sweep. Each fan alone would be
    # below the tolerance, but together they lose over one percent.
    check_crossing_motion(reverse, 48, -36.5, 3.4*math.sin(.45/2.)**2)
