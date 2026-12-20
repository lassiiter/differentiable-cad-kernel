"""Shallow openings must keep the sign of the solid's volume derivative."""
import math

import pytest
import torch

from test_rim_clearance import cut, vectors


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
    import dcad as dc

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
