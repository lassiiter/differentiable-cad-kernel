"""One circular cut can enter and exit through different sketch arcs."""
import math

import pytest
import torch

import dcad as dc
from test_rim_clearance import cut, vectors


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("k,angle,shift", [
    (.4, 58., .0027222564020123576),
    (.4, 69., .06687276817615558),
    (1.3, 69., -1.0854363077192883),
])
def test_removed_partition_keeps_both_supports(k, angle, shift, reverse):
    a = math.radians(angle)
    gap = -k*(1.7*(1.-math.cos(a))-.015)
    p = cut(gap, reverse, scale=k, shift=shift, angle=-angle)
    t = p.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    stats = h.analytical_seeding_stats()
    assert stats["boolean_provenance_steps"] == 2
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    r, x = t.detach().tolist()
    d = 12.*k-x
    span = math.sqrt(r*r-d*d)
    beta = math.acos(d/r)
    assert beta > math.radians(73.)-a
    points = t.new_tensor([[12.*k, 5.*k+shift+sign*span, z]
                           for z in (0., 10.*k) for sign in (-1., 1.)])
    dist, idx = torch.cdist(points, v.detach(), compute_mode="donot_use_mm_for_euclid_dist").min(1)
    assert dist.max() < 1e-8 and idx.unique().numel() == 4
    for j, rate in enumerate((r/span, d/span)):
        expected = t.new_tensor([[0., -rate, 0.], [0., rate, 0.]]*2)
        speed = vectors(h.forward_velocities_bytes(j))
        torch.testing.assert_close(speed[idx], expected, atol=1e-7, rtol=0.)
        step = k*5e-7
        du = torch.zeros_like(t)
        du[j] = step
        lo, hi = [vectors(h.evaluate_frozen_f64_bytes(u.tolist())) for u in (t-du, t+du)]
        torch.testing.assert_close((hi-lo)/(2*step), speed, atol=1e-6, rtol=0.)
    m = p.plate_moments(t, circle_segments=48, pre_captured=h)
    grad, = torch.autograd.grad(m[0], t)
    target = [-10.*k*r*(math.pi-2.*beta), 20.*k*span]
    torch.testing.assert_close(grad, t.new_tensor(target), atol=1e-7, rtol=0.)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("sign", [-1., 1.])
def test_partition_crossing_needs_fresh_capture(reverse, sign):
    # The 73 degree sketch junction lies at 36 degrees in the stock frame.
    # Moving the cutter past it changes the wall count on the upper rim.
    gap = -1.7*(1.-math.cos(math.radians(36.)))+sign*5e-5
    p = cut(gap, reverse, angle=-37., shift=.13)
    t = p.initial_theta(dtype=torch.float64)
    h = p.capture(t, circle_segments=48)
    moved = t.detach().clone()
    moved[1] += sign*1e-4
    other = p.capture(moved, circle_segments=48)
    assert not h.same_mesh_layout(other)
    with pytest.raises(dc.TopologyChangedError):
        h.evaluate_frozen_f64_bytes(moved.tolist())
