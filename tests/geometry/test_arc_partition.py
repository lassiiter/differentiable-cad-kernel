"""One circular cut can enter and exit through different sketch arcs."""
import math

import pytest
import torch

import solidgrad as dc
from tests.geometry.test_rim_clearance import cut, vectors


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


@pytest.mark.parametrize("angle", [37., 58.])
@pytest.mark.parametrize("reverse", [False, True])
def test_whole_45_degree_arcs_keep_their_sample_count(angle, reverse):
    # The wall hides one or two junctions. Each remaining complete
    # 45 degree arc spans exactly eight cells of the 64-interval grid.
    k = .4
    model = dc.Model()
    r = model.param("r", 1.7*k)
    gap = -k*(1.7*(1.-math.cos(math.radians(angle)))-.015)
    x = model.param("x", 12.*k-1.7*k-gap)
    start = -r if reverse else r
    path = model.sketch().move_to(start, 0.)
    for degrees in ((135., 90., 45.) if reverse else (45., 90., 135.)):
        a = math.radians(degrees)
        path.arc_to(r*math.cos(a), r*math.sin(a), center=(0., 0.), ccw=not reverse)
    path.arc_to(-start, 0., center=(0., 0.), ccw=not reverse).close()
    tool = path.extrude(12.*k).rotate(0., 0., -angle).translate(x, 5.*k+.17*k, -k)
    p = model.compile(model.cube(12.*k, 10.*k, 10.*k)-tool)
    t = p.initial_theta(dtype=torch.float64)
    h = p.capture(t, circle_segments=48)
    speed = vectors(h.forward_velocities_bytes(0))
    for step in (1e-6*k, 5e-7*k, 2.5e-7*k):
        edits = (t-t.new_tensor([step, 0.]), t+t.new_tensor([step, 0.]))
        for u in edits:
            assert h.same_mesh_layout(p.capture(u, circle_segments=48))
        lo, hi = [vectors(h.evaluate_frozen_f64_bytes(u.tolist())) for u in edits]
        torch.testing.assert_close((hi-lo)/(2*step), speed, atol=1e-6, rtol=0.)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("scale,offset", [(.5, -.005), (1., 0.), (3., .005)])
def test_shallow_opening_removes_junction(scale, offset, reverse):
    # Both crossings lie well beyond the internal station along the
    # curve even though it is less than a weld tolerance past the wall.
    gap = -5e-7
    p = cut(gap, reverse, scale=scale, angle=-73.+offset, shift=.12*scale)
    t = p.initial_theta(dtype=torch.float64)
    v, f, meta = p(t, circle_segments=48, retain_handle=True)
    h = meta.handle
    r, x = t.detach().tolist()
    wall = 12.*scale
    d = wall-x
    span = math.sqrt((r-d)*(r+d))
    q = t.new_tensor([[wall, 5.12*scale+sign*span, z]
                      for z in (0., 10.*scale) for sign in (-1., 1.)])
    dist, idx = torch.cdist(q, v.detach(), compute_mode="donot_use_mm_for_euclid_dist").min(1)
    assert dist.max() < 1e-8 and idx.unique().numel() == 4
    edges = torch.stack((f, f.roll(-1, 1)), dim=-1).view(-1, 2).long()
    keys = edges[:, 0]*len(v)+edges[:, 1]
    twins = edges[:, 1]*len(v)+edges[:, 0]
    assert keys.unique().numel() == len(keys)
    assert keys.sort().values.equal(twins.sort().values)
    grad, = torch.autograd.grad(v[idx[1], 1]-v[idx[0], 1], t)
    torch.testing.assert_close(grad, t.new_tensor([2.*r/span, 2.*d/span]), rtol=1e-7, atol=1e-7)
    torch.testing.assert_close(vectors(h.evaluate_frozen_f64_bytes(t.tolist())), v)
    with pytest.raises(dc.TopologyChangedError):
        h.evaluate_frozen_f64_bytes([r, x+2.*gap])


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("sign,length", [(-1., 1.01e-6), (1., 5e-6)])
def test_shallow_opening_keeps_distinct_junction(reverse, sign, length):
    r, wall, gap = 1.7, 12., -5e-7
    x = wall-r-gap
    d = wall-x
    span = math.sqrt((r-d)*(r+d))
    angle = sign*(math.atan2(span, d)+length/r)
    p = cut(gap, reverse, angle=math.degrees(angle)-73.)
    t = p.initial_theta(dtype=torch.float64)
    v, f, n, attrs, ids, meta = p.forward_with_normals(t, circle_segments=48, retain_handle=True)
    # The wall intersection slides along the wall. The nearby sketch
    # station stays fixed on the translating tool.
    expected = t.new_tensor([[wall, 5.+sign*span, 0.],
                             [x+r*math.cos(angle), 5.+r*math.sin(angle), 0.]])
    distances, loc = torch.cdist(expected, v.detach(), compute_mode="donot_use_mm_for_euclid_dist").min(1)
    assert distances.max() < 1e-8 and loc[0] != loc[1]
    mask = torch.isin(f, loc).sum(1) == 2
    assert mask.sum() == 2
    assert ids[mask].unique().numel() == 2
    normals = n[attrs[mask].long()]
    assert (normals[:, :, 0] < -.99).all(1).sum() == 1
    dx, = torch.autograd.grad(v[loc[0], 1]-v[loc[1], 1], t)
    torch.testing.assert_close(dx, t.new_tensor([sign*r/span-math.sin(angle), sign*d/span]),
                               atol=1e-7, rtol=1e-7)
    h = meta.handle
    speed = vectors(h.forward_velocities_bytes(1))
    torch.testing.assert_close(speed[loc[1]], t.new_tensor([1., 0., 0.]), rtol=0., atol=1e-7)
    assert h.export_step_bytes().count(b" = CIRCLE(") == 6
    with pytest.raises(dc.TopologyChangedError):
        h.evaluate_frozen_f64_bytes([r, x-gap*.05])
