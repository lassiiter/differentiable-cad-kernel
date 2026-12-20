"""The cut chord, cylindrical rim and stock wall share a single endpoint."""
from collections import Counter
import math

import pytest
import torch

from tests.geometry.test_rim_clearance import cut


@pytest.fixture(params=[(k, w) for k in (.5, 1., 3.) for w in (False, True)])
def endpoint(request):
    k, reverse = request.param
    angle = math.radians(21.)
    gap = -1.7*k*(1.-math.cos(angle))
    p = cut(gap, reverse, scale=k, shift=.13*k)
    t = p.initial_theta(dtype=torch.float64)
    r = float(t[0].detach())
    span = r*math.sin(angle)
    arc = math.pi-2.*angle
    area = r*r*arc/2. + span*r*math.cos(angle)
    return p, t, k, span, 10.*k*(120.*k*k-area), [-10.*k*r*arc, 20.*k*span]


def test_cap_and_continuous_volume(endpoint):
    p, t, k, span, target, gradient = endpoint
    v, f, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    directed = Counter((a, b) for tri in f.tolist() for a, b in zip(tri, tri[1:]+tri[:1]))
    assert all(a != b and n == directed[b, a] == 1 for (a, b), n in directed.items())
    a, b, c = v.detach()[f.long()].unbind(1)
    volume = (a*torch.linalg.cross(b, c)).sum()/6.
    assert float(volume) == pytest.approx(target, rel=1e-3)
    for z in (0., 10.*k):
        for y in (5.13*k-span, 5.13*k+span):
            point = t.new_tensor([12.*k, y, z])
            assert (v.detach()-point).norm(dim=1).min() < 1e-8
    m = p.plate_moments(t, circle_segments=48, pre_captured=meta.handle)
    assert float(m[0].detach()) == pytest.approx(target, rel=1e-10)
    grad, = torch.autograd.grad(m[0], t)
    torch.testing.assert_close(grad, t.new_tensor(gradient), atol=1e-8, rtol=0.)


def test_step_orientation(endpoint, tmp_path):
    cq = pytest.importorskip("cadquery")
    p, t, _, _, target, _ = endpoint
    path = tmp_path/"endpoint.step"
    p.export_step(t, path)
    for retained in (False, True):
        if retained:
            path.write_bytes(p.capture(t, circle_segments=48).export_step_bytes())
        solid = cq.importers.importStep(str(path)).val()
        assert solid.isValid() and len(solid.Solids()) == 1
        assert solid.Volume() == pytest.approx(target, rel=1e-6)


@pytest.mark.parametrize("reverse", [False, True])
def test_close_subdivision_keeps_chord_on_both_caps(reverse):
    from tests.geometry.test_rim_clearance import vectors

    k = .5
    angle = math.radians(21.)
    gap = -k*(1.7*(1.-math.cos(angle))+.0005)
    p = cut(gap, reverse, scale=k, shift=.13*k)
    t = p.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    # The continuation of the circle is 0.000746 mm away.
    # Only the chord fixes the lower rim of the opening on this side.
    y = 5.13*k-(12.*k-float(t[1].detach()))*math.tan(angle)
    for z in (0., 10.*k):
        point = t.new_tensor([12.*k, y, z])
        dist, idx = (v.detach()-point).norm(dim=1).min(0)
        assert dist < 1e-8
        grad, = torch.autograd.grad(v[idx, 1], t, retain_graph=True)
        torch.testing.assert_close(grad, t.new_tensor([0., math.tan(angle)]), atol=1e-7, rtol=0.)
        for j, rate in enumerate((0., math.tan(angle))):
            expected = t.new_tensor([0., rate, 0.])
            velocity = vectors(h.forward_velocities_bytes(j))[idx]
            torch.testing.assert_close(velocity, expected, atol=1e-7, rtol=0.)
            delta = torch.zeros_like(t)
            delta[j] = 5e-7
            plus, minus = [vectors(h.evaluate_frozen_f64_bytes(q.tolist()))[idx] for q in (t+delta, t-delta)]
            torch.testing.assert_close((plus-minus)/1e-6, expected, atol=1e-6, rtol=0.)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("offset,j,step", [(.0005, 0, .00015), (1e-5, 1, -2.5e-7)])
def test_chord_replay_tracks_the_active_wall_crossing(reverse, offset, j, step):
    import solidgrad as dc
    from tests.geometry.test_rim_clearance import vectors

    k = .5
    gap = -k*(1.7*(1.-math.cos(math.radians(21.)))+offset)
    p = cut(gap, reverse, scale=k, shift=.13*k)
    t = p.initial_theta(dtype=torch.float64)
    h = p.capture(t, circle_segments=48)

    # Extending the arc past the chord would introduce an extra station
    # whose handling can change during a smooth radius or center edit.
    edit = t.detach().clone()
    edit[j] += step
    v, _, n, _, _, meta = p.forward_with_normals(
        edit, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    assert h.same_mesh_layout(meta.handle)
    for fn, expected in ((h.evaluate_frozen_f64_bytes, v), (h.evaluate_frozen_normals_f64_bytes, n)):
        torch.testing.assert_close(vectors(fn(edit.tolist())), expected, atol=1e-8, rtol=0.)

    # Moving the tip back inside restores a second circular interval.
    edit = t.detach().clone()
    edit[1] -= .0005
    with pytest.raises(dc.TopologyChangedError):
        h.evaluate_frozen_f64_bytes(edit.tolist())


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("scale,shift", [(.75, .5936987215491305), (1.1, -.4834328897860892)])
def test_three_planes_exclude_nearby_circle(scale, shift, reverse):
    from tests.geometry.test_rim_clearance import vectors

    angle = math.radians(16.)
    advance = .0003*math.sin(angle)*math.cos(angle)
    gap = -(1.7*scale*(1.-math.cos(angle))+advance)
    p = cut(gap, reverse, scale=scale, shift=shift, angle=-16.)
    t = p.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    r, x = t.detach().tolist()
    d = 12.*scale-x
    dy = math.sqrt(r*r-d*d)
    # The chord meets the stock strictly inside the circle. The
    # cylindrical wall still defines the opposite end of the opening.
    assert 8e-5 < r-d/math.cos(angle) < 9e-5
    for z in (0., 10.*scale):
        for offset, rates in ((-d*math.tan(angle), [0., math.tan(angle)]),
                              (dy, [r/dy, d/dy])):
            point = t.new_tensor([12.*scale, 5.*scale+shift+offset, z])
            dist, idx = (v.detach()-point).norm(dim=1).min(0)
            assert dist < 1e-8
            grad, = torch.autograd.grad(v[idx, 1], t, retain_graph=True)
            torch.testing.assert_close(grad, t.new_tensor(rates), rtol=0., atol=1e-7)
            for j, rate in enumerate(rates):
                speed = vectors(meta.handle.forward_velocities_bytes(j))[idx]
                torch.testing.assert_close(speed, t.new_tensor([0., rate, 0.]), rtol=0., atol=1e-7)


@pytest.mark.parametrize("scale,angle,shift,advance", [
    (.5, 21., .065, .000005),
    (1., 21., .13, .00001),
    (.45, 24., -.23333480494684433, .00008005919089585),
])
def test_weld_keeps_both_planar_corners(scale, angle, shift, advance):
    from tests.geometry.test_rim_clearance import vectors

    a = math.radians(angle)
    gap = -(1.7*scale*(1.-math.cos(a))+advance)
    p = cut(gap, False, scale=scale, shift=shift, angle=-angle)
    t = p.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    d = 12.*scale-float(t[1].detach())
    y = 5.*scale+shift-d*math.tan(a)
    for z in (0., 10.*scale):
        point = t.new_tensor([12.*scale, y, z])
        dist, idx = (v.detach()-point).norm(dim=1).min(0)
        assert dist < 1e-8
        grad, = torch.autograd.grad(v[idx, 1], t, retain_graph=True)
        torch.testing.assert_close(grad, t.new_tensor([0., math.tan(a)]), atol=1e-7, rtol=0.)
        for j, rate in enumerate((0., math.tan(a))):
            speed = vectors(h.forward_velocities_bytes(j))[idx]
            torch.testing.assert_close(speed, t.new_tensor([0., rate, 0.]), atol=1e-7, rtol=0.)
    moments = p.plate_moments(t, circle_segments=48, pre_captured=h)
    slope, = torch.autograd.grad(moments[0], t)
    r = float(t[0].detach())
    expected = [-10.*scale*r*(math.pi-math.acos(d/r)-a),
                10.*scale*(math.sqrt(r*r-d*d)+d*math.tan(a))]
    torch.testing.assert_close(slope, t.new_tensor(expected), atol=1e-7, rtol=0.)


@pytest.mark.parametrize("scale", [.5, 1., 3.])
@pytest.mark.parametrize("reverse", [False, True])
def test_distinct_lower_arc_ends(scale, reverse):
    import solidgrad as dc
    from tests.geometry.test_rim_clearance import vectors

    a = math.radians(21.)
    c, s = math.cos(a), math.sin(a)
    gap = -scale*(1.7*(1.-c)-1e-5)
    p = cut(gap, reverse, scale=scale, shift=.13*scale)
    t = p.initial_theta(dtype=torch.float64)
    v, f, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    r, x = t.detach().tolist()
    wall, y = 12.*scale, 5.13*scale
    d = wall-x
    span = math.sqrt(r*r-d*d)
    edges = Counter((i, j) for tri in f.tolist() for i, j in zip(tri, tri[1:]+tri[:1]))
    assert all(i != j and n == edges[j, i] == 1 for (i, j), n in edges.items())
    for z in (0., 10.*scale):
        pts = t.new_tensor([[x+r*c, y-r*s, z], [wall, y-span, z]])
        dist, idx = torch.cdist(pts, v.detach(), compute_mode="donot_use_mm_for_euclid_dist").min(1)
        assert dist.max() < 1e-9 and idx[0] != idx[1]
        for j, (tip, dy) in enumerate((([c, -s, 0.], -r/span), ([1., 0., 0.], -d/span))):
            rates = t.new_tensor([tip, [0., dy, 0.]])
            torch.testing.assert_close(vectors(h.forward_velocities_bytes(j))[idx], rates, atol=1e-7, rtol=0.)
            step = 5e-7*scale
            du = torch.zeros_like(t)
            du[j] = step
            lo, hi = [vectors(h.evaluate_frozen_f64_bytes(u.tolist()))[idx] for u in (t-du, t+du)]
            torch.testing.assert_close((hi-lo)/(2*step), rates, atol=1e-6, rtol=0.)
        grad, = torch.autograd.grad(v[idx, 1].sum(), t, retain_graph=True)
        torch.testing.assert_close(grad, t.new_tensor([-s-r/span, -d/span]), atol=1e-7, rtol=0.)
    volume = p.plate_moments(t, circle_segments=48, pre_captured=h)[0]
    expected = [-10.*scale*r*(math.pi-2.*math.acos(d/r)), 20.*scale*span]
    torch.testing.assert_close(torch.autograd.grad(volume, t)[0], t.new_tensor(expected), atol=1e-7, rtol=0.)
    # An edit across the end of the sketch chord needs a fresh capture.
    with pytest.raises(dc.TopologyChangedError):
        h.evaluate_frozen_f64_bytes([r, x+2e-5*scale])


def test_inconsistent_wall_corner_stays_unsupported(endpoint):
    import solidgrad as dc

    # Only exact contact places both planes and the cylinder at one vertex.
    p, t, *_ = endpoint
    with pytest.raises(dc.DiffError, match="implicit vertex system inconsistent"):
        p.capture(t, circle_segments=48).forward_velocities_bytes(0)



@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("scale,shift,gap", [
    (.6, -.4557721150877371, -.1645811808127058),
    (.6, -.4557721150877371, -.16462311434110308),
    (.6, -.4557721150877371, -.16466504786950034),
    (1.4, -.6497511023953371, -.3840730754637236),
])
def test_short_cap_edge_keeps_the_trim_and_replays(scale, shift, gap, reverse):
    from tests.geometry.test_rim_clearance import vectors

    p = cut(gap, reverse, scale=scale, shift=shift, angle=-33.)
    t = p.initial_theta(dtype=torch.float64)
    v, _, n, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    r, x = t.detach().tolist()
    c, s = math.cos(math.radians(33.)), math.sin(math.radians(33.))
    tip = t.new_tensor([[x-r*c, 5.*scale+shift+r*s, z] for z in (0., 10.*scale)])
    distance, idx = torch.cdist(tip, v.detach(), compute_mode="donot_use_mm_for_euclid_dist").min(1)
    assert distance.max() < 1e-8
    for fn, expected in ((h.evaluate_frozen_f64_bytes, v), (h.evaluate_frozen_normals_f64_bytes, n)):
        torch.testing.assert_close(vectors(fn(t.tolist())), expected, atol=1e-8, rtol=0.)
    for j, direction in enumerate(([-c, s, 0.], [1., 0., 0.])):
        rate = vectors(h.forward_velocities_bytes(j))
        torch.testing.assert_close(rate[idx], t.new_tensor(direction).expand(2, 3), atol=1e-7, rtol=0.)
        du = torch.zeros_like(t)
        du[j] = step = scale*5e-7
        lo, hi = [vectors(h.evaluate_frozen_f64_bytes(q.tolist())) for q in (t-du, t+du)]
        torch.testing.assert_close((hi-lo)/(2*step), rate, atol=1e-6, rtol=0.)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("mirror", [False, True])
def test_off_center_chord_interpolation_and_replay(mirror, reverse):
    """A chord away from the diameter moves with both radius and center."""
    import solidgrad as dc
    from tests.geometry.test_rim_clearance import vectors

    sign = -1. if mirror else 1.
    a, mid, b = (sign*math.radians(q) for q in (-21., 50., 125.))
    model = dc.Model()
    r = model.param("radius", .85)
    x = model.param("x", 6.-.85*math.cos(a)+9e-6)
    start, end = (b, a) if reverse else (a, b)
    path = model.sketch().move_to(r*math.cos(start), r*math.sin(start))
    for angle in (mid, end):
        path.arc_to(r*math.cos(angle), r*math.sin(angle), center=(0., 0.), ccw=mirror == reverse)
    tool = path.close().extrude(6.).translate(x, 2.6, -.5)
    p = model.compile(model.cube(6., 5., 5.)-tool)
    t = p.initial_theta(dtype=torch.float64)

    def build(u):
        return p.forward_with_normals(u, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)

    v, _, _, _, _, meta = build(t)
    h = meta.handle
    radius, cx = t.detach().tolist()
    slope = (math.sin(b)-math.sin(a))/(math.cos(b)-math.cos(a))
    radial = math.sin(a)-slope*math.cos(a)
    y = 2.6+radius*radial+(6.-cx)*slope
    q = t.new_tensor([[6., y, z] for z in (0., 5.)])
    distance, idx = torch.cdist(q, v.detach(), compute_mode="donot_use_mm_for_euclid_dist").min(1)
    assert distance.max() < 1e-8
    pullback, = torch.autograd.grad(v[idx, 1].mean(), t)
    torch.testing.assert_close(pullback, t.new_tensor([radial, -slope]), atol=1e-7, rtol=0.)
    for j, rate in enumerate((radial, -slope)):
        velocity = vectors(h.forward_velocities_bytes(j))
        torch.testing.assert_close(velocity[idx], t.new_tensor([[0., rate, 0.]]*2), atol=1e-7, rtol=0.)
        du = torch.zeros_like(t)
        du[j] = 2.5e-7
        pair = []
        for u in (t.detach()-du, t.detach()+du):
            fresh, _, _, _, _, other = build(u)
            assert h.same_mesh_layout(other.handle)
            frozen = vectors(h.evaluate_frozen_f64_bytes(u.tolist()))
            torch.testing.assert_close(frozen, fresh, atol=1e-8, rtol=0.)
            pair.append(fresh)
        torch.testing.assert_close((pair[1]-pair[0])/5e-7, velocity, atol=1e-6, rtol=0.)
