"""The cut chord, cylindrical rim and stock wall share a single endpoint."""
from collections import Counter
import math

import pytest
import torch

from test_rim_clearance import cut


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
    from test_rim_clearance import vectors

    k = .5
    angle = math.radians(21.)
    gap = -k*(1.7*(1.-math.cos(angle))+.0005)
    p = cut(gap, reverse, scale=k, shift=.13*k)
    t = p.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    # The circle also splits the stock wall, 0.000746 mm away.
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
def test_chord_replay_requires_same_short_edge(reverse):
    import dcad as dc

    k = .5
    gap = -k*(1.7*(1.-math.cos(math.radians(21.)))+.0005)
    p = cut(gap, reverse, scale=k, shift=.13*k)
    t = p.initial_theta(dtype=torch.float64)
    h = p.capture(t, circle_segments=48)
    # The two stations now lie outside the same merge radius.
    edit = t.detach().clone()
    edit[0] += .00015
    with pytest.raises(dc.DiffError, match="correspondence"):
        h.evaluate_frozen_f64_bytes(edit.tolist())
