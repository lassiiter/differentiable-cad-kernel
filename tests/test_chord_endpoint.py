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
