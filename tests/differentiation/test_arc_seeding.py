"""Surface rates for verified, fixed-angle line and arc extrusions."""
import math

import pytest
import torch

import solidgrad as dc


@pytest.mark.parametrize("depth", [4., -4.])
@pytest.mark.parametrize("reverse", [True, False])
@pytest.mark.parametrize("notch", [True, False])
def test_semicircle_on_edge(depth, reverse, notch):
    m = dc.Model()
    r, x, h = m.param("radius", 1.4), m.param("center", 4.), m.param("height", depth)
    path = m.sketch().move_to(0., 0.)
    if reverse:
        path.line_to(0., 6.).line_to(x-r, 6.)
        path.arc_to(x+r, 6., center=(x, 6.), ccw=notch)
        path.line_to(10., 6.).line_to(10., 0.)
    else:
        path.line_to(10., 0.).line_to(10., 6.).line_to(x+r, 6.)
        path.arc_to(x-r, 6., center=(x, 6.), ccw=not notch)
        path.line_to(0., 6.)
    p = m.compile(path.close().extrude(h))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, meta = p(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    stats = meta.handle.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6.
    gradient, = torch.autograd.grad(volume, t)
    sign = -1 if notch else 1
    area = 60.+sign*math.pi*1.4**2/2.
    assert float(volume.detach()) == pytest.approx(area*abs(depth), rel=.01)
    assert gradient.tolist() == pytest.approx(
        [sign*math.pi*1.4*abs(depth), 0., math.copysign(area, depth)], rel=.01, abs=1e-9)
