"""Selective roundovers preserve box wall tangency under rigid motion."""

import numpy as np
import pytest
import torch

import dcad as dc


@pytest.mark.parametrize("axis", range(3))
@pytest.mark.parametrize("count", [1, 4])
def test_selected_roundover_motion(axis, count):
    m = dc.Model()
    size = [12., 10., 8.]
    yaw = m.param("yaw", 0.)
    radius = m.param("radius", 1.25)
    stock = m.cube(*size).rotate(0., 0., yaw)
    direction = np.eye(3)[axis]
    query = dict(direction=direction.tolist()) if count == 4 else dict(near=(direction*size[axis]/2).tolist())
    p = m.compile(stock.fillet_edges(radius, **query))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _, _, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    stats = h.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    velocity = np.frombuffer(h.forward_velocities_bytes(0)).reshape(-1, 3)
    np.testing.assert_allclose(velocity, np.cross([0., 0., np.pi/180.], v.detach().numpy()), atol=1e-9, rtol=0)
    a, b, c = v[f.long()].unbind(1)
    g, = torch.autograd.grad((a*torch.cross(b, c, dim=1)).sum()/6, t)
    expected = -2*count*size[axis]*(1-np.pi/4)*1.25
    assert abs(g[0].item()) < 1e-8
    assert abs(g[1].item()/expected-1) < .01


@pytest.mark.parametrize("parallel, bound", [(False, 8.), (True, 4.)])
@pytest.mark.parametrize("extra", [0., .001])
def test_selected_fillet_limit(tmp_path, parallel, bound, extra):
    m = dc.Model()
    r = m.param("r", bound+extra)
    box = m.cube(12., 10., 8.).rotate(23., 0., 0.).translate(4., -7., 1.)
    query = dict(direction=[1., 0., 0.]) if parallel else dict(near=[10., -7., 1.])
    p = m.compile(box.fillet_edges(r, **query))
    with pytest.raises(dc.CadBuildError):
        p.capture([bound+extra])
    with pytest.raises(dc.CadBuildError):
        p.export_step([bound+extra], tmp_path/"bad.step")
