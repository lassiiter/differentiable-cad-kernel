"""Rigidly placed box chamfers must use the stock's local edge limits."""

import numpy as np
import pytest
import torch

import solidgrad as dc


def program(method, size, d):
    m = dc.Model()
    dims = [m.param(f"x{i}", v) for i, v in enumerate(size)]
    distance = m.param("distance", d)
    roll = m.param("roll", 23.)
    stock = m.cube(*dims).rotate(roll, 0., 0.).rotate(0., 0., -31.).translate(2., -7., 4.)
    return m.compile(getattr(stock, method)(distance))


@pytest.mark.parametrize("method", ["chamfer", "chamfer_edges"])
@pytest.mark.parametrize("d", [3., 3.00075])
def test_reject_rotated_limit(tmp_path, method, d):
    p = program(method, (20., 8., 6.), d)
    t = p.initial_theta(dtype=torch.float64)
    with pytest.raises(dc.CadBuildError):
        p.capture(t)
    with pytest.raises(dc.CadBuildError):
        p.export_step(t, tmp_path/"collapsed.step")


@pytest.mark.parametrize("method", ["chamfer", "chamfer_edges"])
@pytest.mark.parametrize("size,d", [((12., 10., 8.), 3.9), ((10.,)*3, 4.875), ((20., 8., 6.), 1.8)])
def test_all_box_bevels_have_native_motion(method, size, d):
    p = program(method, size, d)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _, _, _, meta = p.forward_with_normals(t, mesh_dtype=t.dtype, retain_handle=True)
    assert len(v) == 24 and len(f) == 44
    stats = meta.handle.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6
    grad, = torch.autograd.grad(volume, t)
    expected = [*(np.prod(size)/np.array(size)-2*d*d), -4*d*sum(size)+16*d*d, 0.]
    np.testing.assert_allclose(grad.numpy(), expected, rtol=0, atol=1e-7)
    assert volume.item() == pytest.approx(np.prod(size)-2*d*d*sum(size)+16*d**3/3, abs=1e-8)
