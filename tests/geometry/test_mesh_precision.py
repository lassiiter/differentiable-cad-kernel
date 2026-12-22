"""Rounding must not silently flatten or invert an oriented triangle."""
import numpy as np
import pytest
import torch

import solidgrad as dc
from tests.geometry.test_trimmed_moments import program


def plate(gap):
    # A corner of the arc lies nearest the wall, and the wall is at 1012, where
    # neighbouring float32 numbers are 6e-5 apart.
    p = program(gap=gap, reverse=False, tilt=0., angle=0.)
    t = p.initial_theta(dtype=torch.float64).detach()
    t[7] = 1000.
    return p, t.requires_grad_()


@pytest.mark.parametrize("normals", [False, True])
@pytest.mark.parametrize("retained", [False, True])
def test_rounded_clearance(normals, retained):
    p, t = plate(1e-5)
    call = p.forward_with_normals if normals else p.forward
    cap = p.capture(t, circle_segments=48) if retained else None
    args = dict(circle_segments=48, pre_captured=cap)
    with pytest.raises(dc.CadBuildError, match="float32.*triangle"):
        call(t, mesh_dtype=torch.float32, **args)
    v, f, *_ = call(t, mesh_dtype=torch.float64, **args)
    a, b, c = v[f.long()].unbind(1)
    assert (torch.linalg.cross(b-a, c-a).norm(dim=1) > 0.).all()
    assert torch.autograd.grad(v[:, 0].sum(), t)[0][7].item() == pytest.approx(len(v))


def test_checked_frozen_positions():
    p, t = plate(2e-4)
    v, _, meta = p.forward(t, circle_segments=48, mesh_dtype=torch.float32, retain_handle=True)
    h = meta.handle
    assert h.evaluate_frozen_f32_bytes(t.tolist()) == v.detach().numpy().tobytes()
    u = t.detach().clone()
    u[1] += 1.9e-4
    assert h.evaluate_frozen_f64_bytes(u.tolist())
    with pytest.raises(dc.CadBuildError, match="float32.*triangle"):
        h.evaluate_frozen_f32_bytes(u.tolist())
    assert h.export_step_bytes().startswith(b"ISO-10303")


@pytest.mark.parametrize("dy", [0., -2e-8])
def test_stl_refuses_flat_or_inverted_rounding_before_write(tmp_path, dy):
    # Rounding puts the third vertex on the baseline in the first
    # case and across it in the second.
    x = 2.**24
    v = np.array([[0., x, 0.], [2., x+2., 0.], [1., x+1.+dy, 0.]])
    if not dy:
        v[1, 1] = x+.5
        v[2, 1] = x+.75
    else:
        v[0, 1] -= .25
    path = tmp_path/"part.stl"
    path.write_bytes(b"original")
    with pytest.raises(dc.CadBuildError, match="float32.*triangle"):
        dc.export_stl(v, [[0, 1, 2]], path)
    assert path.read_bytes() == b"original"


def test_stl_tiny_regular_triangle(tmp_path):
    path = tmp_path/"part.stl"
    dc.export_stl([[0., 0., 0.], [1e-10, 0., 0.], [0., 1e-10, 0.]], [[0, 1, 2]], path)
    np.testing.assert_array_equal(np.frombuffer(path.read_bytes(), "<f4", 3, 84), [0., 0., 1.])


def test_stl_checks_already_rounded_input(tmp_path):
    path = tmp_path/"part.stl"
    v = np.array([[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]], dtype=np.float32)
    with pytest.raises(dc.CadBuildError, match="triangle"):
        dc.export_stl(v, [[0, 1, 2]], path)
    assert not path.exists()
    v[2, 1] = 1.e-20
    dc.export_stl(v, [[0, 1, 2]], path)
    np.testing.assert_array_equal(np.frombuffer(path.read_bytes(), "<f4", 3, 84), [0., 0., 1.])
