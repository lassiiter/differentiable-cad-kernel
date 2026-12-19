"""Ruled lofts preserve vertex correspondence through edits."""

import math

import pytest
import torch

import dcad as dc


@pytest.mark.parametrize("axis", [1., -1.])
def test_edit_to_collapsed_loft_is_rejected_on_rebuild_and_replay(axis, tmp_path):
    m = dc.Model()
    k = m.param("twist", .2)
    h = m.param("height", 8.)
    square = [(-1., -1.), (1., -1.), (1., 1.), (-1., 1.)]
    # A rotation plus scaling. k=0 shrinks the entire section to a point at t=1/4.
    top = [(-3*x-k*y, -3*y+k*x) for x, y in square]
    p = m.compile(m.loft([dict(points=square), dict(points=top, origin=(0., 0., h*axis))]))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, meta = p.forward(t, circle_segments=32, mesh_dtype=torch.float64, retain_handle=True)
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6
    # Integral of (1-4t)^2 + k^2 t^2 times base area and height.
    expected = 4*8*(7+.2**2)/3
    assert volume.item() == pytest.approx(expected, rel=.01)
    grad, = torch.autograd.grad(volume, t)
    assert grad[1].item() == pytest.approx(expected/8, rel=.01)
    assert grad[0].item() == pytest.approx(4*8*2*.2/3, rel=.01)
    pinched = [0., 8.]
    with pytest.raises(dc.CadBuildError, match="section collapses"):
        p.forward(t.new_tensor(pinched), expected_signature=meta.signature, circle_segments=32)
    with pytest.raises(dc.CadBuildError, match="section collapses"):
        p.export_step(pinched, tmp_path / "pinched.step")
    with pytest.raises(dc.DcadError, match="section collapses"):
        meta.handle.evaluate_frozen_f64_bytes(pinched)


def test_reflection_singular_away_from_midpoint():
    m = dc.Model()
    pentagon = [(math.cos(i*math.tau/5), math.sin(i*math.tau/5)) for i in range(5)]
    reflected = [(2*x, -2*y) for x, y in pentagon]
    p = m.compile(m.loft([dict(points=pentagon), dict(points=reflected, origin=(1, 2, 3))]))
    with pytest.raises(dc.CadBuildError, match="section collapses"):
        p.forward(p.initial_theta())
