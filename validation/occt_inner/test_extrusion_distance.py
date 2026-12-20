"""Regressions for the mesh-independent normal extrusion distance."""
import math

import solidgrad
import pytest
import torch

DT = torch.float64


def part():
    m = solidgrad.Model()
    d = m.param("depth", 8.)
    r = m.param("radius", 2.)
    return m.compile(m.sketch().rect(-10, -10, 20, 20).circle_hole(0, 0, r).extrude(d))


def test_bore_wall_and_rims():
    model = part()
    x = model.initial_theta()
    p = torch.tensor([[1., 0., 5.], [-3., 0., 5.], [0., 1., -3.],
                      [0., -1., 9.], [5., 0., 9.]], dtype=DT, requires_grad=True)
    d = model.extrusion_distance(x, p)
    torch.testing.assert_close(d, x.new_tensor([1., -1., math.sqrt(10.), math.sqrt(2.), 1.]))
    assert torch.autograd.gradcheck(model.extrusion_distance, (x, p))
    assert torch.autograd.gradgradcheck(model.extrusion_distance, (x, p))


def test_contact_and_mask():
    model = part()
    x = model.initial_theta()
    p = torch.tensor([[2., 0., 5.], [1., 0., 5.]], dtype=DT)
    d = model.extrusion_distance(x, p)
    assert d[0].item() == 0
    torch.testing.assert_close(torch.autograd.grad(d[1], x)[0], x.new_tensor([0., 1.]))
    with pytest.raises(solidgrad.DiffError):
        model.extrusion_distance(x, p[0]).backward()


def test_negative_principal_depth():
    m = solidgrad.Model()
    d = m.param("d", -4.)
    prism = m.extrude([(0, 0), (6, 0), (6, 6), (0, 6)], (0, 0, d))
    model = m.compile(prism)
    x = model.initial_theta(dtype=torch.float32)
    p = torch.tensor([3., 3., -5.], requires_grad=True)
    val = model.extrusion_distance(x, p)
    assert val.dtype == DT and val.item() == 1.
    val.backward()
    assert x.grad.item() == 1. and p.grad.tolist() == [0., 0., -1.]


def test_disconnected_parameters_and_empty_batch():
    m = solidgrad.Model()
    m.param("unused", 7.)
    model = m.compile(m.sketch().rect(0, 0, 5, 6).extrude((0, 0, 3)))
    x = model.initial_theta()
    p = torch.ones(3, 2, 5, dtype=DT).movedim(0, -1)
    d = model.extrusion_distance(x, p)
    assert d.shape == (2, 5) and (d == -1).all()
    assert torch.autograd.grad(d.sum(), x)[0].item() == 0.
    assert model.extrusion_distance(x, p[:, :0]).shape == (2, 0)


def test_reject_shear_even_at_zero():
    m = solidgrad.Model()
    s = m.param("s", 0.)
    sketch = m.sketch().rect(0, 0, 5, 6)
    for part in (sketch.extrude((1, 0, 4)), sketch.extrude((s*s, 0, 4)),
                 sketch.extrude(0.), m.cube(3., 4., 5.)):
        model = m.compile(part)
        with pytest.raises(ValueError):
            model.extrusion_distance(model.initial_theta(), torch.ones(3))


def test_arc_chord_interior():
    m = solidgrad.Model()
    for reverse in (False, True):
        start, end = ((0., -2.), (0., 2.))
        if reverse:
            start, end = end, start
        profile = (m.sketch().move_to(*start).arc_to(*end, center=(0, 0), ccw=not reverse)
                   .arc_to(*start, center=(0, 0), ccw=not reverse))
        model = m.compile(profile.extrude(6.))
        p = torch.tensor([[0, 1, 3], [0, -1, 3], [0, 0, 3], [3, 0, 3]], dtype=DT)
        result = model.extrusion_distance(model.initial_theta(), p)
        torch.testing.assert_close(result, p.new_tensor([-1., -1., -2., 1.]))
