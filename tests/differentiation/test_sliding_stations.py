"""Plane equations alone cannot determine motion along a flat sketch span."""

import numpy as np
import pytest
import torch

import solidgrad


def build():
    m = solidgrad.Model()
    a, b, dx, angle = [m.param(name, value) for name, value in zip(
        ("a", "b", "shear", "angle"), (2., 6., .6, 31.))]
    outer = [(0, 0), (a, 0), (b, 0), (9, 0), (9, 7), (0, 7)]
    solid = m.extrude(outer, (dx, -.25, -5.)).rotate(0., 0., angle)
    return m.compile(solid.translate(1., 2., 3.))


def vectors(raw):
    return torch.from_numpy(np.frombuffer(raw, dtype=np.float64).reshape(-1, 3).copy())


@pytest.mark.parametrize("retain", [True, False])
def test_station_velocities_and_cap_shear(retain):
    p = build()
    t = p.initial_theta(dtype=torch.float64)
    handle = p.capture(t, retain_for_grad=retain)
    v = vectors(handle.vertices_f64_bytes())
    axis = torch.stack([t[3].deg2rad().cos(), t[3].deg2rad().sin(), t.new_zeros(())])
    top = v[:, 2] < 0
    local = (v-v.new_tensor([1., 2., 3.]))@axis-top.double()*t[2]
    for i in range(4):
        actual = vectors(handle.forward_velocities_bytes(i, 1e-6))
        if i == 3:
            expected = torch.stack([2.-v[:, 1], v[:, 0]-1., v[:, 2]*0], dim=1)*np.pi/180
        else:
            selected = top if i == 2 else (local-t[i]).abs() < 1e-9
            assert selected.sum() == (6 if i == 2 else 2)
            expected = selected[:, None]*axis
        torch.testing.assert_close(actual, expected, atol=1e-7, rtol=0.)


def test_independent_endpoint_pullbacks():
    p = build()
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, _, meta = p(t, retain_handle=True)
    axis = torch.stack([t[3].deg2rad().cos(), t[3].deg2rad().sin(), t.new_zeros(())]).detach()
    x = (v-v.new_tensor([1., 2., 3.]))@axis
    for i in (0, 1):
        for top in (False, True):
            expected = torch.zeros_like(t)
            expected[i] = 1.
            expected[2] = float(top)
            expected[3] = (.25 if top else 0.)*np.pi/180
            mask = (x-t[i]-top*t[2]).abs() < 1e-9
            assert mask.sum() == 1
            g, = torch.autograd.grad(x[mask].sum(), t, retain_graph=True)
            torch.testing.assert_close(g, expected, atol=1e-9, rtol=0.)
    assert meta.handle.analytical_seeding_stats()["local_probe_steps"] == 0


def test_almost_straight_hole_has_stable_triangles():
    # A cap diagonal between the neighbors of the editable station
    # makes a sliver whose orientation can flip when stored in f32.
    m = solidgrad.Model()
    s = 9.65507801992379
    x = m.param("x", 4*s)
    hole = [(0, 0), (x, 2.525273459114842e-8*s), (10*s, 0), (10*s, 7*s), (0, 7*s)]
    box = [(-2*s, -2*s), (12*s, -2*s), (12*s, 9*s), (-2*s, 9*s)]
    part = m.extrude(box, (.7*s, -.3*s, 8*s), holes=[hole])
    p = m.compile(part.rotate(0., 0., -59.244985591553075))
    base = p.capture([4*s])
    for h in (-1e-5, 1e-5, -5e-6, 5e-6):
        assert base.same_mesh_layout(p.capture([4*s+h]))
