"""A through bore independent of the blend must preserve its material frame."""

import numpy as np
import pytest
import torch

import dcad as dc


def box(scope, r, v, angle):
    m = dc.Model()
    stock = m.cube(12., 10., 8.)
    radius = m.param("r", r)
    rounded = stock.fillet(radius) if scope == "all" else stock.fillet_edges(radius, direction=(0., 0., 1.))
    cutter = m.cylinder(1.5, 10., segments=48).translate(6.2, m.param("v", v), -1.)
    return m.compile(rounded.difference(cutter).rotate(m.param("angle", angle), 0., 0.))


@pytest.mark.parametrize("angle", [0., 23.])
def test_drilled_corners_rotate_with_the_stock(angle):
    p = box("all", 1.25, 5., angle)
    h = p.capture([1.25, 5., angle], circle_segments=48)
    v = np.frombuffer(h.vertices_f64_bytes()).reshape(-1, 3)
    j = np.frombuffer(h.forward_velocities_bytes(2)).reshape(-1, 3)
    np.testing.assert_allclose(j, np.cross([np.pi/180., 0., 0.], v), rtol=0, atol=1e-9)
    stats = h.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0


@pytest.mark.parametrize("n", [24, 48])
def test_moving_bore_keeps_cap_indices(n):
    p = box("vertical", 1.25, 5., 0.)
    h = p.capture([1.25, 5., 0.], circle_segments=n)
    for delta in (-5e-6, 5e-6):
        x = [1.25, 5.+delta, 0.]
        moved = p.capture(x, circle_segments=n)
        assert h.same_mesh_layout(moved)
        np.testing.assert_allclose(np.frombuffer(h.evaluate_frozen_f64_bytes(x)),
                                   np.frombuffer(moved.vertices_f64_bytes()), rtol=0, atol=1e-9)


def test_drilled_round_slope():
    p = box("all", .25, 5., 0.)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, *_ = p.forward_with_normals(t, mesh_dtype=t.dtype, circle_segments=48)
    a, b, c = v[f.long()].unbind(1)
    g, = torch.autograd.grad((a*torch.cross(b, c, dim=1)).sum()/6, t)
    ref = 2*(np.pi-4)*30*.25+(48-14*np.pi)*.25**2
    assert abs(g[0].item()/ref-1) < .01
