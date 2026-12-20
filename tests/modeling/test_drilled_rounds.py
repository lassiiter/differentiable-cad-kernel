"""A through bore independent of the blend must preserve its material frame."""

import numpy as np
import pytest
import torch

import solidgrad as dc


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


def test_drilled_edge_midpoints_follow_dimension_edits():
    # Mirror the five-parameter Rust optimization fixture with automatic seeds.
    m = dc.Model()
    x = [8., 14., 6., 1.2, 1.6]
    sx, sy, sz, r, b = [m.param(f"x{i}", v) for i, v in enumerate(x)]
    stock = m.cube(sx, sy, sz).fillet(r)
    tool = m.cylinder(b, sz+2., segments=24).translate(sx*.5, sy*.5, -1.)
    p = m.compile(stock.difference(tool))
    h = p.capture(x, circle_segments=16)
    stats = h.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    for i in range(3):
        ends = []
        for step in (1e-6, -1e-6):
            y = x.copy()
            y[i] += step
            fresh = p.capture(y, circle_segments=16)
            assert h.same_mesh_layout(fresh)
            ends.append(np.frombuffer(fresh.vertices_f64_bytes()))
        np.testing.assert_allclose(np.frombuffer(h.forward_velocities_bytes(i)),
                                   (ends[0]-ends[1])/2e-6, atol=1e-7, rtol=0)
