"""A box fillet follows its stock frame, including motion within a round corner."""

import numpy as np
import pytest
import torch

import solidgrad as dc


@pytest.mark.parametrize("method", ["fillet", "fillet_edges"])
@pytest.mark.parametrize("angle", [0., 23.])
def test_box_fillet_pose(method, angle):
    m = dc.Model()
    a = m.param("angle", angle)
    stock = m.cube(m.param("x", 12.), 10., 8.).rotate(a, 0., 0.)
    p = m.compile(getattr(stock, method)(m.param("r", 1.25)))
    t = p.initial_theta(dtype=torch.float64)
    h = p.capture(t, circle_segments=24)
    u = t.clone()
    u[0] += 5e-6
    fresh = p.capture(u, circle_segments=24)
    assert h.same_mesh_layout(fresh)
    np.testing.assert_allclose(np.frombuffer(h.evaluate_frozen_f64_bytes(u.tolist())),
                               np.frombuffer(fresh.vertices_f64_bytes()), rtol=0, atol=1e-10)
    v = np.frombuffer(h.vertices_f64_bytes()).reshape(-1, 3)
    expected = np.cross([np.pi/180., 0., 0.], v)
    velocity = np.frombuffer(h.forward_velocities_bytes(0)).reshape(-1, 3)
    np.testing.assert_allclose(velocity, expected, atol=1e-9, rtol=0)
    stats = h.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0


def test_box_fillet_small_radius_slope():
    m = dc.Model()
    r = m.param("r", .25)
    p = m.compile(m.cube(12., 10., 8.).fillet(r))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, *_ = p.forward_with_normals(t, mesh_dtype=t.dtype, circle_segments=48)
    a, b, c = v[f.long()].unbind(1)
    g, = torch.autograd.grad((a*torch.cross(b, c, dim=1)).sum()/6, t)
    # dV/dr for an inset core expanded by a ball of radius r.
    expected = 2*(np.pi-4)*30*.25 + (48-14*np.pi)*.25**2
    assert abs(g.item()/expected-1) < .01


@pytest.mark.parametrize("history", ["after", "scaled"])
@pytest.mark.parametrize("rows", [1, 2, 3])
def test_box_corner_motion_at_other_heights(history, rows):
    m = dc.Model()
    a = m.param("yaw", 21.)
    stock = m.cube(12., 10., 8.)
    if history == "scaled":
        # General scaling is outside the closed-form box rule. The builder
        # is differentiated directly, so no probe is needed.
        part = stock.scale(1.25, 1., 1.).rotate(0., 0., a).fillet(1.)
    else:
        part = stock.fillet(1.).rotate(0., 0., a)
    p = m.compile(part)
    t = p.initial_theta(dtype=torch.float64)
    h = p.capture(t, height_segments=rows)
    stats = h.analytical_seeding_stats()
    assert stats["local_probe_steps"] == 0
    v = np.frombuffer(h.vertices_f64_bytes()).reshape(-1, 3)
    velocity = np.frombuffer(h.forward_velocities_bytes(0)).reshape(-1, 3)
    np.testing.assert_allclose(velocity, np.cross([0., 0., np.pi/180.], v), rtol=0, atol=1e-7)
    u = t + 5e-6
    fresh = p.capture(u, height_segments=rows)
    assert h.same_mesh_layout(fresh)
    np.testing.assert_allclose(np.frombuffer(h.evaluate_frozen_f64_bytes(u.tolist())),
                               np.frombuffer(fresh.vertices_f64_bytes()), rtol=0, atol=1e-10)
