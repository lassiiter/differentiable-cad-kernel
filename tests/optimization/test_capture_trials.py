"""A fit that keeps the triangles of one capture from start to end."""
import math

import pytest
import torch

import solidgrad as sg

START = [2.5, 3.]


def two_bores():
    """A plate with two through holes that run into each other."""
    m = sg.Model()
    r, gap = m.param("radius", START[0]), m.param("spacing", START[1])
    plate = m.cube(20., 12., 5.)
    for x in (10.-gap/2, 10.+gap/2):
        plate = plate - m.cylinder(r, 9.).translate(x, 6., -2.)
    return m.compile(plate.rotate(17., 0., -23.).translate(3., -40., 8.))


def removed(r, gap):
    """Volume of the two holes together."""
    lens = 2*r*r*math.acos(gap/(2*r))-gap/2*math.sqrt(4*r*r-gap*gap)
    return 5.*(2*math.pi*r*r-lens)


def points(capture):
    return torch.frombuffer(bytearray(capture.vertices_f64_bytes()), dtype=torch.float64).reshape(-1, 3)


def test_overlapping_bores_have_exact_rates():
    base = two_bores().capture(START)
    assert base.plate_moments()[0] == pytest.approx(1200.-removed(*START), rel=1e-10)
    h = 1e-5
    for i, row in enumerate(base.plate_moments_jacobian()):
        ends = []
        for step in (h, -h):
            t = list(START)
            t[i] += step
            ends.append(-removed(*t))
        assert row[0] == pytest.approx((ends[0]-ends[1])/(2*h), rel=1e-8)


def test_fit_recovers_both_dimensions_on_one_mesh():
    p = two_bores()
    base = p.capture(START)
    target = base.trial([2.7, 3.3])
    goal = points(target)
    t = torch.tensor(START, dtype=torch.float64)
    solver = sg.TrustRegionAdam(p, lr=.02, mesh_dtype=torch.float64)
    result = solver.optimize(t, lambda v, f, meta: (v-goal).square().mean(), steps=250,
                             tol=1e-10, initial_capture=base)
    torch.testing.assert_close(result.best_theta, t.new_tensor([2.7, 3.3]), atol=1e-4, rtol=0.)
    assert base.same_mesh_layout(result.best_capture)
    assert result.topology_transitions == 0
    # The accepted capture is the part at the accepted dimensions.
    fresh = p.capture(result.best_theta)
    assert result.best_capture.plate_moments() == pytest.approx(fresh.plate_moments(), rel=1e-12)
    assert result.best_capture.export_step_bytes() == fresh.export_step_bytes()


def test_a_step_past_separation_is_shortened():
    p = two_bores()
    start = [2.5, 4.9]
    base = p.capture(start)
    before = base.vertices_f64_bytes()
    with pytest.raises(sg.TopologyChangedError):
        base.trial([2.5, 5.1])
    # Push the points that move most with the spacing.
    speed = torch.frombuffer(bytearray(base.forward_velocities_bytes(1)), dtype=torch.float64).reshape(-1, 3)
    goal = points(base)+speed
    solver = sg.TrustRegionAdam(p, lr=.3, max_loss_ratio=None, mesh_dtype=torch.float64)
    result = solver.optimize(torch.tensor(start, dtype=torch.float64),
                             lambda v, f, meta: (v-goal).square().mean(),
                             steps=3, initial_capture=base)
    assert result.total_backtracks > 0
    assert start[1] < result.theta[1] < 2*result.theta[0]
    assert base.vertices_f64_bytes() == before
    assert base.same_mesh_layout(result.final_capture)


def test_capture_must_match_the_start():
    p = two_bores()
    base = p.capture(START)
    solver = sg.TrustRegionAdam(p)
    with pytest.raises(sg.SolidGradError, match="theta differs"):
        solver.optimize(torch.tensor([2.5, 3.1]), lambda v, f, meta: v.sum(), steps=1, initial_capture=base)
    with pytest.raises(TypeError, match="immutable trials"):
        solver.optimize(torch.tensor(START), lambda v, f, meta: v.sum(), steps=1, initial_capture=object())
    with pytest.raises(ValueError, match="at least one"):
        solver.optimize(torch.tensor(START), lambda v, f, meta: v.sum(), steps=0, initial_capture=base)
