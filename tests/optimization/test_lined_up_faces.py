"""Rates, descent and warnings where faces of a part line up."""

import math

import pytest
import torch

import solidgrad as sg


def tensor(*x):
    return torch.tensor(x, dtype=torch.float64)


def level_tops():
    """A 4 x 4 post standing in a 10 x 10 base."""
    m = sg.Model()
    base, post = m.param("base", 5.), m.param("post", 5.)
    return m.compile(m.cube(10., 10., base) | m.cube(4., 4., post).translate(3., 3., 0.))


def pocket():
    m = sg.Model()
    x, r = m.param("x", 20.), m.param("radius", 3.)
    depth, width = m.param("depth", 4.), m.param("width", 40.)
    return m.compile(m.cube(width, 30., 8.) - m.cylinder(r, 10.).translate(x, 15., 8. - depth))


def test_integrals_match_the_older_functions_and_their_gradient():
    p = pocket()
    t = p.initial_theta(dtype=torch.float64).requires_grad_()
    q = p.integrals(t)
    torch.testing.assert_close(q[[0, 2, 3, 4]], p.plate_moments(t))
    torch.testing.assert_close(q[5:], p.plate_inertia(t))
    wall = 2. * math.pi * 3. * 4.
    assert q[1].item() == pytest.approx(2. * (1200. + 320. + 240.) + wall)
    assert torch.autograd.gradcheck(p.integrals, t, eps=1e-5, atol=1e-3, rtol=1e-6)


def test_rates_to_either_side():
    p = level_tops()
    t = p.initial_theta(dtype=torch.float64)
    assert p.slope(t, [1., 0.])[:2] == pytest.approx([100., 40.])
    assert p.slope(t, [-1., 0.])[:2] == pytest.approx([-84., -24.])
    assert p.slope(t, [0., 1.])[:2] == pytest.approx([16., 16.])
    # Down into the base, the post is gone.
    assert p.slope(t, tensor(0., -1.))[:2] == pytest.approx([0., 0.])
    assert p.slope(t, [1., 1.])[:2] == pytest.approx([100., 40.])
    down, up = p.capture(t).integral_sides()[0]
    assert (down[0], up[0]) == (pytest.approx(84.), pytest.approx(100.))
    with pytest.raises(sg.DiffError, match="base .*z-high and .*z-high"):
        p.integrals(t.requires_grad_())[0].backward()


def test_only_the_rates_in_use_must_exist():
    """A hole that touches a side along a line: volume has a rate, area none."""
    m = sg.Model()
    x = m.param("x", 2.)
    p = m.compile(m.cube(10., 10., 5.) - m.cylinder(2., 9.).translate(x, 5., -1.))
    t = p.initial_theta(dtype=torch.float64).requires_grad_()
    g, = torch.autograd.grad(p.integrals(t)[0], t)
    assert g.item() == pytest.approx(0., abs=1e-9)
    with pytest.raises(sg.DiffError):
        torch.autograd.grad(p.integrals(t)[1], t)


def test_shape_changes_name_the_dimension_and_the_faces():
    p = pocket()
    found = p.shape_changes(p.initial_theta(dtype=torch.float64))
    at = {(c.name, c.by > 0.): c for c in found}
    places = {("x", False): 3., ("x", True): 37., ("radius", True): 15.,
              ("depth", False): 0., ("depth", True): 8., ("width", False): 23.}
    for key, place in places.items():
        assert at[key].at == pytest.approx(place, abs=1e-6), key
    assert ("width", True) not in at
    assert at["x", True].between == ("n0.cube/x-high", "n1.cylinder/side")
    # The shape does change there, and not before.
    t = p.initial_theta(dtype=torch.float64)
    same = p.capture(t).signature.as_tuple()
    for (name, up), place in places.items():
        k = p.param_names.index(name)
        for past in (-.01, .01):
            q = t.clone()
            q[k] = place + (past if up else -past)
            try:
                kept = p.capture(q).signature.as_tuple() == same
            except sg.CadBuildError:
                kept = False
            assert kept == (past < 0.), (name, up, past)


def test_a_curved_gap_is_located():
    """The hole reaches the corner between two sides, not at a constant rate."""
    m = sg.Model()
    a = m.param("turn", 0.)
    p = m.compile(m.cube(10., 10., 4.) - m.cube(4., 4., 9.).translate(-2., -2., -1.)
                  .rotate(0., 0., a).translate(5., 2.5, 0.))
    up = [c for c in p.shape_changes([0.]) if c.by > 0.]
    # A corner of the square is at 2 sqrt(2) from its middle, 2.5 from the side.
    want = 45. - math.degrees(math.acos(2.5 / (2. * math.sqrt(2.))))
    assert up[0].at == pytest.approx(want, abs=1e-5)


def test_lined_up_faces_change_at_once():
    p = level_tops()
    found = p.shape_changes(p.initial_theta(dtype=torch.float64))
    assert [(c.name, c.by) for c in found] == [("base", 0.), ("post", 0.)]


def test_steepest_descent_follows_lined_up_faces():
    """Across this valley the loss rises to both sides. Along it, it falls."""
    p = level_tops()
    t = tensor(5., 5.)

    def loss(q, t):
        # Area less that of a plain block of this volume: what steps add.
        return q[1] - 200. - .4 * q[0] + .1 * q[0]

    for alone in ([1., 0.], [-1., 0.], [0., 1.], [0., -1.]):
        q = p.slope(t, alone)
        assert q[1] - .3 * q[0] >= -1e-9 or alone[0] < 0.
    way, slope = sg.steepest_descent(p.capture(t), t, loss)
    assert way is not None and slope < 0.
    q = p.slope(t, way)
    assert slope == pytest.approx(q[1] - .3 * q[0])


@pytest.mark.parametrize("start", [(5., 5.), (6., 3.), (3., 6.)])
def test_descent_goes_through_a_change_of_shape(start):
    p = level_tops()
    r = sg.descend(p, tensor(*start), lambda q, t: (q[0] / 100. - 4.)**2 + .1 * (t[1] - 4.5)**2)
    assert r.loss < 1e-12
    # The post stands out by 4.5 - base.
    assert r.theta.tolist() == pytest.approx([(400. - 72.) / 84., 4.5], abs=1e-5)
    assert all(b.loss < a.loss for a, b in zip(r.history, r.history[1:]))


def test_descent_ends_on_lined_up_faces():
    p = level_tops()
    r = sg.descend(p, tensor(6., 3.), lambda q, t:
                   q[1] / 100. + 10. * (q[0] / 100. - 5.)**2 + .02 * (t[1] - 7.)**2)
    # Lined up at h: 2 + 0.4 h + 10 (h - 5)^2 + 0.02 (h - 7)^2.
    h = 5. - .32 / 20.04
    assert r.theta.tolist() == pytest.approx([h, h], abs=1e-6)
    assert r.theta[0] == pytest.approx(float(r.theta[1]), abs=1e-10)


def test_mesh_optimizer_starts_from_lined_up_faces():
    p = level_tops()
    t = p.initial_theta(dtype=torch.float64)

    def loss(v, f, meta):
        a, b, c = v[f.long()].unbind(1)
        volume = (a * torch.linalg.cross(b, c)).sum() / 6.
        return (volume / 100. - 5.32)**2

    with pytest.raises(sg.DiffError):
        sg.TrustRegionAdam(p, lr=.05, leave_corners=False).optimize(t, loss, steps=2)
    r = sg.TrustRegionAdam(p, lr=.05).optimize(t, loss, steps=150)
    assert r.best_loss < 1e-6
