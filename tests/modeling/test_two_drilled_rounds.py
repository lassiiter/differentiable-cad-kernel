"""Independent through-tools on caps of a rounded solid."""

import numpy as np
import pytest

import solidgrad as dc
from tests.occt import assert_same


def drilled(all_edges, r=1.25):
    m = dc.Model()
    stock = m.cube(12., 10., 8.)
    stock = stock.fillet(r) if all_edges else stock.fillet_edges(r, direction=(0., 0., 1.))
    first = m.cylinder(1., 10., segments=48).translate(4., m.param("y", 5.), -1.)
    second = m.cylinder(m.param("b", 1.), 10., segments=48).translate(8., 5., -1.)
    return m.compile(stock.difference(first).difference(second).rotate(m.param("pitch", 23.), 0., 0.))


def test_clear_corner_drill_skips_untrimmed_sphere():
    h = drilled(True, 2.5).capture([5., 1., 23.], circle_segments=48)
    assert h.analytical_seeding_stats()["full_fallback_params"] == 0


def test_both_drills_preserve_sphere_spin():
    h = drilled(True).capture([5., 1., 23.], circle_segments=48)
    v = np.frombuffer(h.vertices_f64_bytes()).reshape(-1, 3)
    j = np.frombuffer(h.forward_velocities_bytes(2)).reshape(-1, 3)
    np.testing.assert_allclose(j, np.cross([np.pi/180., 0., 0.], v), atol=1e-9, rtol=0)


@pytest.mark.parametrize("all_edges", [False, True])
@pytest.mark.parametrize("n", [24, 48])
def test_two_tool_layout(all_edges, n):
    p = drilled(all_edges)
    x = [5., 1., 23.]
    h = p.capture(x, circle_segments=n)
    for i in range(3):
        for step in (-5e-6, 5e-6):
            y = x.copy()
            y[i] += step
            fresh = p.capture(y, circle_segments=n)
            assert h.same_mesh_layout(fresh)
            np.testing.assert_allclose(np.frombuffer(h.evaluate_frozen_f64_bytes(y)),
                                       np.frombuffer(fresh.vertices_f64_bytes()), atol=1e-9, rtol=0)


@pytest.mark.parametrize("overlap", [0., 1e-5, 1e-4, 1e-3, .1])
def test_drill_reaching_a_round(overlap, tmp_path):
    # The drill's rim runs into the round next to the flat top.
    m = dc.Model()
    stock = m.cube(12., 10., 8.).fillet(2.5)
    tool = m.cylinder(m.param("b", 1.), 10., segments=48).translate(3.5-overlap, 5., -1.)
    p = m.compile(stock.difference(tool))
    if overlap == 0.:
        # The drill touches the round and stays in the flat part.
        m = dc.Model()
        whole = m.compile(m.cube(12., 10., 8.).fillet(2.5)).capture([]).plate_moments()[0]
        got = p.capture([1.], circle_segments=48).plate_moments()[0]
        assert got == pytest.approx(whole-8.*np.pi, rel=1e-10)
        return

    def reference(cq):
        w = cq.Workplane().box(12., 10., 8., centered=False).edges().fillet(2.5)
        return w.cut(cq.Workplane().circle(1.).extrude(10.).translate((3.5-overlap, 5., -1.)))

    assert_same(p, [1.], reference, tmp_path/"overlap.step")
