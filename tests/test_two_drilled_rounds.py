"""Independent through-tools on caps of a rounded solid."""

import numpy as np
import pytest

import dcad as dc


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


@pytest.mark.parametrize("overlap", [0., 1e-5, 1e-4, 1e-3])
def test_drill_reaching_side_blend_is_not_a_clear_cut(overlap, tmp_path):
    # The old octant-only filter allowed two tiny overlaps to export
    # incorrect trims. A successful import alone cannot prove clearance.
    m = dc.Model()
    stock = m.cube(12., 10., 8.).fillet(2.5)
    tool = m.cylinder(m.param("b", 1.), 10., segments=48).translate(3.5-overlap, 5., -1.)
    p = m.compile(stock.difference(tool))
    with pytest.raises(dc.CadBuildError, match="uncertified|degraded"):
        p.capture([1.], circle_segments=48)
    with pytest.raises(dc.CadBuildError, match="uncertified|degraded"):
        p.export_step([1.], tmp_path/"overlap.step")


def wide_stock(gap, width=16., r=2.5, b=1., union=False):
    # Bore beside a cylindrical side blend: gap > 0 clears the blend's
    # cap boundary, gap < 0 penetrates it. At width 16 the drill is far
    # from the corner spheres, so no sphere clearance proof can guard
    # the cylinder x cylinder trim.
    m = dc.Model()
    stock = m.cube(12., width, 8.).fillet(r)
    tool = m.cylinder(m.param("b", b), 10., segments=48).translate(r+b+gap, width/2, -1.)
    return m.compile(stock.union(tool) if union else stock.difference(tool))


@pytest.mark.parametrize("overlap", [0., 1e-5, 1e-4, 1e-3])
def test_wide_stock_drill_reaching_side_blend_refused(overlap, tmp_path):
    # The 0.0001 and 0.001 mm penetrations used to export a watertight
    # solid whose bore-to-blend trim was a straight chord at the cap
    # boundary, missing the bore surface by the penetration depth.
    p = wide_stock(-overlap)
    with pytest.raises(dc.CadBuildError, match="uncertified|degraded"):
        p.capture([1.], circle_segments=48)
    with pytest.raises(dc.CadBuildError, match="uncertified|degraded"):
        p.export_step([1.], tmp_path/"overlap.step")


@pytest.mark.parametrize("gap", [1e-5, 1e-3])
def test_wide_stock_clear_drill_preserved(gap, tmp_path):
    p = wide_stock(gap)
    assert p.capture([1.], circle_segments=48).num_vertices > 0
    assert p.export_step([1.], tmp_path/"clear.step")


@pytest.mark.parametrize("gap,refused", [(1e-5, False), (-5e-4, True)])
def test_side_blend_gate_tracks_geometry_not_fixture(gap, refused, tmp_path):
    p = wide_stock(gap, width=14., r=2., b=0.8)
    if refused:
        with pytest.raises(dc.CadBuildError, match="uncertified|degraded"):
            p.capture([0.8], circle_segments=48)
    else:
        assert p.capture([0.8], circle_segments=48).num_vertices > 0


def test_union_reaching_side_blend_refused():
    p = wide_stock(-1e-3, union=True)
    with pytest.raises(dc.CadBuildError, match="uncertified|degraded"):
        p.capture([1.], circle_segments=48)


@pytest.mark.parametrize("gap,refused", [(1e-3, False), (-1e-3, True)])
def test_counterbore_tool_reaching_side_blend(gap, refused):
    # The tool is not a simple cylinder (bore plus counterbore head), so
    # provenance-based generator tests do not apply; the partial-loop
    # certification against both trims still refuses the penetration
    # and preserves the clear cut.
    m = dc.Model()
    stock = m.cube(12., 16., 8.).fillet(2.5)
    bore = m.cylinder(m.param("b", 1.), 14., segments=48).translate(3.5+gap, 8., -1.)
    head = m.cylinder(2., 2., segments=48).translate(3.5+gap, 8., 12.)
    p = m.compile(stock.difference(bore.union(head)))
    if refused:
        with pytest.raises(dc.CadBuildError, match="uncertified|degraded"):
            p.capture([1.], circle_segments=48)
    else:
        assert p.capture([1.], circle_segments=48).num_vertices > 0
