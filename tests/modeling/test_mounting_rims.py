"""An old finish must still affect selection, clearance and frozen replay."""
import math

import solidgrad as dc
import pytest
import torch


def test_first_pick_changes_with_unchanged_last_two_finishes():
    m = dc.Model()
    x = m.param("pick", 5.)
    part = m.cube(16., 16., 10.)
    for a, b in ((4., 4.), (12., 4.), (4., 12.), (12., 12.)):
        part = part - m.cylinder(1., 12.).translate(a, b, -1.)
    part = part.chamfer_edges(.25, near=(x, 4., 10.))
    part = part.fillet_edges(.3, near=(5., 12., 0.))
    part = part.chamfer_edges(.35, near=(13., 12., 10.))
    p = m.compile(part)
    left = p.capture([5.])
    right = p.capture([11.])
    assert left.signature != right.signature
    with pytest.raises(dc.SolidGradError):
        left.evaluate_frozen_f64_bytes([11.])
    with pytest.raises(dc.CadBuildError, match="equally near"):
        p.capture([8.])


@pytest.mark.parametrize("method", ["chamfer_edges", "fillet_edges"])
def test_third_rim_respects_first_finish(method, tmp_path):
    m = dc.Model()
    x = m.param("last", 10.)
    size = m.param("first", .5)
    part = m.cube(20., 15., 10.)
    for a, b in ((5., 5.), (15., 10.), (x, 5.)):
        part = part - m.cylinder(1.5, 12.).translate(a, b, -1.)
    part = getattr(part, method)(size, near=(6.5, 5., 10.))
    part = part.fillet_edges(.3, near=(16.5, 10., 0.))
    part = part.chamfer_edges(.25, near=(x+1.5, 5., 10.))
    p = m.compile(part)
    t = p.initial_theta()
    h = p.capture(t)
    stats = h.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    volume = p.plate_moments(t, pre_captured=h)[0]
    grad, = torch.autograd.grad(volume, t)
    u, w = (.5, 1./3.) if method == "chamfer_edges" else (1.-math.pi/4., 5./3.-math.pi/2.)
    assert grad.tolist() == pytest.approx([0., -math.pi*(3.*u+.75*w)], abs=1e-9)
    # What a plate for each of the holes has in common.
    m = dc.Model()
    x = m.param("last", 10.)
    single = [m.cube(20., 15., 10.) - m.cylinder(1.5, 12.).translate(a, b, -1.)
              for a, b in ((5., 5.), (15., 10.), (x, 5.))]
    single[0] = getattr(single[0], method)(.5, near=(6.5, 5., 10.))
    single[1] = single[1].fillet_edges(.3, near=(16.5, 10., 0.))
    single[2] = single[2].chamfer_edges(.25, near=(x+1.5, 5., 10.))
    shared = m.compile(single[0] & single[1] & single[2])
    for gap in (-.1, 0., 5e-9):
        dims = [8.75+gap, .5]
        if gap < 0. and method == "fillet_edges":
            with pytest.raises(dc.CadBuildError):
                p.capture(dims)
            with pytest.raises(dc.CadBuildError):
                p.export_step(dims, tmp_path/"invalid.step")
            assert not (tmp_path/"invalid.step").exists()
            continue
        got, want = p.capture(dims).plate_moments()[0], shared.capture(dims[:1]).plate_moments()[0]
        assert got == pytest.approx(want, rel=1e-12)
    assert p.capture([8.75001, .5]).num_vertices > 0


def test_opposite_cap_setbacks_check_the_oldest_transition():
    # The two chamfers overlap when seen from above. They lie on opposite
    # sides and meet inside the plate once their depths add up to it.
    m = dc.Model()
    size = m.param("last", 3.9)
    part = m.cube(42., 24., 10.)
    for x in (10., 35., 22.8):
        part = part - m.cylinder(1.5, 12.).translate(x, 12., -1.)
    part = part.chamfer_edges(6., near=(11.5, 12., 0.))
    part = part.fillet_edges(.25, near=(36.5, 12., 10.))
    part = part.chamfer_edges(size, near=(24.3, 12., 10.))
    p = m.compile(part)
    fillet = math.pi*(2.*1.5*.25**2*(1.-math.pi/4.)+.25**3*(5./3.-math.pi/2.))
    for c in (3.9, 4.1):
        cones = sum(math.pi*(1.5*d*d+d**3/3.) for d in (6., c))
        volume = 42.*24.*10.-3.*math.pi*1.5**2*10.-cones-fillet
        assert p.capture([c]).plate_moments()[0] == pytest.approx(volume, rel=1e-9)
