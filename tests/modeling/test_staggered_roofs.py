"""The middle window shares roof cells with both neighboring bores."""

import itertools

import numpy as np
import pytest

import solidgrad as dc


def vectors(data):
    return np.frombuffer(data, dtype=np.float64).reshape(-1, 3)


@pytest.mark.parametrize("order", list(itertools.permutations(range(3))))
@pytest.mark.parametrize("segments", [24, 48])
def test_shared_window_keeps_divider_motion(order, segments):
    m = dc.Model()
    theta = [6.01, 4.05, 1.5]
    moving = [m.param(k, v) for k, v in zip(("x", "y", "r"), theta)]
    holes = [(3., 3., 1.5), (9., 7., 1.5), moving]
    stock = m.bicubic_block(12., 10., 8., [2.]*4)
    for i in order:
        a, b, r = holes[i]
        stock = stock.difference(m.cylinder(r, 30.).translate(a, b, -5.))
    p = m.compile(stock.rotate(25., 0., 0.).rotate(0., 0., -31.))
    base = p.capture(theta, circle_segments=segments)
    stats = base.analytical_seeding_stats()
    assert stats["full_fallback_params"] == stats["local_probe_steps"] == 0
    for k in (0, 1, 2):
        ends = []
        for h in (5e-6, -5e-6):
            trial = theta.copy()
            trial[k] += h
            fresh = p.capture(trial, circle_segments=segments)
            assert base.same_mesh_layout(fresh)
            ends.append(vectors(fresh.vertices_f64_bytes()))
            replay = vectors(base.evaluate_frozen_f64_bytes(trial))
            np.testing.assert_allclose(replay, ends[-1], atol=1e-7, rtol=0.)
        velocity = vectors(base.forward_velocities_bytes(k))
        np.testing.assert_allclose(velocity, (ends[0]-ends[1])/1e-5, atol=1e-6, rtol=0.)

    for evaluate in (base.evaluate_frozen_f64_bytes, base.evaluate_frozen_normals_f64_bytes):
        with pytest.raises(dc.CadBuildError, match="uncertified"):
            evaluate([6.01, 4.05, 2.0])  # Overlaps the first bore.
        with pytest.raises(dc.DiffError, match="correspondence"):
            evaluate([6.01, 4.05, 1.48])


@pytest.mark.parametrize("segments", [24, 48])
@pytest.mark.parametrize("mirror", [False, True])
def test_shared_window_vertical_divider_supports(segments, mirror):
    m = dc.Model()
    y = 10.-5.01 if mirror else 5.01
    center = m.param("center", y)
    part = m.bicubic_block(12., 10., 8., [2.]*4)
    for a, b in [(3., 8. if mirror else 2.), (7., 2. if mirror else 8.), (4.05, center)]:
        part = part.difference(m.cylinder(1.5, 30.).translate(a, b, -5.))
    p = m.compile(part)
    base = p.capture([y], circle_segments=segments)
    samples = []
    for h in (5e-6, -5e-6):
        fresh = p.capture([y+h], circle_segments=segments)
        assert base.same_mesh_layout(fresh)
        samples.append(vectors(fresh.vertices_f64_bytes()))
        replay = vectors(base.evaluate_frozen_f64_bytes([y+h]))
        np.testing.assert_allclose(replay, samples[-1], atol=1e-7, rtol=0.)
    np.testing.assert_allclose(vectors(base.forward_velocities_bytes(0)),
                               (samples[0]-samples[1])/1e-5, atol=1e-6, rtol=0.)


def test_staggered_grid_diagonal_preserves_rim_order():
    # Increasing the offset or the radius swaps the shorter diagonal
    # adjacent to the moving row without changing either boundary.
    m = dc.Model()
    x = 4.071739018393943
    offset, radius = m.param("x", x), m.param("r", 1.5)
    part = m.bicubic_block(12., 10., 8., [2.]*4)
    for a, b, r in [(3., 3., 1.5), (9., 7., 1.5), (offset, 6.0135297742170275, radius)]:
        part = part.difference(m.cylinder(r, 30.).translate(a, b, -5.))
    p = m.compile(part)
    base = p.capture([x, 1.5], circle_segments=24)
    for edit in ([x+5e-6, 1.5], [x, 1.5+5e-6]):
        fresh = p.capture(edit, circle_segments=24)
        assert base.same_mesh_layout(fresh)
        np.testing.assert_allclose(vectors(base.evaluate_frozen_f64_bytes(edit)),
                                   vectors(fresh.vertices_f64_bytes()), atol=1e-7, rtol=0.)
