"""A rigidly ordered base across edits that previously changed the web diagonals."""

import numpy as np
import pytest

import solidgrad as dc


@pytest.mark.parametrize("segments", [24, 48])
def test_three_bore_base_edits(segments):
    m = dc.Model()
    x = [3., 6.015914399300346, 1.5]
    third = [m.param(k, v) for k, v in zip(("x", "y", "r"), x)]
    part = m.bicubic_block(12., 10., 8., [2.]*4)
    for a, b, r in [(3., 3.006825927733687, 1.5), (9., 7., 1.5), third]:
        part = part.difference(m.cylinder(r, 30.).translate(a, b, -5.))
    p = m.compile(part)
    base = p.capture(x, circle_segments=segments)
    for i, h in [(0, 5e-6), (1, 5e-6), (1, 1e-6), (2, -5e-6), (2, -1e-6)]:
        trial = x.copy()
        trial[i] += h
        edited = p.capture(trial, circle_segments=segments, expected_signature=base.signature)
        assert base.same_mesh_layout(edited)
        frozen = np.frombuffer(base.evaluate_frozen_f64_bytes(trial), np.float64)
        fresh = np.frombuffer(edited.vertices_f64_bytes(), np.float64)
        np.testing.assert_allclose(frozen, fresh, rtol=0., atol=1e-7)


def test_between_adjacent_facing_stations():
    # At this separation the line of centers bisects two successive
    # angular samples. A nearest-station anchor changes across the tie.
    m = dc.Model()
    x = 3.022238593171955
    k = m.param("x", x)
    part = m.bicubic_block(12., 10., 8., [2.]*4)
    for a, b in [(3., 3.), (9., 7.), (k, 6.01)]:
        part = part.difference(m.cylinder(1.5, 30.).translate(a, b, -5.))
    p = m.compile(part)
    left, right = [p.capture([x+h], circle_segments=24) for h in (-1e-6, 1e-6)]
    assert left.same_mesh_layout(right)
