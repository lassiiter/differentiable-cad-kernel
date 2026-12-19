"""A rigidly ordered base across edits that previously changed the web diagonals."""

import numpy as np
import pytest

import dcad as dc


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
