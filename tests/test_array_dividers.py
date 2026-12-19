"""Separate pairs can share a grid index while requiring independent motion."""

import numpy as np
import pytest

import dcad as dc


@pytest.mark.parametrize("axis", [0, 1])
@pytest.mark.parametrize("segments", [24, 48])
def test_independent_dividers_on_one_grid_line(axis, segments):
    model = dc.Model()
    radii = [model.param(f"r{i}", .75) for i in range(3)]
    part = model.bicubic_block(12., 10., 8., [1., -.5, 1.8, -1.2])
    for i in [5, 2, 0, 3, 4, 1]:
        pair, side = divmod(i, 2)
        xy = [0., 0.]
        xy[axis] = (6., 5.)[axis]+.06*(pair-1)+(2*side-1)*.75001
        xy[1-axis] = (10., 12.)[axis]*(pair+.5)/3
        r = radii[pair] if side == 0 else .75
        part = part.difference(model.cylinder(r, 30.).translate(*xy, -5.))
    p = model.compile(part.rotate(27., 0., 0.).rotate(0., 0., -31.))
    base = p.capture([.75]*3, circle_segments=segments)
    stats = base.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    for i in range(3):
        ends = []
        for h in (5e-6, -5e-6):
            x = [.75]*3
            x[i] += h
            fresh = p.capture(x, circle_segments=segments, expected_signature=base.signature)
            assert base.same_mesh_layout(fresh)
            ends.append(np.frombuffer(fresh.vertices_f64_bytes(), np.float64))
            replay = np.frombuffer(base.evaluate_frozen_f64_bytes(x), np.float64)
            np.testing.assert_allclose(replay, ends[-1], rtol=0., atol=1e-7)
        rate = np.frombuffer(base.forward_velocities_bytes(i), np.float64)
        np.testing.assert_allclose(rate, (ends[0]-ends[1])/1e-5, rtol=0., atol=1e-6)
        x[i] = .751
        with pytest.raises(dc.CadBuildError, match="uncertified"):
            base.evaluate_frozen_f64_bytes(x)
