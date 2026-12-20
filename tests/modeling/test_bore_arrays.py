"""Separate circular windows on a graph roof must retain all earlier cuts."""

import numpy as np
import pytest

import solidgrad as dc


def build(cols, rows, *, reverse=False, first_overlap=False):
    m = dc.Model()
    r = m.param("r", .75)
    part = m.bicubic_block(12., 10., 8., [1., -.5, 1.8, -1.2])
    holes = [(12.*(i+.5)/cols, 10.*(j+.5)/rows) for j in range(rows) for i in range(cols)]
    if reverse:
        holes.reverse()
    if first_overlap:
        holes[-1] = (holes[0][0]+1.4, holes[0][1])
    for i, (x, y) in enumerate(holes):
        part = part.difference(m.cylinder(.75 if i else r, 30.).translate(x, y, -5.))
    return m.compile(part.rotate(27., 0., 0.).rotate(0., 0., -31.))


@pytest.mark.parametrize("cols,rows", [(2, 2), (3, 2), (3, 3), (4, 3)])
@pytest.mark.parametrize("reverse", [False, True])
def test_earliest_cut_motion_survives_later_holes(cols, rows, reverse):
    p = build(cols, rows, reverse=reverse)
    base = p.capture([.75], circle_segments=24)
    stats = base.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    ends = []
    for h in (5e-6, -5e-6):
        x = [.75+h]
        fresh = p.capture(x, circle_segments=24, expected_signature=base.signature)
        assert base.same_mesh_layout(fresh)
        ends.append(np.frombuffer(fresh.vertices_f64_bytes(), np.float64))
        replay = np.frombuffer(base.evaluate_frozen_f64_bytes(x), np.float64)
        np.testing.assert_allclose(replay, ends[-1], atol=1e-7, rtol=0.)
    dv = np.frombuffer(base.forward_velocities_bytes(0), np.float64)
    np.testing.assert_allclose(dv, (ends[0]-ends[1])/1e-5, atol=1e-6, rtol=0.)


def test_last_cut_cannot_intersect_first():
    with pytest.raises(dc.CadBuildError, match="uncertified"):
        build(4, 3, first_overlap=True).capture([.75])


def test_array_pose_carries_every_periodic_seam():
    m = dc.Model()
    angle = m.param("rz", 0.)
    part = m.bicubic_block(12., 10., 8., [2.]*4)
    for x, y in [(3., 2.5), (9., 2.5), (3., 7.5), (9., 7.5)]:
        part = part.difference(m.cylinder(.75, 30.).translate(x, y, -5.))
    handle = m.compile(part.rotate(0., 0., angle)).capture([0.])
    points = np.frombuffer(handle.vertices_f64_bytes(), np.float64).reshape(-1, 3)
    rate = np.frombuffer(handle.forward_velocities_bytes(0), np.float64).reshape(-1, 3)
    expected = np.cross([0., 0., np.pi/180], points)
    np.testing.assert_allclose(rate, expected, atol=1e-9, rtol=0.)
