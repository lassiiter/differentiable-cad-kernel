"""Separate pairs can share a grid index while requiring independent motion."""

import numpy as np
import pytest

import solidgrad as dc
from tests.shapes import check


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
    check(p, [.75]*3, segments=segments)


@pytest.mark.parametrize("segments", [24, 48])
@pytest.mark.parametrize("tools", [
    [(5.198023525764038, 8.333333333333334, 0.76469263125642),
     (5.1287658526692, 1.6666666666666667, 0.7083414319821306),
     (6.89528442258176, 5.0, 0.7674123533255085),
     (6.847762421176171, 8.333333333333334, 0.6850462641557125)],
    [(5.251462288692048, 5.0, 0.7758681846103779),
     (5.299058361706831, 8.333333333333334, 0.692769040298283),
     (6.758826222452775, 1.6666666666666667, 0.7500904896939187),
     (6.68446916960953, 8.333333333333334, 0.6926217676044165)],
])
def test_near_tangent_base_diagonal(tools, segments):
    # Single moving center. The long base diagonal nearly grazes
    # a rim in the first stock and runs to a corner in the second.
    model = dc.Model()
    part = model.bicubic_block(12., 10., 8., [1., -.5, 1.8, -1.2])
    for i, (x, y, radius) in enumerate(tools):
        if i == 0:
            x = model.param("x", x)
        part = part.difference(model.cylinder(radius, 30.).translate(x, y, -5.))
    p = model.compile(part)
    x = tools[0][0]
    check(p, [x], segments=segments)


@pytest.mark.parametrize("tools, pose, tool, delta", [
    ([(2.0, 3.966271617180439, 0.7529918997986107),
      (6.0, 6.043866874396108, 0.7907100010834264),
      (10.0, 4.04485474583511, 0.7801042915723556),
      (2.0, 6.018126189343916, 0.7988626723648669),
      (6.0, 4.005376656799817, 0.7477802165128643),
      (10.0, 6.039008849950802, 0.7140498125433365)],
     (26.152314073467707, -26.635450559495773), 0, -5e-06),
    ([(6.0, 5.821125069305771, 0.7438361094995888),
      (2.0, 4.092218986346119, 0.7397880286627883),
      (10.0, 5.884261041411565, 0.723310745549105),
      (10.0, 4.268459253581623, 0.692491042280837),
      (6.0, 4.209482494210757, 0.6678064655954257),
      (2.0, 5.773224535921126, 0.7412175209122183)],
     (-4.855122633480562, -44.56305859400687), 0, 5e-06),
])
def test_grazing_rim_edit_preserves_rounded_winding_and_order(tools, pose, tool, delta):
    model = dc.Model()
    part = model.bicubic_block(12., 10., 8., [1., -.5, 1.8, -1.2])
    for i, (x, y, radius) in enumerate(tools):
        r = model.param("r", radius) if i == tool else radius
        part = part.difference(model.cylinder(r, 30.).translate(x, y, -5.))
    p = model.compile(part.rotate(pose[0], 0., 0.).rotate(0., 0., pose[1]))
    radius = tools[tool][2]
    check(p, [radius])
    trial = p.capture([radius+delta])
    vertices = np.frombuffer(trial.vertices_f64_bytes(), np.float64).reshape(-1, 3)
    faces = np.frombuffer(trial.triangles_u32_bytes(), np.uint32).reshape(-1, 3)

    def areas(v):
        a, b, c = v[faces].transpose(1, 0, 2)
        return np.cross(b-a, c-a)

    assert (np.einsum("ij,ij->i", areas(vertices), areas(vertices.astype(np.float32).astype(float))) > 0).all()
