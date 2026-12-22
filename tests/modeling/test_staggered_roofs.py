"""The middle window shares roof cells with both neighboring bores."""

import itertools

import pytest

import solidgrad as dc
from tests.shapes import check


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
    check(p, theta, segments=segments)
    base = p.capture(theta, circle_segments=segments)
    for evaluate in (base.evaluate_frozen_f64_bytes, base.evaluate_frozen_normals_f64_bytes):
        with pytest.raises(dc.TopologyChangedError):
            evaluate([6.01, 4.05, 2.0])  # Overlaps the first bore.


@pytest.mark.parametrize("segments", [24, 48])
@pytest.mark.parametrize("mirror", [False, True])
def test_shared_window_vertical_divider_supports(segments, mirror):
    m = dc.Model()
    y = 10.-5.01 if mirror else 5.01
    center = m.param("center", y)
    part = m.bicubic_block(12., 10., 8., [2.]*4)
    for a, b in [(3., 8. if mirror else 2.), (7., 2. if mirror else 8.), (4.05, center)]:
        part = part.difference(m.cylinder(1.5, 30.).translate(a, b, -5.))
    check(m.compile(part), [y], segments=segments)


def test_staggered_grid_diagonal_preserves_rim_order():
    m = dc.Model()
    x = 4.071739018393943
    offset, radius = m.param("x", x), m.param("r", 1.5)
    part = m.bicubic_block(12., 10., 8., [2.]*4)
    for a, b, r in [(3., 3., 1.5), (9., 7., 1.5), (offset, 6.0135297742170275, radius)]:
        part = part.difference(m.cylinder(r, 30.).translate(a, b, -5.))
    check(m.compile(part), [x, 1.5])
