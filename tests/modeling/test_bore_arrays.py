"""Separate circular windows on a graph roof must retain all earlier cuts."""

import pytest

import solidgrad as dc
from tests.shapes import check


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
    check(build(cols, rows, reverse=reverse), [.75])


def test_last_cut_may_overlap_the_first():
    apart = check(build(4, 3), [.75]).plate_moments()[0]
    joined = check(build(4, 3, first_overlap=True), [.75]).plate_moments()[0]
    assert abs(joined-apart) < 4.
