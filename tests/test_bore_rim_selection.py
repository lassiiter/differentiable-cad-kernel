"""A drilled plate must never silently finish a different edge."""

import pytest

import dcad as dc


@pytest.mark.parametrize("rounded", [False, True])
@pytest.mark.parametrize("method", ["chamfer_edges", "fillet_edges"])
@pytest.mark.parametrize("near", [(10., 7., 10.), (6.25, 6., -.1), (8., 2.5, 10.)])
def test_unsupported_bore_rim_or_tie_refuses_capture_and_step(tmp_path, rounded, method, near):
    m = dc.Model()
    r = m.param("radius", 2.)
    stock = m.cube(20., 15., 10.)
    if rounded:
        stock = stock.fillet_edges(1.5, direction=(0., 0., 1.))
    drilled = stock - m.cylinder(r, 12.).translate(8., 7., -1.)
    part = m.compile(getattr(drilled, method)(.25, near=near))
    path = tmp_path / "wrong.step"
    with pytest.raises(dc.CadBuildError, match="curved boundary"):
        part.capture([2.])
    with pytest.raises(dc.CadBuildError, match="curved boundary"):
        part.export_step([2.], path)
    assert not path.exists()
