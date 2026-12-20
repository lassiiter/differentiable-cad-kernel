"""An intersected sketch with one circular and one linear stock crossing."""
import math

import pytest
import torch

from tests.geometry.test_arc_intersection import program


@pytest.mark.parametrize("reverse,swap", [(False, False), (True, True)])
@pytest.mark.parametrize("depth", [2e-8, 1e-5, .001, .1])
@pytest.mark.parametrize("factor,mirror", [(0., False), (.6, False), (-.6, True), (.6, True)])
def test_crossing_chord(reverse, swap, depth, factor, mirror):
    alpha = factor*math.acos(1.-depth/1.7)
    angle = -math.pi-alpha if mirror else alpha
    model = program(-depth, reverse, swap=swap, angle=math.degrees(angle))
    t = model.initial_theta(dtype=torch.float64)
    v, f, *_ = model.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype)
    edges = torch.cat([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).long()
    ids = edges[:, 0]*len(v)+edges[:, 1]
    twins = edges[:, 1]*len(v)+edges[:, 0]
    assert len(ids.unique()) == len(ids)
    assert torch.equal(ids.sort().values, twins.sort().values)

    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6.
    rates, = torch.autograd.grad(volume, t)
    r, x = t.detach().tolist()
    d = 12.-x
    half = math.sqrt((r-d)*(r+d))
    beta = math.atan2(half, d)
    width = half-d*math.tan(alpha)
    expected = t.new_tensor([10.*r*(math.pi-beta+alpha), -10.*width])
    torch.testing.assert_close(rates, expected, rtol=.01, atol=1e-9)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("depth", [2e-8, 1e-5, .001])
def test_shortened_diameter_survives_step(reverse, depth, tmp_path):
    cq = pytest.importorskip("cadquery")
    model = program(-depth, reverse, angle=0.)
    t = model.initial_theta(dtype=torch.float64)
    path = tmp_path/"chord.step"
    model.export_step(t, path)
    assert model.capture(t, circle_segments=48).export_step_bytes() == path.read_bytes()
    shape = cq.importers.importStep(str(path)).val()
    assert shape.isValid() and len(shape.Solids()) == 1
    r, x = t.detach().tolist()
    d = 12.-x
    b = math.sqrt((r-d)*(r+d))
    area = .5*(r*r*(math.pi-math.atan2(b, d))+d*b)
    assert shape.Volume(1e-10) == pytest.approx(10.*area, rel=1e-8)
    lines = [e.Length() for e in shape.Edges() if e.geomType() == "LINE"]
    assert sorted(lines) == pytest.approx(sorted([10.]*4+[r+d, b]*2), abs=1e-8, rel=0.)
    assert sum(e.geomType() == "CIRCLE" for e in shape.Edges()) == 4
