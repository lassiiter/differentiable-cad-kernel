"""A semicircular prism clipped by a block retains its analytic rim."""
import math

import pytest
import torch

import solidgrad as dc


def program(gap, reverse, *, swap=False, angle=-21., scale=1., shift=0., operation="overlap"):
    model = dc.Model()
    r = model.param("radius", 1.7*scale)
    x = model.param("x", 12.*scale-1.7*scale-gap)
    start = -r if reverse else r
    phase = math.radians(73.)
    path = model.sketch().move_to(start, 0.)
    path.arc_to(r*math.cos(phase), r*math.sin(phase), center=(0., 0.), ccw=not reverse)
    path.arc_to(-start, 0., center=(0., 0.), ccw=not reverse).close()
    tool = path.extrude(12.*scale).rotate(0., 0., angle).translate(x, 5.*scale+shift, -scale)
    stock = model.cube(12.*scale, 10.*scale, 10.*scale)
    if operation == "union":
        return model.compile(stock | tool)
    if operation == "carve":
        return model.compile(tool-stock)
    assert operation == "overlap"
    return model.compile(tool & stock if swap else stock & tool)


def reference(t, *, angle=-21., scale=1., shift=0., operation="overlap", **_):
    # The excluded circular segment lies entirely above the diameter.
    r, x = map(float, t.detach())
    y = 5.*scale+shift
    a = math.radians(angle)
    h = 10.*scale
    d = 12.*scale-x
    b = math.sqrt(max(0., (r-d)*(r+d)))
    assert -math.pi+math.atan2(b, d) < a < -math.atan2(b, d)
    half = math.pi*r*r/2.
    area = half-(r*r*math.atan2(b, d)-d*b)
    first = 2.*r**3/3.

    def moments(height, area, excluded):
        return t.new_tensor([area, x*area-first*math.sin(a)-excluded,
                             y*area+first*math.cos(a), h*area/2.])*height

    result = moments(h, area, 2.*b**3/3.)
    if operation != "overlap":
        result = moments(12.*scale, half, 0.)-result
        if operation == "union":
            result += t.new_tensor([1., 6.*scale, h/2., h/2.])*(1200.*scale**3)
    return result[0].item(), (result[1:]/result[0]).tolist()


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("swap", [False, True])
@pytest.mark.parametrize("gap", [5e-5, -1e-5, -.01])
def test_arc_intersection(gap, reverse, swap, tmp_path):
    cq = pytest.importorskip("cadquery")
    model = program(gap, reverse, swap=swap)
    t = model.initial_theta(dtype=torch.float64)
    volume, center = reference(t)
    path = tmp_path/"arc.step"
    model.export_step(t, path)
    assert model.capture(t, circle_segments=48).export_step_bytes() == path.read_bytes()
    shape = cq.importers.importStep(str(path)).val()
    assert shape.isValid() and len(shape.Solids()) == 1
    assert shape.Volume(1e-10) == pytest.approx(volume, rel=1e-8)
    assert math.dist(shape.Center().toTuple(), center) < 1e-7
    assert sum(e.geomType() == "CIRCLE" for e in shape.Edges()) == (6 if gap < 0. else 4)
    assert sum(e.geomType() == "LINE" for e in shape.Edges()) == (9 if gap < 0. else 5)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("angle", [-21., -73.])
@pytest.mark.parametrize("gap", [-1e-5, -.01])
def test_intersection_mesh_volume_gradient(reverse, angle, gap):
    model = program(gap, reverse, angle=angle)
    t = model.initial_theta(dtype=torch.float64)
    v, f, *_ = model.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype)
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6.
    rates, = torch.autograd.grad(volume, t)

    r, x = t.detach().tolist()
    d = 12.-x
    span = math.sqrt((r-d)*(r+d))
    # Translation sweeps the width of the opening. A radius edit
    # sweeps the remaining arc length. Both extend the full height.
    expected = t.new_tensor([10.*r*(math.pi-2.*math.atan2(span, d)), -20.*span])
    torch.testing.assert_close(rates, expected, rtol=.01, atol=1e-9)
