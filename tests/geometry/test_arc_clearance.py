"""The true rounded boundary can enclose a bore that crosses its chord."""
import math
import pytest
import torch
import solidgrad as dc


def program(angle, gap):
    a = math.radians(angle)
    m = dc.Model()
    r = m.param("r", 1.)
    x = m.param("x", 3.-(2.-gap)*math.cos(a))
    y = m.param("y", 3.-(2.-gap)*math.sin(a))
    p = m.cube(12., 12., 10.).fillet_edges(3., direction=(0., 0., 1.))
    return m.compile(p-m.cylinder(r, 12.).translate(x, y, -1.))


@pytest.mark.parametrize("angle", [30., 45., 60.])
def test_bore_crosses_chord_but_retains_full_stock_arc(angle):
    gap = 2.-(3./math.sqrt(2.)-1.+.001)/math.cos(math.radians(angle-45.))
    p = program(angle, gap)
    t = p.initial_theta(dtype=torch.float64)
    mass = p.plate_moments(t)
    plate = 10.*(144.-9.*(4.-math.pi))
    assert mass[0].item() == pytest.approx(plate-10.*math.pi, abs=1e-8)
    assert mass[1].item() == pytest.approx(6.*plate-10.*math.pi*t[1].item(), abs=1e-8)
    dx, = torch.autograd.grad(mass[1], t)
    assert dx[1].item() == pytest.approx(-10.*math.pi, abs=1e-8)


@pytest.mark.parametrize("angle", [33.75, 45., 58.])
@pytest.mark.parametrize("segments", [24, 48])
def test_clearance_conforms_on_both_caps(angle, segments):
    p = program(angle, .00001)
    t = p.initial_theta(dtype=torch.float64)
    v, f, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=segments, mesh_dtype=t.dtype, retain_handle=True)
    edges = torch.cat([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).long()
    keys = edges[:, 0]*len(v)+edges[:, 1]
    twins = edges[:, 1]*len(v)+edges[:, 0]
    assert keys.unique().numel() == len(keys)
    assert torch.equal(keys.sort().values, twins.sort().values)
    assert meta.handle.export_step_bytes()
    volume = p.plate_moments(t, circle_segments=segments, pre_captured=meta.handle)[0]
    rates, = torch.autograd.grad(volume, t)
    assert rates[0].item() == pytest.approx(-20.*math.pi, rel=1e-9)
    assert rates[1:].abs().max().item() < 1e-7


@pytest.mark.parametrize("angle", [30., 45., 60.])
def test_bore_can_touch_the_rounded_corner(angle):
    p = program(angle, 0.)
    t = p.initial_theta(dtype=torch.float64)
    volume = p.plate_moments(t, circle_segments=48)[0]
    plate = 10.*(144.-9.*(4.-math.pi))
    assert volume.item() == pytest.approx(plate-10.*math.pi, rel=1e-10)
    rates, = torch.autograd.grad(volume, t)
    assert rates.tolist() == pytest.approx([-20.*math.pi, 0., 0.], abs=1e-6)


@pytest.mark.parametrize("method", ["chamfer_edges", "fillet_edges"])
def test_wider_opening_survives_a_rigid_motion(method):
    m = dc.Model()
    d = 3.-1.6/math.sqrt(2.)
    stock = m.cube(12., 12., 10.).fillet_edges(3., direction=(0., 0., 1.))
    stock = stock-m.cylinder(1., 12.).translate(d, d, -1.)
    shape = getattr(stock, method)(.399, near=(d+1., d, 10.))
    p = m.compile(shape.rotate(0., 0., m.param("yaw", 24.)))
    t = p.initial_theta(dtype=torch.float64)
    v, f, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    assert meta.handle.same_mesh_layout(p.capture(t.detach()+1e-5, circle_segments=48))
    a, b, c = v[f.long()].unbind(1)
    vol = (a*torch.cross(b, c, dim=1)).sum()/6.
    assert abs(torch.autograd.grad(vol, t)[0].item()) < 1e-7
