"""Continuous unit-density inertia, independent of the sampled mesh loss."""
import math

import pytest
import torch

import solidgrad as sg
from .test_slot_moments import profile


def tensor(values):
    xx, yy, zz, xy, xz, yz = values
    return torch.stack([xx, xy, xz, xy, yy, yz, xz, yz, zz]).reshape(3, 3)


def slot_tensor(t, cut):
    # Integrate a rectangle and two half disks in their own axes, then
    # shift the slot and stock to their common centroid and rotate the part.
    r, length, turn, shift, tilt = t
    h = -10. if cut else 12.
    disk = math.pi*r**2
    v = h*(disk + 2*r*length)
    a = h*(length**3*r/6 + disk*(length**2+r**2)/4 + 4*length*r**3/3)
    b = h*(2*length*r**3/3 + disk*r**2/4)
    c, s = turn.deg2rad().cos(), turn.deg2rad().sin()
    stock = 3000. if cut else 0.
    xx = a*c*c + b*s*s + stock*(20**2/12 + v*shift**2/(stock+v))
    yy = a*s*s + b*c*c + stock*15**2/12
    zz = v*h**2/12 + stock*10**2/12
    xy = (a-b)*s*c
    base = tensor([yy+zz, xx+zz, xx+yy, -xy, 0.*v, 0.*v])
    c, s = tilt.deg2rad().cos(), tilt.deg2rad().sin()
    z = 0.*v
    rot = torch.stack([z+1., z, z, z, c, -s, z, s, c]).reshape(3, 3)
    return rot @ base @ rot.T


@pytest.mark.parametrize("cut", [False, True])
@pytest.mark.parametrize("split", [False, True])
@pytest.mark.parametrize("sketch", [False, True])
def test_slot_inertia_and_rates(cut, split, sketch):
    p = profile(0., split, cut, place_sketch=sketch)
    t = p.initial_theta(dtype=torch.float64)
    ref = slot_tensor(t, cut)
    assert torch.linalg.eigvalsh(ref).min() > 0.
    jac = torch.autograd.functional.jacobian(lambda x: slot_tensor(x, cut), t)
    for n in (48, 128):
        h = p.capture(t, circle_segments=n)
        y = p.plate_inertia(t, circle_segments=n, pre_captured=h)
        torch.testing.assert_close(tensor(y), ref, atol=1e-8, rtol=1e-11)
        rows = torch.stack([tensor(row) for row in t.new_tensor(h.plate_inertia_jacobian())])
        torch.testing.assert_close(rows.movedim(0, -1), jac, atol=1e-8, rtol=1e-11)
        # A nonsymmetric matrix exercises off-diagonal signs and factors.
        w = torch.arange(9, dtype=t.dtype).cos().reshape(3, 3)
        g, = torch.autograd.grad((tensor(y)*w).sum(), t, retain_graph=True)
        torch.testing.assert_close(g, (jac*w[..., None]).sum((0, 1)), atol=1e-8, rtol=1e-11)
        torch.testing.assert_close(torch.autograd.grad(y.sum()*0., t)[0], torch.zeros_like(t))
        with torch.no_grad():
            assert torch.equal(y, p.plate_inertia(t, circle_segments=n))


@pytest.mark.parametrize("cut", [False, True])
@pytest.mark.parametrize("slope", [-.13, .12])
def test_unequal_radii_fresh_differences(cut, slope):
    p = profile(slope, True, cut)
    t = p.initial_theta(dtype=torch.float64)
    jac = torch.autograd.functional.jacobian(p.plate_inertia, t)
    with torch.no_grad():
        for k, e in enumerate(torch.eye(len(t), dtype=t.dtype)):
            h = 1e-4
            fd = (p.plate_inertia(t+h*e) - p.plate_inertia(t-h*e))/(2*h)
            torch.testing.assert_close(jac[:, k], fd, atol=1e-6, rtol=1e-7)


@pytest.mark.parametrize("height", [-3., 3.])
def test_sector_axis_and_height_rate(height):
    m = sg.Model()
    r, h, x = m.param("radius", 2.), m.param("height", height), m.param("shift", 0.)
    path = m.sketch().move_to(0., 0.).line_to(r, 0.).arc_to(0., r, center=(0., 0.)).close()
    p = m.compile(path.extrude(h).translate(x, -x, x))
    t = p.initial_theta(dtype=torch.float64)

    def quarter(u):
        r, h, _ = u
        v = math.pi*r**2*h.abs()/4.
        center = 4*r/(3*math.pi)
        xx = v*(r**2/4.-center**2)
        xy = v*(r**2/(2*math.pi)-center**2)
        zz = v*h**2/12.
        return torch.stack([xx+zz, xx+zz, 2*xx, -xy, v*0., v*0.])

    for offset in (0., 1e5):
        u = t + t.new_tensor([0., 0., offset])
        torch.testing.assert_close(p.plate_inertia(u), quarter(u), atol=1e-8, rtol=1e-10)
        jac = torch.autograd.functional.jacobian
        torch.testing.assert_close(jac(p.plate_inertia, u), jac(quarter, u), atol=1e-8, rtol=1e-10)


def test_inertia_requires_valid_capture_and_analytic_motion():
    p = profile(.0, True, True)
    t = p.initial_theta(dtype=torch.float64)
    with pytest.raises(sg.SolidGradError):
        p.plate_inertia(t+0.01, pre_captured=p.capture(t))
    with pytest.raises(sg.SolidGradError):
        p.plate_inertia(t, pre_captured=p.capture(t, retain_for_grad=False))
    with pytest.raises(sg.SolidGradError):
        profile(.0, True, True, depth=6.).plate_inertia(t)
    model = sg.Model()
    a = model.param("angle", .2)
    wire = model.sketch().move_to(0., 0.).line_to(2., 0.)
    wire.arc_to(2.*sg.sin(a), 2.*sg.cos(a), center=(0., 0.))
    sector = model.compile(wire.close().extrude(3.))
    u = sector.initial_theta(dtype=torch.float64)
    y = sector.plate_inertia(u)
    assert torch.isfinite(y).all()
    with pytest.raises(sg.SolidGradError, match="analytic surface rates"):
        torch.autograd.grad(y.sum()*0., u)
