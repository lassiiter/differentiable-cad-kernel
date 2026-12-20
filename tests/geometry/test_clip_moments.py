"""Continuous mass of the material retained by an arc intersection."""
import math

import pytest
import torch

import solidgrad as dc
from tests.geometry.test_arc_intersection import program


def clipped(c, alpha, depth, scale, reverse, swap, tilt, length=12.):
    model = dc.Model()
    r = model.param("radius", 1.7*scale)
    x = model.param("x", (10.3+depth)*scale)
    y = model.param("y", 5.2*scale)
    angle = model.param("angle", math.degrees(alpha-math.asin(c)))
    w = model.param("width", 12.*scale)
    h = model.param("height", 10.*scale)
    pose = model.param("tilt", tilt)
    shift = model.param("shift", .4*scale)
    start = r*math.sqrt(1.-c*c)*(-1 if reverse else 1)
    phi = math.radians(73.)
    p = model.sketch().move_to(start, r*c)
    p.arc_to(r*math.cos(phi), r*math.sin(phi), center=(0., 0.), ccw=not reverse)
    p.arc_to(-start, r*c, center=(0., 0.), ccw=not reverse).close()
    tool = p.extrude(length*scale).rotate(0., 0., angle).translate(x, y, -scale)
    stock = model.cube(w, 10.*scale, h)
    part = tool & stock if swap else stock & tool
    return model.compile(part.rotate(pose, 0., 0.).translate(shift, 0., 0.))


def sector(t, c):
    # In this family the wall cuts the chord. Start with the circular
    # sector from the surviving crossing to the far end of the chord.
    # Close with two signed triangles about the center of the circle.
    r, x, y, angle, w, h, pose, shift = t
    a, tilt = torch.deg2rad(angle), torch.deg2rad(pose)
    end = a+math.pi-math.asin(c)
    d = w-x
    b = torch.sqrt((r-d)*(r+d))
    tip = (r*c+d*a.sin())/a.cos()
    u, v = r*end.cos(), r*end.sin()
    area = r*r*(end-torch.atan2(b, d))/2.
    mx = r*r*(v-b)/3.
    my = r*r*(d-u)/3.
    for i, j, k, l in ((u, v, d, tip), (d, tip, d, b)):
        tri = (i*l-j*k)/2.
        area = area+tri
        mx = mx+tri*(i+k)/3.
        my = my+tri*(j+l)/3.
    volume = h*area
    sy, sz = y*volume+h*my, h*volume/2.
    return torch.stack([volume, (x+shift)*volume+h*mx,
                        sy*tilt.cos()-sz*tilt.sin(), sz*tilt.cos()+sy*tilt.sin()])


@pytest.mark.parametrize("reverse,swap", [(False, True), (True, False)])
@pytest.mark.parametrize("c", [-.35, 0., .21])
def test_clip_moments(c, reverse, swap):
    p = clipped(c, .05, .025, 1.5, reverse, swap, 19.)
    t = p.initial_theta(dtype=torch.float64)
    h = p.capture(t)
    m = p.plate_moments(t, pre_captured=h)
    torch.testing.assert_close(m, sector(t, c), atol=1e-9, rtol=1e-12)
    jac = torch.autograd.functional.jacobian(lambda q: sector(q, c), t)
    torch.testing.assert_close(t.new_tensor(h.plate_moments_jacobian()).T, jac, atol=1e-8, rtol=1e-9)
    w = t.new_tensor([.2, -.5, .6, .1])
    torch.testing.assert_close(torch.autograd.grad(m@w, t)[0], w@jac, atol=1e-8, rtol=1e-9)
    with torch.no_grad():
        torch.testing.assert_close(p.plate_moments(t, circle_segments=128), m)


@pytest.mark.parametrize("angle", [-12., 0., 12.])
def test_endpoint_flux_is_defined_even_when_vertices_switch(angle):
    beta = math.radians(abs(angle))
    p = program(-1.7*(1.-math.cos(beta)), True, angle=angle, swap=True)
    t = p.initial_theta(dtype=torch.float64)
    h = p.capture(t)
    m = p.plate_moments(t, pre_captured=h)
    loss = beta if angle < 0. else 0.
    r = 1.7
    area = r*r*(math.pi/2.-loss+math.sin(loss)*math.cos(loss))
    assert m[0].item() == pytest.approx(10.*area)
    grad = torch.autograd.grad(m[0], t)[0]
    want = t.new_tensor([10.*r*(math.pi-2.*loss), -20.*r*math.sin(loss)])
    torch.testing.assert_close(grad, want, atol=1e-9, rtol=1e-10)
    with pytest.raises(dc.DiffError, match="arc endpoint contact"):
        h.forward_velocities_bytes(1)


@pytest.mark.parametrize("p", [program(-.02, False, operation="union"),
                               program(-.02, True, operation="carve"),
                               clipped(.1, .05, .02, 1., False, True, 0., length=6.)])
def test_unsupported_sections(p):
    with pytest.raises(dc.SolidGradError):
        p.plate_moments(p.initial_theta(dtype=torch.float64))
