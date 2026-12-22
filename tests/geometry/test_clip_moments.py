"""Continuous mass of the material retained by an arc intersection."""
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


@pytest.mark.parametrize("angle", [-12., 12.])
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
    with pytest.raises(dc.DiffError, match="has no derivative at this shape"):
        h.forward_velocities_bytes(1)


@pytest.mark.parametrize("operation", ["overlap", "union", "carve"])
def test_every_operation_has_moments(operation):
    p = program(-.02, operation == "carve", operation=operation)
    t = p.initial_theta(dtype=torch.float64)
    volume, center = reference(t, operation=operation)
    m = p.plate_moments(t).detach()
    assert m[0].item() == pytest.approx(volume, rel=1e-10)
    assert (m[1:]/m[0]).tolist() == pytest.approx(center, abs=1e-9)
