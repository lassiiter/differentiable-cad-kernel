"""Sharp and rounded exterior edges with preserved circular trims."""
import math

import pytest
import torch

import solidgrad as dc

REFUSED = "walls of a solid cross|larger than the face|uses up|as large as a radius|too large|remove|tangent|coincident|almost meet|grazes|touch"


def plate(method, *, rounded=False, pick=False):
    m = dc.Model()
    width = m.param("width", 20.)
    height = m.param("height", 10.)
    stock = m.cube(width, 15., height)
    if rounded:
        stock = stock.fillet_edges(1.5, direction=(0., 0., 1.))
    y = m.param("hole_y", 7.)
    tube = m.cylinder(m.param("radius", 2.), height+2.).translate(8., y, -1.)
    c = m.param("size", .5)
    near = (10., m.param("side", 0.) if pick else 0., height)
    result = getattr(stock-tube, method)(c, near=near)
    return m.compile(result.rotate(32., -12., 13.).translate(-3., 4., 7.))


def right_or_refused(p, values, method, size, holes, corners=0.):
    """Holes that reach the blend: refused, or the volume of a box drilled after its blend."""
    try:
        got = p.plate_moments(torch.tensor(values, dtype=torch.float64), circle_segments=48)
    except dc.CadBuildError:
        return False
    m = dc.Model()
    stock = m.cube(20., 15., 10.)
    if corners:
        stock = stock.fillet_edges(corners, direction=(0., 0., 1.))
    part = getattr(stock, method)(size, near=(10., 0., 10.))
    for x, y, radius in holes:
        part = part - m.cylinder(radius, 12.).translate(x, y, -1.)
    q = m.compile(part)
    want = q.plate_moments(q.initial_theta(), circle_segments=48)
    assert got[0].item() == pytest.approx(want[0].item(), rel=1e-10)
    return True


@pytest.mark.parametrize("method", ["fillet_edges", "chamfer_edges"])
def test_moving_stock_and_hole(method):
    p = plate(method)
    t = p.initial_theta()
    h = p.capture(t)
    v = p.plate_moments(t, pre_captured=h)
    loss = (1.-math.pi/4.) if method == "fillet_edges" else .5
    assert v[0].item() == pytest.approx(3000.-40.*math.pi-5.*loss)
    grad, = torch.autograd.grad(v[0], t)
    assert grad.tolist() == pytest.approx(
        [150.-.25*loss, 300.-4.*math.pi, 0., -40.*math.pi, -20.*loss], abs=1e-8)
    assert torch.autograd.gradcheck(p.plate_moments, t, eps=1e-5, atol=2e-6)


@pytest.mark.parametrize("method", ["fillet_edges", "chamfer_edges"])
def test_exterior_guards(method, tmp_path):
    p = plate(method, pick=True)
    dims = [20., 10., 7., 2., .5]
    front = p.capture([*dims, 0.])
    back = p.capture([*dims, 15.])
    assert front.signature != back.signature
    with pytest.raises(dc.SolidGradError):
        front.evaluate_frozen_f64_bytes([*dims, 15.])
    built = [right_or_refused(p, [20., 10., y, 2., .5, 0.], method, .5, [(8., y, 2.)])
             for y in (2.4, 2.5, 2.500000005)]
    assert built[0] or method == "chamfer_edges"
    values = [20., 1., 7., 2., 1.5, 0.]
    with pytest.raises(dc.CadBuildError, match=REFUSED):
        p.export_step(values, tmp_path/"touch.step")
    assert not (tmp_path/"touch.step").exists()
    rounded = plate(method, rounded=True)
    with pytest.raises(dc.CadBuildError, match=REFUSED):
        rounded.capture([*dims[:-1], 1.5])
    assert right_or_refused(rounded, [20., 10., 2.5, 2., .5], method, .5, [(8., 2.5, 2.)], 1.5)
    with pytest.raises(dc.CadBuildError, match=REFUSED):
        rounded.capture([20., 1., 7., 2., 1.])


@pytest.mark.parametrize("method", ["chamfer_edges", "fillet_edges"])
def test_second_opening_limits_the_exterior_setback(method):
    m = dc.Model()
    stock = m.cube(20., 15., 10.) - m.cylinder(2., 12.).translate(8., 7., -1.)
    b = m.param("other", 1.5)
    y = m.param("y", 4.)
    stock = stock - m.cylinder(b, 12.).translate(15., y, -1.)
    p = m.compile(getattr(stock, method)(.5, near=(10., 0., 0.)))
    t = p.initial_theta()
    v = p.plate_moments(t, circle_segments=48)
    grad, = torch.autograd.grad(v[0], t)
    assert grad.tolist() == pytest.approx([-30.*math.pi, 0.], abs=1e-8)
    right_or_refused(p, [1.5, 2.], method, .5, [(8., 7., 2.), (15., 2., 1.5)])


@pytest.mark.parametrize("method", ["chamfer_edges", "fillet_edges"])
def test_rounded_drilled_cap_motion(method):
    # Variable stock, moving pick and three-axis pose stress the circular
    # seams independently of the axis-aligned examples.
    p = plate(method, rounded=True)
    t = p.initial_theta()
    mass = p.plate_moments(t, circle_segments=48)
    a, b = (.5, 1./3.) if method == "chamfer_edges" else (1.-math.pi/4., 5./3.-math.pi/2.)
    area = 300.-(4.-math.pi)*1.5**2-4.*math.pi
    perimeter = 70.-(4.-math.pi)*3.
    assert mass[0].item() == pytest.approx(10.*area-.25*a*perimeter+.125*math.pi*b, abs=1e-8)
    assert torch.autograd.grad(mass[0], t)[0].tolist() == pytest.approx(
        [150.-.5*a, area, 0., -40.*math.pi, -a*perimeter+.75*math.pi*b], abs=1e-8)
    assert torch.autograd.gradcheck(p.plate_moments, t, eps=1e-5, atol=2e-6)


@pytest.mark.parametrize("method", ["chamfer_edges", "fillet_edges"])
@pytest.mark.parametrize("rounded", [False, True])
def test_exterior_finish_transports_drill_rims_in_yaw(method, rounded):
    m = dc.Model()
    angle = m.param("yaw", 18.)
    stock = m.cube(20., 15., 10.)
    if rounded:
        stock = stock.fillet_edges(1.5, direction=(0., 0., 1.))
    part = stock - m.cylinder(2., 12.).translate(8., 7., -1.)
    p = m.compile(getattr(part, method)(.25, near=(10., 0., 10.)).rotate(5., -10., 0.).rotate(0., 0., angle))
    t = p.initial_theta()
    v, _, meta = p(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    speed = torch.frombuffer(bytearray(meta.handle.forward_velocities_bytes(0)), dtype=t.dtype).reshape_as(v)
    # The last rotation is about global Z. Even the seam vertex on the
    # unchanged drill wall must travel with the plate.
    expected = torch.stack((-v[:, 1], v[:, 0], torch.zeros_like(v[:, 0])), dim=1)
    torch.testing.assert_close(speed, expected*(math.pi/180.), atol=1e-8, rtol=0.)
