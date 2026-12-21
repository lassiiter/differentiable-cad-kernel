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
@pytest.mark.parametrize("shared", [False, True])
def test_slot_inertia_and_rates(cut, split, sketch, shared):
    p = profile(0., split, cut, place_sketch=sketch)
    t = p.initial_theta(dtype=torch.float64)
    ref = slot_tensor(t, cut)
    assert torch.linalg.eigvalsh(ref).min() > 0.
    jac = torch.autograd.functional.jacobian(lambda x: slot_tensor(x, cut), t)
    for n in (48, 128):
        h = p.capture(t, circle_segments=n)
        y = p.plate_inertia(t, circle_segments=n, pre_captured=h, shared_reverse=shared)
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
@pytest.mark.parametrize("shared", [False, True])
def test_unequal_radii_fresh_differences(cut, slope, shared):
    p = profile(slope, True, cut)
    t = p.initial_theta(dtype=torch.float64)
    jac = torch.autograd.functional.jacobian(lambda x: p.plate_inertia(x, shared_reverse=shared), t)
    with torch.no_grad():
        for k, e in enumerate(torch.eye(len(t), dtype=t.dtype)):
            h = 1e-4
            fd = (p.plate_inertia(t+h*e) - p.plate_inertia(t-h*e))/(2*h)
            torch.testing.assert_close(jac[:, k], fd, atol=1e-6, rtol=1e-7)


@pytest.mark.parametrize("height", [-3., 3.])
@pytest.mark.parametrize("shared", [False, True])
def test_sector_axis_and_height_rate(height, shared):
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
        torch.testing.assert_close(jac(lambda x: p.plate_inertia(x, shared_reverse=shared), u), jac(quarter, u), atol=1e-8, rtol=1e-10)


@pytest.mark.parametrize("shared", [False, True])
def test_inertia_requires_valid_capture_and_analytic_motion(shared):
    p = profile(.0, True, True)
    t = p.initial_theta(dtype=torch.float64)
    with pytest.raises(sg.SolidGradError):
        p.plate_inertia(t+0.01, pre_captured=p.capture(t), shared_reverse=shared)
    with pytest.raises(sg.SolidGradError):
        p.plate_inertia(t, pre_captured=p.capture(t, retain_for_grad=False), shared_reverse=shared)
    with pytest.raises(sg.SolidGradError):
        profile(.0, True, True, depth=6.).plate_inertia(t)
    model = sg.Model()
    a = model.param("angle", .2)
    wire = model.sketch().move_to(0., 0.).line_to(2., 0.)
    wire.arc_to(2.*sg.sin(a), 2.*sg.cos(a), center=(0., 0.))
    sector = model.compile(wire.close().extrude(3.))
    u = sector.initial_theta(dtype=torch.float64)
    y = sector.plate_inertia(u, shared_reverse=shared)
    assert torch.isfinite(y).all()
    with pytest.raises(sg.SolidGradError, match="analytic surface rates"):
        torch.autograd.grad(y.sum()*0., u)


def test_shared_inertia_nested_pose_and_coupled_dimensions():
    m = sg.Model()
    r = m.param("radius", 1.1)
    u = m.param("drift", 0.3)
    a = m.param("pose", 13.)
    depth = m.param("depth", 10.)
    # Build stock first. Its dimensions share inputs with the tool and pose.
    box = m.cube(19. + r, 15. + u, depth)
    w = m.sketch().move_to(-3., -r).line_to(3., -r)
    w.arc_to(3., r, center=(3., 0.)).line_to(-3., r)
    w.arc_to(-3., -r, center=(-3., 0.))
    tool = w.extrude(12.).translate(u, 0., -1.).rotate(0., 0., a)
    tool = tool.translate(0., -u, 0.).rotate(0., 0., -a).translate(10., 7.5, 0.)
    part = (box - tool).rotate(a, 17., 2.*a).translate(u, depth, 2.)
    p = m.compile(part.rotate(-7., a, 11.))
    t = p.initial_theta(dtype=torch.float64)
    load = t.new_tensor([0.3, -0.7, 0.4, -0.2, 0.8, -0.5])
    cap = p.capture(t)
    y = p.plate_inertia(t, pre_captured=cap, shared_reverse=True)
    grad, = torch.autograd.grad(load @ y, t)
    expected = t.new_tensor(cap.plate_inertia_jacobian()) @ load
    torch.testing.assert_close(grad, expected, atol=1e-8, rtol=1e-10)
    # A fresh capture in a mixed direction exercises both branches of the cut.
    step = 1e-4
    v = t.new_tensor([0.3, -0.4, 0.8, -0.7])
    with torch.no_grad():
        fd = load @ (p.plate_inertia(t+step*v) - p.plate_inertia(t-step*v))/(2*step)
    torch.testing.assert_close(grad @ v, fd, atol=1e-6, rtol=1e-7)
    with pytest.raises(sg.SolidGradError):
        cap.plate_inertia_pullback([float("nan")] * 6)


def test_shared_inertia_independent_sweep_changes_cannot_cancel():
    m = sg.Model()
    a = m.param("start", 0.)
    b = m.param("end", 0.)
    wire = m.sketch().move_to(0., 0.).line_to(sg.cos(a), sg.sin(a))
    wire.arc_to(-sg.sin(b), sg.cos(b), center=(0., 0.))
    p = m.compile(wire.close().extrude(3.))
    t = p.initial_theta(dtype=torch.float64)
    cap = p.capture(t)
    y = p.plate_inertia(t, pre_captured=cap, shared_reverse=True)
    with pytest.raises(sg.SolidGradError, match="analytic surface rates"):
        torch.autograd.grad((y-y).sum(), t)
    with pytest.raises(sg.SolidGradError):
        cap.plate_inertia_pullback([1.]*6)


def test_notch_reverse_includes_both_fragments_of_moving_stock():
    m = sg.Model()
    width = m.param("width", 20.)
    slot = (m.sketch().move_to(-3., -1.).line_to(3., -1.)
            .arc_to(3., 1., center=(3., 0.)).line_to(-3., 1.)
            .arc_to(-3., -1., center=(-3., 0.)).extrude(12.))
    p = m.compile(m.cube(width, 15., 10.) - slot.translate(16.1, 7.5, -1.))
    t = p.initial_theta(dtype=torch.float64)
    v = p.plate_moments(t)[0]
    dv, = torch.autograd.grad(v, t)
    # The velocity of x=width acts only on the two remaining strips.
    assert dv.item() == pytest.approx(10.*(15.-2.*math.sqrt(1.-.9**2)), abs=1e-9)
    w = t.new_tensor([.3, -.7, .4, -.2, .8, -.5])
    g, = torch.autograd.grad(w @ p.plate_inertia(t, shared_reverse=True), t)
    with torch.no_grad():
        h = 1e-5
        diff = w @ (p.plate_inertia(t+h) - p.plate_inertia(t-h)) / (2*h)
    torch.testing.assert_close(g[0], diff, atol=1e-5, rtol=1e-7)


@pytest.mark.parametrize("rounded", [False, True])
@pytest.mark.parametrize("finish", [None, "fillet_edges", "chamfer_edges"])
@pytest.mark.parametrize("shared", [False, True])
def test_drilled_plate_inertia_values_rates_and_invariance(rounded, finish, shared):
    m = sg.Model()
    w, d, h = m.param("width", 22.), m.param("depth", 16.), m.param("height", 10.)
    r, x = m.param("r", 2.0), m.param("x", 8.5)
    block = m.cube(w, d, h)
    if rounded:
        block = block.fillet_edges(m.param("corner", 1.8), direction=(0., 0., 1.))
    part = block - m.cylinder(r, 16.).translate(x, 6.5, -3.)
    if finish:
        part = getattr(part, finish)(m.param("size", .6), near=(10.5, 6.5, 10.))
    part = part.rotate(m.param("rx", 28.), m.param("ry", -17.), 21.).translate(3., m.param("ty", -4.), 2.)
    p = m.compile(part)
    t = p.initial_theta(dtype=torch.float64).requires_grad_()
    i24 = p.plate_inertia(t, circle_segments=24, shared_reverse=shared)
    i64 = p.plate_inertia(t, circle_segments=64, shared_reverse=shared)
    torch.testing.assert_close(i24, i64, rtol=0., atol=1e-10)
    with torch.no_grad():
        assert torch.equal(i24, p.plate_inertia(t, circle_segments=24, shared_reverse=shared))
    cap = p.capture(t, circle_segments=24)
    stats = cap.analytical_seeding_stats()
    assert stats["local_probe_steps"] == 0 and stats["full_fallback_params"] == 0
    if shared:
        load = [0.3, -0.7, 0.4, -0.2, 0.8, -0.5]
        pb = t.new_tensor(cap.plate_inertia_pullback(load))
        exp = t.new_tensor(cap.plate_inertia_jacobian()) @ t.new_tensor(load)
        torch.testing.assert_close(pb, exp, atol=1e-9, rtol=1e-11)
        torch.testing.assert_close(
            t.new_tensor(cap.plate_inertia_pullback([0.0] * 6)),
            torch.zeros_like(t),
            atol=0.0,
            rtol=0.0,
        )
    assert torch.autograd.gradcheck(
        lambda x: p.plate_inertia(x, shared_reverse=shared),
        t,
        eps=1e-5,
        atol=1e-5,
        rtol=1e-5,
    )


@pytest.mark.parametrize("shared", [False, True])
def test_drilled_plate_stepped_and_perimeter_chain_inertia(shared):
    # 1. Stepped coaxial counterbore in 3D pose.
    m = sg.Model()
    w, d, h = m.param("w", 24.), m.param("d", 18.), m.param("h", 12.)
    r1, r2, zs = m.param("r1", 1.5), m.param("r2", 2.8), m.param("zs", 7.0)
    b = m.cube(w, d, h)
    b = b - m.cylinder(r1, 20.).translate(10.5, 8.2, -4.)
    b = b - m.cylinder(r2, 10.).translate(10.5, 8.2, zs)
    p = m.compile(b.rotate(m.param("rx", 25.), -14., 19.))
    t = p.initial_theta(dtype=torch.float64).requires_grad_()
    assert torch.autograd.gradcheck(
        lambda x: p.plate_inertia(x, shared_reverse=shared),
        t,
        eps=1e-5,
        atol=1e-5,
        rtol=1e-5,
    )

    # 2. Full 8-segment perimeter cap chain (fillet & chamfer) on vertically rounded drilled plate.
    for kind in ("fillet_edges", "chamfer_edges"):
        m2 = sg.Model()
        w2, d2, h2 = m2.param("w", 24.), m2.param("d", 18.), m2.param("h", 10.)
        rc, sc, r = m2.param("rc", 2.6), m2.param("sc", .75), m2.param("r", 1.9)
        b2 = m2.cube(w2, d2, h2).fillet_edges(rc, direction=(0., 0., 1.))
        b2 = b2 - m2.cylinder(r, 16.).translate(10.5, 8.2, -3.)
        b2 = getattr(b2, kind)(sc, near=(12., 0., 10.))
        p2 = m2.compile(b2.rotate(m2.param("rx", 25.), -14., 19.))
        t2 = p2.initial_theta(dtype=torch.float64).requires_grad_()
        assert torch.autograd.gradcheck(
            lambda x: p2.plate_inertia(x, shared_reverse=shared),
            t2,
            eps=1e-5,
            atol=1e-5,
            rtol=1e-5,
        )

    # 3. Plain undrilled cube and invalid drill tilt at zero load remain refused.
    mc = sg.Model()
    pc = mc.compile(mc.cube(10., 5., mc.param("h", 3.)))
    with pytest.raises(sg.SolidGradError):
        pc.plate_inertia(pc.initial_theta(dtype=torch.float64), shared_reverse=shared)

    mt = sg.Model()
    w3, tilt = mt.param("w", 22.), mt.param("tilt", 0.)
    pt = mt.compile(mt.cube(w3, 16., 10.) - mt.cylinder(2., 16.).rotate(tilt, 0., 0.).translate(8., 7., -3.))
    ut = pt.initial_theta(dtype=torch.float64).requires_grad_()
    yt = pt.plate_inertia(ut, shared_reverse=shared)
    with pytest.raises(sg.SolidGradError):
        torch.autograd.grad((yt - yt).sum(), ut)
