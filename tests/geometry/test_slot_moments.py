"""Analytical moments of a convex sketch prism and a through cut."""
import math

import pytest
import torch

import solidgrad as dc


def profile(slope, split, cut, *, angle=27., shift=.3, tilt=17., depth=12., place_sketch=False):
    """Join two semicircles or unequal circular ends by common tangents."""
    model = dc.Model()
    r = model.param("left", 1.5)
    span = model.param("span", 5.)
    turn = model.param("angle", angle)
    x = model.param("shift", shift)
    pose = model.param("pose", tilt)
    q = r-slope*span
    a = span/2.
    c = math.sqrt(1.-slope*slope)

    def point(u, v):
        if not place_sketch:
            return u, v
        alpha = turn * (math.pi / 180.)
        co, si = dc.cos(alpha), dc.sin(alpha)
        return (10.+x + co*u - si*v, 7.5 + si*u + co*v)

    # Use identical expressions for the repeated first and last point.
    first = point(-a+r*slope, -r*c)
    wire = model.sketch().move_to(*first).line_to(*point(a+q*slope, -q*c))
    if split:
        wire.arc_to(*point(a+q, 0.), center=point(a, 0.))
    wire.arc_to(*point(a+q*slope, q*c), center=point(a, 0.)).line_to(*point(-a+r*slope, r*c))
    if split:
        wire.arc_to(*point(-a-r, 0.), center=point(-a, 0.))
    wire.arc_to(*first, center=point(-a, 0.))
    tool = wire.extrude(depth)
    if place_sketch:
        tool = tool.translate(0., 0., -1.)
    else:
        tool = tool.rotate(0., 0., turn).translate(10.+x, 7.5, -1.)
    solid = model.cube(20., 15., 10.)-tool if cut else tool
    return model.compile(solid.rotate(pose, 0., 0.))


def reference(t, slope, cut):
    # Two circular segments, each closed by a vertical chord,
    # plus the trapezoid between those chords.
    r, span, angle, shift, pose = t
    q = r-slope*span
    c = math.sqrt(1.-slope*slope)
    beta = math.acos(slope)
    left = r**2*(math.pi-beta+slope*c)
    right = q**2*(beta-slope*c)
    width = span*c*c
    middle = width*c*(r+q)
    area = left+right+middle
    centroid = -span/2.+r*slope+width*(r+2.*q)/(3.*(r+q))
    first = middle*centroid+span*(right-left)/2.+2.*c**3*(q**3-r**3)/3.
    depth = -10. if cut else 12.
    volume = (3000. if cut else 0.)+depth*area
    a, p = angle.deg2rad(), pose.deg2rad()
    mx = 10.*volume+depth*(area*shift+first*a.cos())
    my = 7.5*volume+depth*first*a.sin()
    mz = 5.*volume
    return torch.stack([volume, mx, my*p.cos()-mz*p.sin(), mz*p.cos()+my*p.sin()])


@pytest.mark.parametrize("cut", [False, True])
@pytest.mark.parametrize("split", [False, True])
@pytest.mark.parametrize("slope", [0., -.13, .12])
def test_slot_integrals(cut, split, slope):
    p = profile(slope, split, cut)
    t = p.initial_theta(dtype=torch.float64)
    h = p.capture(t, circle_segments=48)
    m = p.plate_moments(t, circle_segments=48, pre_captured=h)
    jac = torch.autograd.functional.jacobian(lambda u: reference(u, slope, cut), t)
    torch.testing.assert_close(m, reference(t, slope, cut), atol=1e-9, rtol=1e-11)
    torch.testing.assert_close(t.new_tensor(h.plate_moments_jacobian()).T, jac, atol=1e-8, rtol=1e-10)
    w = t.new_tensor([-.2, .4, .3, -.6])
    torch.testing.assert_close(torch.autograd.grad(w@m, t)[0], w@jac, atol=1e-8, rtol=1e-10)
    with torch.no_grad():
        torch.testing.assert_close(p.plate_moments(t, circle_segments=128), m)


def check_extrusion(program, area, slope):
    t = program.initial_theta(dtype=torch.float64)
    volume = program.plate_moments(t)[0]
    assert volume.item() == pytest.approx(area)
    assert torch.autograd.grad(volume, t)[0].item() == pytest.approx(slope, rel=1e-8)


def test_concave_sketch():
    model = dc.Model()
    r = model.param("radius", 1.)
    wire = model.sketch().move_to(-3., 0.).line_to(3., 0.).line_to(3., 4.)
    wire.line_to(r, 4.).arc_to(-r, 4., center=(0., 4.), ccw=False).line_to(-3., 4.).close()
    check_extrusion(model.compile(wire.extrude(2.)), 48.-math.pi, -2.*math.pi)


@pytest.mark.parametrize("split", [False, True])
def test_partial_depth(split):
    # The tool starts one below the block, so it reaches five into it.
    p = profile(.0, split, True, depth=6., tilt=0.)
    volume = p.plate_moments(p.initial_theta(dtype=torch.float64))[0].item()
    assert volume == pytest.approx(3000.-5.*(math.pi*1.5**2+2.*1.5*5.))


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("height", [-3., 3.])
def test_convex_sector_with_corners(reverse, height):
    model = dc.Model()
    r = model.param("radius", 2.)
    h = model.param("height", height)
    wire = model.sketch().move_to(0., 0.)
    if reverse:
        wire.line_to(0., r).arc_to(r, 0., center=(0., 0.), ccw=False)
    else:
        wire.line_to(r, 0.).arc_to(0., r, center=(0., 0.))
    p = model.compile(wire.close().extrude(h))
    t = p.initial_theta(dtype=torch.float64)
    m = p.plate_moments(t)
    v = abs(t[1])*math.pi*t[0]**2/4.
    first = abs(t[1])*t[0]**3/3.
    want = torch.stack([v, first, first, t[1]*v/2.])
    torch.testing.assert_close(m, want)
    torch.testing.assert_close(torch.autograd.grad(m.sum(), t)[0], torch.autograd.grad(want.sum(), t)[0])


def test_inward_line_turn():
    model = dc.Model()
    r = model.param("radius", 1.)
    wire = model.sketch().move_to(0., 0.).line_to(4., 0.).line_to(4., 3.)
    wire.arc_to(4.-r, 3.+r, center=(4.-r, 3.)).line_to(2., 2.).line_to(0., 4.)
    # Trapezoids under the top, with a quarter disc in place of the corner.
    def area(r):
        return 6.+(2.+3.+r)/2.*(2.-r)+3.*r+math.pi*r*r/4.
    slope = (area(1.+1e-6)-area(1.-1e-6))/2e-6
    check_extrusion(model.compile(wire.close().extrude(3.)), 3.*area(1.), 3.*slope)


def test_moving_sweep_angle():
    model = dc.Model()
    a = model.param("angle", .2)
    path = model.sketch().move_to(0., 0.).line_to(2., 0.)
    path.arc_to(2.*dc.sin(a), 2.*dc.cos(a), center=(0., 0.))
    check_extrusion(model.compile(path.close().extrude(3.)), 6.*(math.pi/2.-.2), -6.)


@pytest.mark.parametrize("cut", [False, True])
@pytest.mark.parametrize("split", [False, True])
@pytest.mark.parametrize("slope,angle", [(0., 0.), (-.13, 27.), (.12, -19.)])
def test_placement_commutes_with_extrusion(cut, split, slope, angle):
    def evaluate(place_sketch):
        p = profile(slope, split, cut, angle=angle, place_sketch=place_sketch)
        t = p.initial_theta(dtype=torch.float64)
        h = p.capture(t, circle_segments=48)
        stats = h.analytical_seeding_stats()
        assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
        m = p.plate_moments(t, circle_segments=48, pre_captured=h)
        jac = torch.autograd.functional.jacobian(lambda u: reference(u, slope, cut), t)
        torch.testing.assert_close(m, reference(t, slope, cut), atol=1e-9, rtol=1e-11)
        torch.testing.assert_close(t.new_tensor(h.plate_moments_jacobian()).T, jac, atol=1e-8, rtol=1e-10)
        w = t.new_tensor([-.2, .4, .3, -.6])
        grad, = torch.autograd.grad(w@m, t)
        torch.testing.assert_close(grad, w@jac, atol=1e-8, rtol=1e-10)
        # Independently check the material angle column, including a
        # normal-only loss on all the split corners of the frozen plan.
        step = torch.zeros_like(t)
        step[2] = 1e-5

        def vectors(raw):
            return torch.frombuffer(bytearray(raw), dtype=t.dtype).reshape(-1, 3)

        def central(replay):
            plus, minus = (vectors(replay((t + sign*step).tolist())) for sign in (1., -1.))
            return (plus - minus) / 2e-5

        speed = vectors(h.forward_velocities_bytes(2))
        fd = central(h.evaluate_frozen_f64_bytes)
        torch.testing.assert_close(speed, fd, atol=1e-7, rtol=0.)
        normal = central(h.evaluate_frozen_normals_f64_bytes)
        weights = (torch.arange(normal.numel(), dtype=t.dtype) * .3).cos().reshape_as(normal)
        rates, _ = h.backward_with_normals_bytes(bytes(h.num_vertices*24), weights.numpy().tobytes())
        error = abs(rates[2] - (normal*weights).sum().item())
        print(f"slot_order,{int(cut)},{int(split)},{slope},{angle},{int(place_sketch)},"
              f"{(speed-fd).abs().max().item()},{error}")
        assert error < 1e-7
        return m.detach(), grad

    torch.testing.assert_close(evaluate(False), evaluate(True), atol=1e-8, rtol=1e-10)


@pytest.mark.parametrize("split", [False, True])
@pytest.mark.parametrize("place_sketch", [False, True])
@pytest.mark.parametrize("angle", [0., 25.])
def test_slot_wall_contact_invalidates_enclosed_capture(split, place_sketch, angle):
    # The right circular support reaches x=20 at this shift, even if
    # no authored endpoint or mesh station reaches the wall.
    contact = 10. - 1.5 - 2.5 * math.cos(math.radians(angle))
    p = profile(0., split, True, angle=angle, shift=contact-1e-4,
                tilt=0., place_sketch=place_sketch)
    t = p.initial_theta(dtype=torch.float64)
    h = p.capture(t, circle_segments=48)
    for gap in (1e-8, 5e-9, 0., -5e-9):
        moved = t.detach().clone()
        moved[3] = contact-gap
        got = t.new_tensor(p.capture(moved, circle_segments=48).plate_moments())
        torch.testing.assert_close(got, reference(moved, 0., True), atol=1e-9, rtol=1e-10)
    # An opening this narrow hardly changes the volume.
    moved[3] = contact+5e-7
    got = t.new_tensor(p.capture(moved, circle_segments=48).plate_moments())
    torch.testing.assert_close(got, reference(moved, 0., True), atol=1e-7, rtol=1e-9)

    # A transverse exit also needs a fresh construction, regardless of
    # which continuous measurement the caller wants from the old handle.
    for penetration in (1e-4, .1):
        moved = t.clone()
        moved[3] = contact+penetration
        with pytest.raises(dc.SolidGradError, match="capture theta differs"):
            p.plate_moments(moved, circle_segments=48, pre_captured=h)
        with pytest.raises(dc.SolidGradError, match="capture theta differs"):
            p.plate_inertia(moved, circle_segments=48, pre_captured=h, shared_reverse=True)

    # Failed trials must leave the original capture and its derivatives usable.
    m = p.plate_moments(t, circle_segments=48, pre_captured=h)
    ref = reference(t, 0., True)
    torch.testing.assert_close(m, ref, atol=1e-9, rtol=1e-11)
    grad, = torch.autograd.grad(m[1], t)
    expected, = torch.autograd.grad(ref[1], t)
    torch.testing.assert_close(grad, expected, atol=1e-8, rtol=1e-10)


@pytest.mark.parametrize("split", [False, True])
@pytest.mark.parametrize("place_sketch", [False, True])
@pytest.mark.parametrize("angle,penetration", [(0., .1), (0., .0001), (25., .0001)])
def test_slot_exits_stock_on_the_circular_end(split, place_sketch, angle, penetration):
    # At 25 degrees the two exits lie on the same arc even in the
    # split sketch. At zero degrees the split lies between them.
    shift = 10. - 1.5 - 2.5 * math.cos(math.radians(angle)) + penetration
    p = profile(0., split, True, angle=angle, shift=shift, tilt=0., place_sketch=place_sketch)
    t = p.initial_theta(dtype=torch.float64)
    r, span, turn, x, _ = t
    d = 10. - x - span / 2 * turn.deg2rad().cos()
    b = ((r-d)*(r+d)).sqrt()
    segment = r*r*torch.atan2(b, d) - d*b
    expected = 3000. - 10. * (math.pi*r*r + 2*r*span - segment)
    rate, = torch.autograd.grad(expected, t)
    w = t.new_tensor([.3, -.7, .4, -.2, .8, -.5])
    for n in (48, 128):
        h = p.capture(t, circle_segments=n)
        v = p.plate_moments(t, circle_segments=n, pre_captured=h)[0]
        torch.testing.assert_close(v, expected, atol=1e-9, rtol=0.)
        grad, = torch.autograd.grad(v, t)
        torch.testing.assert_close(grad, rate, atol=1e-8, rtol=1e-10)
        y = p.plate_inertia(t, circle_segments=n, pre_captured=h, shared_reverse=True)
        shared, = torch.autograd.grad(w @ y, t)
        columns = t.new_tensor(h.plate_inertia_jacobian())
        torch.testing.assert_close(shared, columns @ w, atol=1e-8, rtol=1e-10)
        assert h.analytical_seeding_stats()["local_probe_steps"] == 0


@pytest.mark.parametrize("place_sketch", [False, True])
@pytest.mark.parametrize("penetration", [.0001, .1])
def test_transverse_exit_crosses_redundant_junction(place_sketch, penetration):
    d = 1.5 - penetration
    angle = math.degrees(math.acos(d / 1.5))
    shift = 10. - d - 2.5 * math.cos(math.radians(angle))
    whole, split = [
        profile(0., flag, True, angle=angle, shift=shift, tilt=0., place_sketch=place_sketch)
        for flag in (False, True)
    ]
    t = split.initial_theta(dtype=torch.float64)
    w = [.3, -.7, .4, -.2, .8, -.5]
    center = split.capture(t, circle_segments=48)
    for delta in [-5e-7, 0., 5e-7]:
        x = t.detach().clone()
        x[3] += delta
        x.requires_grad_()
        h = split.capture(x, circle_segments=48)
        ref = whole.capture(x, circle_segments=48)
        assert center.same_mesh_layout(h)
        assert h.plate_moments() == pytest.approx(ref.plate_moments(), abs=1e-8, rel=1e-10)
        assert h.plate_inertia() == pytest.approx(ref.plate_inertia(), abs=1e-8, rel=1e-10)
        columns = x.new_tensor(ref.plate_inertia_jacobian())
        grad = x.new_tensor(h.plate_inertia_pullback(w))
        torch.testing.assert_close(grad, columns @ x.new_tensor(w), atol=1e-8, rtol=1e-10)
        assert h.analytical_seeding_stats()["local_probe_steps"] == 0


def test_coincident_arcs_with_different_center_motion():
    m = dc.Model()
    v = m.param("offset", 0.)
    # The lower quarter is fixed. The upper center shifts right as
    # its radius shrinks. Both quarters keep the common endpoint.
    tool = (m.sketch().move_to(-3., -1.).line_to(3., -1.)
            .arc_to(4., 0., center=(3., 0.)).arc_to(3.+v, 1.-v, center=(3.+v, 0.))
            .line_to(-3., 1.-v).arc_to(-3., -1., center=(-3., -v/2))
            .extrude(12.).rotate(0., 0., math.degrees(math.acos(.9)))
            .translate(16.4, 7.5, -1.))
    p = m.compile(m.cube(20., 15., 10.) - tool)
    x = p.initial_theta(dtype=torch.float64)
    h = p.capture(x, circle_segments=48)

    def moments(offset):
        return x.new_tensor(p.capture([offset], circle_segments=48).plate_moments())

    # The arcs share a cylinder at zero only, so they stay two walls.
    step = 1e-4
    rate = (moments(step)-moments(-step))/(2.*step)
    torch.testing.assert_close(x.new_tensor(h.plate_moments_jacobian())[0], rate, atol=1e-5, rtol=1e-7)

    def vectors(data):
        return torch.frombuffer(bytearray(data), dtype=x.dtype)

    speed = vectors(h.forward_velocities_bytes(0))
    ends = [vectors(p.capture([k], circle_segments=48).vertices_f64_bytes()) for k in (step, -step)]
    torch.testing.assert_close((ends[0]-ends[1])/(2.*step), speed, atol=1e-6, rtol=0.)


def test_slot_replay_matches_a_new_capture():
    m = dc.Model()
    r = m.param("radius", 0.9511112787280088)
    a = m.param("span", 4.124218626450017) / 2
    angle = m.param("angle", 88.94863714969087)
    offset = m.param("offset", 4.48728668920853)
    tilt = m.param("tilt", 2.885907081433718)
    cutter = (m.sketch().move_to(-a, -r).line_to(a, -r)
              .arc_to(a+r, 0., center=(a, 0.)).arc_to(a, r, center=(a, 0.))
              .line_to(-a, r).arc_to(-a-r, 0., center=(-a, 0.))
              .arc_to(-a, -r, center=(-a, 0.)).extrude(12.)
              .rotate(0., 0., angle).translate(10., 7.5+offset, -1.))
    p = m.compile((m.cube(20., 15., 10.) - cutter).rotate(tilt, -23., 37.))
    t = p.initial_theta(dtype=torch.float64)
    u = t.detach().clone()
    u[2:] = u.new_tensor([88.92590117405624, 4.487301865944961, 2.905907081433718])
    u.requires_grad_()
    h = p.capture(t, circle_segments=48)
    fresh = p.capture(u, circle_segments=48)
    assert h.same_mesh_layout(fresh)
    for old, new in [(h.evaluate_frozen_f64_bytes, fresh.vertices_f64_bytes),
                     (h.evaluate_frozen_normals_f64_bytes, fresh.corner_normals_f64_bytes)]:
        a, b = [torch.frombuffer(bytearray(raw), dtype=t.dtype) for raw in (old(u.tolist()), new())]
        torch.testing.assert_close(a, b, atol=1e-9, rtol=0.)
    with pytest.raises(dc.SolidGradError, match="capture theta differs"):
        p.plate_moments(u, circle_segments=48, pre_captured=h)
    assert fresh.plate_moments()[0] == pytest.approx(h.plate_moments()[0], abs=1e-9, rel=0.)
    assert torch.isfinite(u.new_tensor(fresh.plate_inertia_jacobian())).all()


@pytest.mark.parametrize("split,place_sketch", [(False, True), (True, False)])
@pytest.mark.parametrize("angle,k", [(25., .5), (-25., -.5), (25., -1.25)])
def test_trimmed_slot_lines_transfer_endpoint_loads(split, place_sketch, angle, k):
    a = math.radians(angle)
    shift = 10. - k * 1.5 * abs(math.sin(a)) - 2.5 * math.cos(a)
    p = profile(0., split, True, angle=angle, shift=shift, tilt=13., place_sketch=place_sketch)
    t = p.initial_theta(dtype=torch.float64)
    r, span, turn, x, _ = t
    h = p.capture(t, circle_segments=48)
    v = p.plate_moments(t, circle_segments=48, pre_captured=h)[0]
    grad, = torch.autograd.grad(v, t)
    c, s = turn.deg2rad().cos(), turn.deg2rad().sin()
    # Flux through x = 20 equals the exposed width times the stock depth.
    if k < -1:
        area = math.pi * r**2 / 2 + 2 * r * (span / 2 + (10 - x) / c)
        expected = 3000 - 10 * area
        rate, = torch.autograd.grad(expected, t)
        torch.testing.assert_close(v, expected, atol=1e-9, rtol=0.)
        torch.testing.assert_close(grad, rate, atol=1e-9, rtol=0.)
    else:
        gap = 10 - x - span * c / 2
        width = (r**2 - gap**2).sqrt() + (r - gap * s.abs()) / c
        torch.testing.assert_close(grad[3], 10 * width, atol=1e-9, rtol=0.)
    weights = t.new_tensor([.3, -.7, .4, -.2, .8, -.5])
    y = p.plate_inertia(t, circle_segments=48, pre_captured=h, shared_reverse=True)
    shared, = torch.autograd.grad(weights @ y, t)
    expected = t.new_tensor(h.plate_inertia_jacobian()) @ weights
    torch.testing.assert_close(shared, expected, atol=1e-8, rtol=1e-10)


@pytest.mark.parametrize("split,place_sketch", [(False, False), (True, True)])
@pytest.mark.parametrize("angle,k", [(25., 1.), (-25., -1.)])
def test_rates_where_a_line_joins_an_arc_on_the_wall(split, place_sketch, angle, k):
    a = math.radians(angle)
    shift = 10. - k * 1.5 * abs(math.sin(a)) - 2.5 * math.cos(a)
    p = profile(0., split, True, angle=angle, shift=shift, tilt=0., place_sketch=place_sketch)
    t = p.initial_theta(dtype=torch.float64)
    h = p.capture(t, circle_segments=48)

    def vectors(data):
        return torch.frombuffer(bytearray(data), dtype=t.dtype).reshape(-1, 3)

    # The line and the arc have one tangent, so the corner on the wall has a
    # rate although the faces differ on either side.
    v, speed = vectors(h.vertices_f64_bytes()), vectors(h.forward_velocities_bytes(3))
    mouth = ((v[:, 0]-20.).abs() < 1e-9) & (v[:, 1] > .1) & (v[:, 1] < 14.9)
    assert mouth.sum() == 4
    step = 1e-4
    for d in (step, -step):
        moved = t.detach().clone()
        moved[3] += d
        fresh = p.capture(moved, circle_segments=48)
        gaps = torch.cdist(v[mouth]+d*speed[mouth], vectors(fresh.vertices_f64_bytes()),
                           compute_mode="donot_use_mm_for_euclid_dist").min(1).values
        assert gaps.max() < step**2

    # At the two transitions the mouth spans a circular chord or the
    # perpendicular width between the lines projected onto the wall.
    width = 3. * math.cos(a) if k > 0. else 3. / math.cos(a)
    mass = p.plate_moments(t, circle_segments=48, pre_captured=h)[0]
    grad, = torch.autograd.grad(mass, t)
    assert grad[3].item() == pytest.approx(10. * width, abs=1e-9)
    w = t.new_tensor([.3, -.7, .4, -.2, .8, -.5])
    y = p.plate_inertia(t, circle_segments=48, pre_captured=h, shared_reverse=True)
    shared, = torch.autograd.grad(w @ y, t)
    torch.testing.assert_close(shared, t.new_tensor(h.plate_inertia_jacobian()) @ w,
                               atol=1e-8, rtol=1e-10)
