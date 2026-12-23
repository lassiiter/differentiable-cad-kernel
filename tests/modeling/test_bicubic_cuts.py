"""Cuts through a block with a freeform top."""

import math

import numpy as np
import pytest
import torch

import solidgrad as dc
from tests.occt import assert_same
from tests.shapes import check


def sample(program):
    t = program.initial_theta(dtype=torch.float64, requires_grad=True)
    v, _, n, _, _, meta = program.forward_with_normals(
        t, circle_segments=24, mesh_dtype=t.dtype, retain_handle=True)
    return t, v, n, meta.handle


def vectors(data):
    return torch.from_numpy(np.frombuffer(data, np.float64).reshape(-1, 3).copy())


@pytest.mark.parametrize("bore", [False, True])
def test_common_rotation_before_cut_carries_rims_and_normals(bore):
    m = dc.Model()
    angle = m.param("pose", 25.)
    stock = m.bicubic_block(12, 10, 8, [2., 1., -1., 2.])
    tool = (m.cylinder(2., 30).translate(6., 5., -5.) if bore
            else m.cube(4., 4., 30).translate(4., 3., -5.))
    cut = stock.rotate(0, 0, angle).difference(tool.rotate(0, 0, angle))
    t, v, n, handle = sample(m.compile(cut))

    def velocity(points):
        axis = points.new_tensor([0., 0., math.pi/180])
        return torch.cross(axis.expand_as(points), points, dim=1)

    dv = vectors(handle.forward_velocities_bytes(0, 1e-4))
    torch.testing.assert_close(dv, velocity(v), atol=1e-10, rtol=0.)
    for u in (v, n):
        w = velocity(u).detach()
        g, = torch.autograd.grad((w*u).sum(), t, retain_graph=True)
        torch.testing.assert_close(g[0], w.square().sum(), atol=1e-9, rtol=0.)


def test_spinning_a_round_tool_changes_nothing():
    m = dc.Model()
    spin = m.param("spin", 17.)
    stock = m.bicubic_block(12, 10, 8, [2.]*4)
    tool = m.cylinder(2., 30).rotate(0, 0, spin).translate(6., 5., -5.)
    base = check(m.compile(stock.difference(tool)), [17.], step=1e-4)
    # The points of the rim go round with the tool. The part stays as it is.
    assert abs(vectors(base.forward_velocities_bytes(0)))[:, 2].max() < .01
    assert base.plate_moments_jacobian()[0] == pytest.approx([0.]*4, abs=1e-9)


def test_square_rim_normals_follow_the_moving_trim():
    m = dc.Model()
    r = m.param("half_width", 2.)
    stock = m.bicubic_block(12, 10, 8, [2.]*4)
    tool = m.cube(2*r, 2*r, 30).translate(6-r, 5-r, -5.)
    p = m.compile(stock.difference(tool))
    t, _, n, handle = sample(p)
    h = 1e-5
    probes = t.detach()+h, t.detach()-h
    a, b = (p.forward_with_normals(
        u, circle_segments=24, mesh_dtype=u.dtype)[2] for u in probes)
    fresh = (a-b)/(2*h)
    c, d = (vectors(handle.evaluate_frozen_normals_f64_bytes(u.tolist())) for u in probes)
    assert fresh.abs().max() > .05
    torch.testing.assert_close((c-d)/(2*h), fresh, atol=1e-8, rtol=0.)
    g, = torch.autograd.grad((n*fresh).sum(), t)
    torch.testing.assert_close(g[0], fresh.square().sum(), atol=1e-8, rtol=0.)


@pytest.mark.parametrize("bore", [False, True])
@pytest.mark.parametrize("tilt", [0., 7.])
def test_cutter_tilting_against_the_stock(bore, tilt):
    m = dc.Model()
    angle = m.param("tilt", tilt)
    stock = m.bicubic_block(12, 10, 8, [2.]*4)
    tool = (m.cylinder(2., 30).rotate(angle, 0, 0).translate(6., 5., -5.) if bore
            else m.cube(4., 4., 30).rotate(0, 0, angle).translate(4., 3., -5.))
    check(m.compile(stock.difference(tool)), [tilt], step=1e-4, mesh=.02)


@pytest.mark.parametrize("bore", [False, True])
def test_cutter_ending_inside_the_roof(bore):
    m = dc.Model()
    height = m.param("height", 13.)
    stock = m.bicubic_block(12, 10, 8, [2.]*4)
    tool = (m.cylinder(2., height).translate(6., 5., -5.) if bore
            else m.cube(4., 4., height).translate(4., 3., -5.))
    base = check(m.compile(stock.difference(tool)), [13.])
    area = 4*math.pi if bore else 16.
    volume = 12*10*(8+4*2/16)-8*area
    assert base.plate_moments()[0] == pytest.approx(volume, rel=1e-9)
    assert base.plate_moments_jacobian()[0][0] == pytest.approx(-area, rel=1e-9)


@pytest.mark.parametrize("bore", [False, True])
def test_steep_cut_shares_moving_outer_edges(bore):
    m = dc.Model()
    sx = m.param("width", 5.)
    stock = m.bicubic_block(sx, 11., 29., [-12., 19., 18., -11.])
    tool = (m.cylinder(1., 60.).translate(sx/2, 5.5, -5.) if bore
            else m.cube(2., 2., 60.).translate(sx/2-1, 4.5, -5.))
    p = m.compile(stock.difference(tool))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, n, attr, _, meta = p.forward_with_normals(
        t, circle_segments=24, mesh_dtype=t.dtype, retain_handle=True)
    a, b, c = v[f.long()].unbind(1)
    tri = torch.cross(b-a, c-a, dim=1)
    assert ((tri[:, None]*n[attr.long()]).sum(-1) > 0.).all()

    # Both incident faces must use the same material station. At y=0
    # its velocity with respect to width is (u, 0, 0).
    side = (v[:, 1].abs() < 1e-10) & ((v[:, 2]-29.).abs() < 1e-10)
    assert side.sum() >= 2
    velocity = vectors(meta.handle.forward_velocities_bytes(0, 1e-6))
    expected = torch.zeros_like(velocity[side])
    expected[:, 0] = v[side, 0].detach()/5
    torch.testing.assert_close(velocity[side], expected, atol=1e-10, rtol=0.)
    g, = torch.autograd.grad(v[side, 0].sum(), t)
    assert abs(g.item()-expected[:, 0].sum()) < 1e-9


@pytest.mark.parametrize("bore", [False, True])
def test_narrow_clearance_keeps_wall_and_moving_rim_separate(bore):
    m = dc.Model()
    cx = m.param("cx", 10. - 3e-5)
    stock = m.bicubic_block(12, 10, 8, [2.]*4)
    tool = (m.cylinder(2., 30).translate(cx, 5., -5.) if bore
            else m.cube(4., 4., 30).translate(cx-2, 3., -5.))
    p = m.compile(stock.difference(tool))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def evaluate(u):
        v, f, _, _, _, meta = p.forward_with_normals(
            u, circle_segments=24, mesh_dtype=t.dtype, retain_handle=True)
        return v, f, meta.handle

    v, f, handle = evaluate(t)
    h = 1e-5
    a, fa, _ = evaluate(t.detach()+h)
    b, fb, _ = evaluate(t.detach()-h)
    assert torch.equal(f, fa) and torch.equal(f, fb)
    dv = vectors(handle.forward_velocities_bytes(0, 1e-4))
    torch.testing.assert_close(dv, (a-b)/(2*h), atol=1e-7, rtol=0.)
    wall = (v[:, 0]-12).abs() < 1e-10
    rim = (v[:, 0]-t[0]-2).abs() < 1e-10
    assert wall.sum() >= 2 and rim.sum() >= 2
    assert dv[wall].abs().max() < 1e-10
    assert (dv[rim, 0]-1).abs().max() < 1e-10
    g, = torch.autograd.grad(v[rim, 0].mean()-v[wall, 0].mean(), t)
    assert abs(g[0]-1.) < 1e-10


@pytest.mark.parametrize("bore", [False, True])
@pytest.mark.parametrize("width", [12., 30.])
def test_frozen_opening_replay_near_contact(bore, width):
    m = dc.Model()
    start = width-2.-3.1e-5
    cx = m.param("cx", start)
    stock = m.bicubic_block(width, 10, 8, [2.]*4)
    tool = (m.cylinder(2., 30).translate(cx, 5., -5.) if bore
            else m.cube(4., 4., 30).translate(cx-2, 3., -5.))
    program = m.compile(stock.difference(tool).rotate(25., 0., -30.))
    base = check(program, [start], step=1e-5)
    # Past the wall the hole is a notch.
    with pytest.raises(dc.TopologyChangedError):
        base.evaluate_frozen_f64_bytes([width-1.99])


@pytest.mark.parametrize("reverse", [False, True])
def test_separated_square_cuts_keep_both_size_gradients(reverse):
    m = dc.Model()
    h = m.param("h", 8.)
    r, s = m.param("r", 1.5), m.param("s", 1.25)
    cx = m.param("cx", 9.)
    stock = m.bicubic_block(12, 10, h, [0.]*4)
    tools = [m.cube(2*a, 2*a, 30).translate(x-a, 5-a, -5) for x, a in ((3., r), (cx, s))]
    for tool in reversed(tools) if reverse else tools:
        stock = stock.difference(tool)
    p = m.compile(stock)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=24, mesh_dtype=t.dtype, retain_handle=True)
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b-a, c-a, dim=1)).sum()/6
    grad, = torch.autograd.grad(volume, t)
    assert volume.item() == pytest.approx(838.)
    torch.testing.assert_close(grad, t.new_tensor([104.75, -96., -80., 0.]), rtol=0., atol=1e-9)
    for fn in (meta.handle.evaluate_frozen_f64_bytes, meta.handle.evaluate_frozen_normals_f64_bytes):
        # From 5.75 on both cuts open into one.
        for x in (5.75, 5.5):
            with pytest.raises(dc.TopologyChangedError):
                fn([8., 1.5, 1.25, x])


def test_tight_curved_web(tmp_path):
    m = dc.Model()
    stock = m.bicubic_block(12, 10, m.param("height", 8.), [2.]*4)
    for cx, r in ((3., 1.5), (5.75002, 1.25)):
        stock = stock.difference(m.cube(2*r, 2*r, 30).translate(cx-r, 5-r, -5))
    p = m.compile(stock)
    assert p.export_step([8.], tmp_path/"web.step").is_file()
    check(p, [8.])


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("vertical", [False, True])
def test_square_and_disk_preserve_both_openings(reverse, vertical):
    m = dc.Model()
    r = m.param("radius", 1.1)
    s = m.param("half_width", 1.25)
    shift = m.param("shift", 0.)
    stock = m.bicubic_block(12, 10, 8., [0.]*4)
    x, y = (6., 2.5) if vertical else (3., 5.)
    a, b = (6., 7.5+shift) if vertical else (9.+shift, 5.)
    tools = [m.cylinder(r, 30).translate(x, y, -5),
             m.cube(2*s, 2*s, 30).translate(a-s, b-s, -5)]
    for tool in reversed(tools) if reverse else tools:
        stock = stock.difference(tool)
    p = m.compile(stock.rotate(17., 0., 31.))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, n, attr, _, meta = p.forward_with_normals(
        t, circle_segments=24, mesh_dtype=t.dtype, retain_handle=True)
    u, w, z = v[f.long()].unbind(1)
    tri = torch.cross(w-u, z-u, dim=1)
    assert ((tri[:, None]*n[attr.long()]).sum(-1) > 0).all()
    volume = (u*tri).sum()/6
    exact = meta.handle.plate_moments()[0]
    assert volume.item() == pytest.approx(exact, rel=.01)
    assert exact == pytest.approx(8*(120-math.pi*1.1**2-4*1.25**2), rel=1e-10)
    rates = t.new_tensor(meta.handle.plate_moments_jacobian())[:, 0]
    torch.testing.assert_close(rates, t.new_tensor([-16*math.pi*1.1, -80., 0.]), rtol=1e-9, atol=1e-9)
    contact = 1.1+1.25-(5. if vertical else 6.)
    touching = p.capture([1.1, 1.25, contact]).plate_moments()[0]
    assert touching == pytest.approx(exact, rel=1e-10)
    for fn in (meta.handle.evaluate_frozen_f64_bytes, meta.handle.evaluate_frozen_normals_f64_bytes):
        with pytest.raises(dc.TopologyChangedError):
            fn([1.1, 1.25, contact])


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("direction", ["vertical", "horizontal", "rising", "falling"])
def test_two_bores_preserve_radius_and_center_gradients(reverse, direction):
    m = dc.Model()
    radii = m.param("left", 1.25), m.param("right", 1.5)
    diagonal = direction in ("rising", "falling")
    d = m.param("separation", 2.85 if diagonal else 5.)
    stock = m.bicubic_block(12, 10, 8, [0.]*4)
    if diagonal:
        delta = d * math.sqrt(.5)
        sign = 1 if direction == "rising" else -1
        centers = [(5., 5.-sign), (5.+delta, 5.-sign+sign*delta)]
    elif direction == "vertical":
        centers = [(6., 2.5), (6., 2.5+d)]
    else:
        centers = [(3., 5.), (3.+d, 5.)]
    for i in ((1, 0) if reverse else (0, 1)):
        stock = stock.difference(m.cylinder(radii[i], 30).translate(*centers[i], -5))
    p = m.compile(stock.rotate(23., -5., 17.))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, n, attr, _, meta = p.forward_with_normals(
        t, circle_segments=24, mesh_dtype=t.dtype, retain_handle=True)
    u, w, z = v[f.long()].unbind(1)
    tri = torch.cross(w-u, z-u, dim=1)
    assert ((tri[:, None]*n[attr.long()]).sum(-1) > 0).all()
    volume = (u*tri).sum()/6
    exact = meta.handle.plate_moments()[0]
    assert volume.item() == pytest.approx(exact, rel=.01)
    assert exact == pytest.approx(8*(120-math.pi*(1.25**2+1.5**2)), rel=1e-10)
    rates = t.new_tensor(meta.handle.plate_moments_jacobian())[:, 0]
    torch.testing.assert_close(rates, t.new_tensor([-20*math.pi, -24*math.pi, 0.]), rtol=1e-9, atol=1e-9)
    touching = p.capture([1.25, 1.5, 2.75]).plate_moments()[0]
    assert touching == pytest.approx(exact, rel=1e-10)
    for fn in (meta.handle.evaluate_frozen_f64_bytes, meta.handle.evaluate_frozen_normals_f64_bytes):
        with pytest.raises(dc.TopologyChangedError):
            fn([1.25, 1.5, 2.75])
        with pytest.raises(dc.TopologyChangedError):
            fn([1.25, 1.5, 2.5])


@pytest.mark.parametrize("angle, gap", [(15., .1), (45., .00002), (60., .001), (75., .1)])
@pytest.mark.parametrize("reverse", [False, True])
def test_unequal_bores_share_every_edge(angle, gap, reverse):
    m = dc.Model()
    stock = m.bicubic_block(12, 10, m.param("height", 8.), [2.]*4)
    theta = math.radians(angle)
    x = (2.6+gap)*math.cos(theta)/2
    y = (2.6+gap)*math.sin(theta)/2
    tools = [(2., 6.-x, 5.-y), (.6, 6.+x, 5.+y)]
    for radius, cx, cy in reversed(tools) if reverse else tools:
        stock = stock.difference(m.cylinder(radius, 30).translate(cx, cy, -5))
    p = m.compile(stock.rotate(24., 0., 0.).rotate(0., 0., -37.))
    for n in (24, 48):
        check(p, [8.], segments=n)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("angle, gap", [(30., .001), (45., .0003), (-45., .0006)])
def test_narrow_bore_station_replay_and_invalid_edits(reverse, angle, gap):
    m = dc.Model()
    h = m.param("height", 8.)
    r = m.param("first_radius", 2.)
    z = m.param("rotation", -37.)
    stock = m.bicubic_block(12, 10, h, [2.]*4)
    t = math.radians(angle)
    x = (2.6+gap)*math.cos(t)/2
    y = (2.6+gap)*math.sin(t)/2
    tools = [(r, 6.-x, 5.-y), (.6, 6.+x, 5.+y)]
    for radius, cx, cy in reversed(tools) if reverse else tools:
        stock = stock.difference(m.cylinder(radius, 30).translate(cx, cy, -5))
    p = m.compile(stock.rotate(24., 0., 0.).rotate(0., 0., z))
    base = check(p, [8., 2., -37.])
    for fn in (base.evaluate_frozen_f64_bytes, base.evaluate_frozen_normals_f64_bytes):
        with pytest.raises(dc.TopologyChangedError):
            fn([8., 2.+gap+.1, -37.])
        with pytest.raises(dc.CadBuildError, match="positive"):
            fn([-1., 2., -37.])


def test_close_square_rims():
    m = dc.Model()
    stock = m.bicubic_block(12., 10., m.param("h", 8.), [0.]*4)
    for x in (2., 4.0003):
        stock = stock.difference(m.cube(2., 2., 30.).translate(x, 4., -5.))
    check(m.compile(stock), [8.])


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("r1, r2, gap", [
    (1.97365545, .65844188, .000203888),
    (2.07143031, .61386807, .000360570),
    (2., 38.5/64, .0005),
])
def test_close_bore_diagonals_keep_orientation_and_pose(r1, r2, gap, reverse):
    m = dc.Model()
    radii = [m.param("large", r1), m.param("small", r2)]
    z = m.param("rotation", -37.)
    stock = m.bicubic_block(12., 10., 8., [2.]*4)
    angle = math.radians(45.)
    x = (r1+r2+gap)*math.cos(angle)/2
    y = (r1+r2+gap)*math.sin(angle)/2
    for i in ((1, 0) if reverse else (0, 1)):
        sign = 2*i-1
        stock = stock.difference(m.cylinder(radii[i], 30.).translate(6.+sign*x, 5.+sign*y, -5.))
    check(m.compile(stock.rotate(24., 0., 0.).rotate(0., 0., z)), [r1, r2, -37.])


@pytest.mark.parametrize("rows", [1, 2, 4])
def test_single_bore_wall_motion_at_zero_lift(rows):
    m = dc.Model()
    lift = m.param("lift", 0.)
    stock = m.bicubic_block(12., 10., 8., [0., lift, 0., 0.])
    tool = m.cylinder(1.8, 30.).translate(6.1, 4.8, -5.)
    check(m.compile(stock.difference(tool).rotate(24., 0., 0.).rotate(0., 0., -37.)), [0.], rows=rows)


@pytest.mark.parametrize("order", [(0, 1, 2), (2, 0, 1), (1, 2, 0)])
def test_three_circular_walls_keep_separate_derivatives_and_seams(order):
    m = dc.Model()
    radii = [m.param(f"r{i}", r) for i, r in enumerate([1., 1.25, 1.5])]
    spin = m.param("spin", 13.)
    centers = [(3., 3.), (6., 7.), (9., 3.)]
    stock = m.bicubic_block(12., 10., 8., [0.]*4)
    for i in order:
        tool = m.cylinder(radii[i], 30.).rotate(0., 0., spin*(i+1)).translate(*centers[i], -5.)
        stock = stock.difference(tool)
    base = check(m.compile(stock.rotate(21., 0., -14.)), [1., 1.25, 1.5, 13.])
    assert [row[0] for row in base.plate_moments_jacobian()] == pytest.approx(
        [-16*math.pi, -20*math.pi, -24*math.pi, 0.], rel=1e-9, abs=1e-9)


@pytest.mark.parametrize("center", [(3., 6.), (6., 7.), (10.5, 3.)])
def test_third_bore_touching_a_wall(center):
    """A bore can touch a wall or another bore, or be a little larger or smaller."""
    m = dc.Model()
    stock = m.bicubic_block(12., 10., 8., [2.]*4)
    r = m.param("radius", 1.5)
    for x, y in [(3., 3.), (9., 7.), center]:
        stock = stock.difference(m.cylinder(r, 30.).translate(x, y, -5.))
    p = m.compile(stock)

    def volume(*centers):
        part = m.bicubic_block(12., 10., 8., [2.]*4)
        for x, y in centers:
            part = part.difference(m.cylinder(r, 30.).translate(x, y, -5.))
        return m.compile(part).capture([1.5]).plate_moments()[0]

    # Each bore takes away what it does alone.
    alone = [volume(x) for x in ((3., 3.), (9., 7.), center)]
    whole = sum(alone)-2.*volume()
    assert p.capture([1.5]).plate_moments()[0] == pytest.approx(whole, rel=1e-10)
    assert check(p, [1.49]).signature != check(p, [1.51]).signature


def test_overlapping_bores(tmp_path):
    m = dc.Model()
    centers = [(3., 3.), (9., 7.), (4.4, 4.2)]
    stock = m.bicubic_block(12., 10., 8., [0.]*4)
    for x, y in centers:
        stock = stock.difference(m.cylinder(1.5, 30.).translate(x, y, -5.))

    def reference(cq):
        box = cq.Workplane().box(12., 10., 8., centered=False)
        for x, y in centers:
            box = box.cut(cq.Workplane().center(x, y).circle(1.5).extrude(30.))
        return box

    assert_same(m.compile(stock), [], reference, tmp_path/"part.step")


@pytest.mark.parametrize("center", [(5.2, 5.2), (6.00002, 3.), (6.01, 3.), (5.6, 4.8)])
def test_third_bore_near_a_neighbor_preserves_positive_triangles(center):
    m = dc.Model()
    stock = m.bicubic_block(12., 10., 8., [2.]*4)
    r = m.param("radius", 1.5)
    for x, y in [(3., 3.), (9., 7.), center]:
        stock = stock.difference(m.cylinder(r, 30.).translate(x, y, -5.))
    p = m.compile(stock)
    for count in (24, 48):
        check(p, [1.5], segments=count)


@pytest.mark.parametrize("axis", [0, 1])
@pytest.mark.parametrize("reverse", [False, True])
def test_thin_web_tracks_both_walls_in_position_and_normal_replay(axis, reverse):
    m = dc.Model()
    part = m.bicubic_block(12., 10., 8., [2.]*4)
    near = [3., 3., m.param("lower_radius", 1.5)]
    far = [3., 3., m.param("upper_radius", 1.5)]
    far[axis] = m.param("upper_center", 6.00002)
    tools = [near, (9., 7., 1.5), far]
    for x, y, r in (reversed(tools) if reverse else tools):
        part = part.difference(m.cylinder(r, 30.).translate(x, y, -5.))
    base = check(m.compile(part), [1.5, 1.5, 6.00002])
    with pytest.raises(dc.TopologyChangedError):
        base.evaluate_frozen_f64_bytes([1.5, 1.5, 5.99])


def test_narrow_divider_keeps_a_safe_diagonal_when_web_shrinks():
    m = dc.Model()
    p = m.bicubic_block(12., 10., 8., [2.]*4)
    x = m.param("center", 6.083970244905388)
    for a, b in [(3.08276074205612, 3.), (9., 7.), (x, 3.)]:
        p = p.difference(m.cylinder(1.5, 30.).translate(a, b, -5.))
    check(m.compile(p), [6.083970244905388], segments=48)


@pytest.mark.parametrize("y,other,count", [
    (3.049575461157283, 6.049614360757472, 48),
    (2.9334704295886604, 5.933555107120544, 24),
    (3.044348843034183, 6.044380786701469, 48),
])
def test_facing_rims_keep_correspondence_across_tiny_edits(y, other, count):
    m = dc.Model()
    stock = m.bicubic_block(12., 10., 8., [2.]*4)
    tool = (m.param("x", 3.), m.param("y", other), m.param("r", 1.5))
    for x, b, r in [(3., y, 1.5), (9., 7., 1.5), tool]:
        stock = stock.difference(m.cylinder(r, 30.).translate(x, b, -5.))
    check(m.compile(stock), [3., other, 1.5], segments=count)


def test_aligned_rims_keep_outer_strip_at_nearly_equal_diagonal_lengths():
    m = dc.Model()
    stock = m.bicubic_block(12., 10., 8., [2.]*4)
    x = m.param("x", 6.000136258413812)
    for a, b in [(3., 3.), (9., 7.), (x, 3.)]:
        stock = stock.difference(m.cylinder(1.5, 30.).translate(a, b, -5.))
    check(m.compile(stock), [6.000136258413812], segments=48)
