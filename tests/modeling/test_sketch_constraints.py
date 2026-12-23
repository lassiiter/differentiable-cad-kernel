"""Sketches solved from constraints, against closed forms and rebuilds."""

import math
import random

import pytest
import torch

import solidgrad as sg


def tensor(*values):
    return torch.tensor(values, dtype=torch.float64, requires_grad=True)


def compiled(m, s, points, depth=1.0):
    """A program that needs the solution of `s`, whatever its shape."""
    probe = sum((abs(c) for p in points for c in p), sg.as_expr(1.0))
    return m.compile(m.cube(1.0 + probe * 1e-3, 1.0, depth))


def rates(program, theta, exprs):
    """Values and their derivatives, checked against fresh solutions."""
    x = tensor(*theta)
    out = program.values(x, exprs)
    jac = torch.autograd.functional.jacobian(lambda t: program.values(t, exprs), x)
    for k in range(len(theta)):

        def slope(h):
            up, down = list(theta), list(theta)
            up[k] += h
            down[k] -= h
            return (program.values(tensor(*up), exprs) - program.values(tensor(*down), exprs)) / (2 * h)

        # Two steps together cancel the error that grows with the square of one.
        # Points that move fast do so near where solutions vanish, so look closer.
        h = 4e-6 * max(1.0, abs(theta[k])) / max(1.0, float(jac[:, k].abs().max()))
        found = (4 * slope(h / 2) - slope(h)) / 3
        assert torch.allclose(jac[:, k], found, rtol=1e-6, atol=1e-6), (k, jac[:, k], found)
    return out.detach(), jac


def test_drawn_box_becomes_the_exact_block():
    m = sg.Model()
    w, h = m.param("w", 12.0), m.param("h", 7.0)
    s = m.constraints()
    a = s.point(0.4, -0.3)
    b, c, d = s.point(10.0, 0.5), s.point(11.0, 6.0), s.point(-1.0, 5.0)
    ab, bc, cd, da = s.line(a, b), s.line(b, c), s.line(c, d), s.line(d, a)
    s.coincident(a, (0.0, 0.0))
    s.horizontal(ab)
    s.parallel(ab, cd)
    s.perpendicular(ab, bc)
    s.perpendicular(cd, da)
    s.length(ab, w)
    s.length(bc, h)
    program = m.compile(m.xy().sketch().outline([ab, bc, cd, da]).extrude(3.0))
    theta = program.initial_theta()
    out = program.integrals(theta)
    assert out[0].item() == pytest.approx(12 * 7 * 3, rel=1e-13)
    out[0].backward()
    assert theta.grad.tolist() == pytest.approx([21.0, 36.0], rel=1e-12)
    assert program.freedom(theta) == [sg.Freedom(0, 0, [])]


def test_tangent_belt_around_two_circles():
    """Two lines and two arcs, all tangent: the area of an open belt."""
    m = sg.Model()
    r, q, gap = m.param("r", 3.0), m.param("q", 1.5), m.param("gap", 8.0)
    s = m.constraints()
    o, e = (0.0, 0.0), s.point(7.0, 0.4)
    a, b = s.point(0.5, -2.5), s.point(7.0, -1.0)
    c, d = s.point(7.5, 1.8), s.point(0.2, 2.6)
    low, high = s.line(a, b), s.line(c, d)
    right, left = s.arc(b, c, center=e), s.arc(d, a, center=o)
    for line in (low, high):
        s.tangent(line, right)
        s.tangent(line, left)
    s.radius(left, r)
    s.radius(right, q)
    s.horizontal(s.line(o, e))
    s.distance(o, e, gap)
    program = m.compile(m.xy().sketch().outline([low, right, high, left]).extrude(1.0))
    assert program.freedom([3.0, 1.5, 8.0])[0].free == 0

    def area(t):
        r, q, gap = t
        lean = torch.asin((r - q) / gap)
        run = torch.sqrt(gap**2 - (r - q) ** 2)
        return (r + q) * run + r**2 * (math.pi / 2 + lean) + q**2 * (math.pi / 2 - lean)

    for theta in ([3.0, 1.5, 8.0], [2.0, 2.0, 9.0], [1.0, 3.5, 5.0]):
        x, y = tensor(*theta), tensor(*theta)
        got, want = program.integrals(x)[0], area(y)
        assert got.item() == pytest.approx(want.item(), rel=1e-12)
        got.backward()
        want.backward()
        assert x.grad.tolist() == pytest.approx(y.grad.tolist(), rel=1e-10)


def test_free_parts_stay_closest_to_the_drawing():
    # A point on a circle, drawn elsewhere, lands on its own ray.
    m = sg.Model()
    x, y, r = m.param("x", 3.0), m.param("y", 4.0), m.param("r", 2.0)
    s = m.constraints()
    p = s.point(x, y)
    s.distance((0.0, 0.0), p, r)
    program = compiled(m, s, [p])
    values, jac = rates(program, [3.0, 4.0, 2.0], p)
    assert values.tolist() == pytest.approx([1.2, 1.6], rel=1e-14)
    want = [[2 * 16 / 125, -2 * 12 / 125, 0.6], [-2 * 12 / 125, 2 * 9 / 125, 0.8]]
    assert torch.allclose(jac, torch.tensor(want, dtype=torch.float64), rtol=1e-12)
    assert program.freedom([3.0, 4.0, 2.0])[0].free == 1


def test_every_constraint_holds_and_has_its_rates():
    m = sg.Model()
    u, v = m.param("u", 1.3), m.param("v", 40.0)
    p = m.constraints()
    pts = [p.point(math.cos(k) * (3 + k % 3), math.sin(k) * (3 + k % 2)) for k in range(12)]
    a, b, c = p.line(pts[0], pts[1]), p.line(pts[2], pts[3]), p.line(pts[4], pts[5])
    ring, disc = p.circle(pts[6], 1.0), p.circle((9.0, 1.0), 2.0)
    p.angle(a, b, v)
    p.equal(a, b)
    p.on(pts[7], c)
    p.on(pts[8], ring)
    p.midpoint(pts[9], a)
    p.symmetric(pts[10], pts[11], c)
    p.vertical(c)
    p.equal(ring, disc)
    p.radius(disc, u)
    p.tangent(ring, disc)
    p.tangent(c, ring)
    p.distance(pts[2], c, u * 2)
    program = compiled(m, p, pts)
    checks = [
        a.length - b.length,
        sg.degrees(sg.atan2(a.way.x * b.way.y - a.way.y * b.way.x, a.way.x * b.way.x + a.way.y * b.way.y)) - v,
        pts[7].x - c.start.x,
        sg.sqrt((pts[8].x - pts[6].x) ** 2 + (pts[8].y - pts[6].y) ** 2) - u,
        2 * pts[9].x - a.start.x - a.end.x,
        2 * pts[9].y - a.start.y - a.end.y,
        pts[10].x + pts[11].x - 2 * c.start.x,
        pts[10].y - pts[11].y,
        c.start.x - c.end.x,
        ring.radius - u,
        sg.sqrt((pts[6].x - 9.0) ** 2 + (pts[6].y - 1.0) ** 2) - 2 * u,
        abs(pts[6].x - c.start.x) - u,
        abs(pts[2].x - c.start.x) - 2 * u,
    ]
    theta = [1.3, 40.0]
    values, jac = rates(program, theta, checks)
    assert values.abs().max() < 1e-11
    assert jac.abs().max() < 1e-10
    rates(program, theta, [x for q in pts for x in q])


def test_circle_inside_another():
    m = sg.Model()
    r = m.param("r", 2.0)
    s = m.constraints()
    small = s.circle(s.point(1.0, 1.0), 0.7)
    big = s.circle((0.0, 0.0), 4.0)
    s.radius(big, 5.0)
    s.radius(small, r)
    s.tangent(big, small, inside=True)
    program = compiled(m, s, [small.center])
    values, _ = rates(program, [2.0], small.center)
    assert math.hypot(*values.tolist()) == pytest.approx(3.0, rel=1e-13)


def test_drawing_decides_between_mirror_images():
    for side in (1.0, -1.0):
        m = sg.Model()
        a, b = m.param("a", 4.0), m.param("b", 3.0)
        s = m.constraints()
        p = s.point(2.0, side)
        s.distance((0.0, 0.0), p, a)
        s.distance((5.0, 0.0), p, b)
        program = compiled(m, s, [p])
        values, _ = rates(program, [4.0, 3.0], p)
        assert values.tolist() == pytest.approx([3.2, 2.4 * side], rel=1e-13)


def test_constraints_that_repeat_others():
    m = sg.Model()
    w, again = m.param("w", 5.0), m.param("again", 5.0)
    s = m.constraints()
    pts = [s.point(0.0, 0.2), s.point(4.0, 0.0), s.point(4.4, 3.0), s.point(0.1, 3.3)]
    sides = [s.line(p, q) for p, q in zip(pts, pts[1:] + pts[:1])]
    for one, two in zip(sides, sides[1:] + sides[:1]):
        s.perpendicular(one, two)
    s.length(sides[0], w)
    program = m.compile(m.xy().sketch().outline(sides).extrude(1.0))
    found = program.freedom([5.0, 5.0])[0]
    assert (found.free, found.redundant) == (4, ["perpendicular 4"])
    theta = tensor(5.0, 5.0)
    program.integrals(theta)[0].backward()
    assert theta.grad[0] > 0

    # Two dimensions for one length can only change together.
    s.length(sides[2], again)
    program = m.compile(m.xy().sketch().outline(sides).extrude(1.0))
    assert program.integrals(tensor(5.0, 5.0))[0] > 0
    with pytest.raises(sg.DiffError, match="parameter w has no derivative"):
        program.integrals(tensor(5.0, 5.0))[0].backward()
    with pytest.raises(sg.DiffError, match="parameter w has no derivative"):
        program.values(tensor(5.0, 5.0), pts[0]).sum().backward()
    with pytest.raises(sg.CadBuildError, match="`length 5`.*cannot all hold"):
        program.integrals(tensor(5.0, 5.5))


def test_refusals_name_the_constraints():
    def triangle(a, b):
        m = sg.Model()
        s = m.constraints()
        p = s.point(2.0, 1.0)
        s.distance((0.0, 0.0), p, a, name="left arm")
        s.distance((5.0, 0.0), p, b, name="right arm")
        return compiled(m, s, [p])

    with pytest.raises(sg.CadBuildError, match="`left arm`, `right arm` cannot all hold"):
        triangle(1.0, 2.0).freedom([])
    # The arms just reach each other, so the point has no rate.
    with pytest.raises(sg.CadBuildError, match="only just holds|cannot all hold"):
        triangle(2.0, 3.0).freedom([])

    m = sg.Model()
    s = m.constraints()
    p, q = s.point(1.0, 1.0), s.point(1.0, 1.0)
    s.distance(p, q, 2.0, name="gap")
    with pytest.raises(sg.CadBuildError, match="`gap` has no direction"):
        compiled(m, s, [p]).freedom([])


def test_later_sketch_leaves_the_earlier_one_alone():
    m = sg.Model()
    r = m.param("r", 2.0)
    first = m.constraints()
    p = first.point(3.0, 4.0)
    first.distance((0.0, 0.0), p, r)
    second = m.constraints()
    q = second.point(p.x + 1.0, 0.0)
    second.distance(p, q, 3.0)
    program = compiled(m, second, [q])
    values, _ = rates(program, [2.0], [*p, *q])
    assert values[:2].tolist() == pytest.approx([1.2, 1.6], rel=1e-14)
    # An unused sketch is not solved, so it cannot stop the part.
    third = m.constraints()
    third.zero(third.value(1.0) * 0.0 + 1.0)
    assert [f.sketch for f in compiled(m, second, [q]).freedom([2.0])] == [0, 1]


def test_distance_query_reads_solved_points():
    m = sg.Model()
    w = m.param("w", 4.0)
    s = m.constraints()
    pts = [s.point(0.1, 0.0), s.point(3.0, 0.1), s.point(3.2, 2.0), s.point(0.0, 2.2)]
    sides = [s.line(p, q) for p, q in zip(pts, pts[1:] + pts[:1])]
    s.coincident(pts[0], (0.0, 0.0))
    s.horizontal(sides[0])
    s.vertical(sides[1])
    s.horizontal(sides[2])
    s.vertical(sides[3])
    s.length(sides[0], w)
    s.length(sides[1], w / 2)
    program = m.compile(m.xy().sketch().outline(sides).extrude(9.0))
    theta = program.initial_theta()
    d = program.extrusion_distance(theta, torch.tensor([[5.0, 1.0, 4.0]], dtype=torch.float64))
    d.sum().backward()
    assert (d.item(), theta.grad.item()) == pytest.approx((1.0, -1.0), rel=1e-12)


def test_solved_faces_stay_flush():
    """A solved block on a drawn one: shared walls line up in place and in rate."""
    m = sg.Model()
    w = m.param("w", 6.0)
    s = m.constraints()
    pts = [s.point(0.2, 0.1), s.point(5.0, -0.2), s.point(5.5, 3.0), s.point(-0.3, 3.3)]
    sides = [s.line(p, q) for p, q in zip(pts, pts[1:] + pts[:1])]
    s.coincident(pts[0], (0.0, 0.0))
    s.horizontal(sides[0])
    for one, two in zip(sides, sides[1:3]):
        s.perpendicular(one, two)
    s.parallel(sides[1], sides[3])
    s.length(sides[0], w)
    s.length(sides[1], w * 0.5)
    part = m.xy().sketch().outline(sides).extrude(2.0) | m.cube(w, w * 0.5, 5.0).translate(0, 0, 2.0)
    program = m.compile(part)
    theta = program.initial_theta()
    volume = program.integrals(theta)[0]
    volume.backward()
    assert volume.item() == pytest.approx(6 * 3 * 7, rel=1e-13)
    assert theta.grad.item() == pytest.approx(6 * 7, rel=1e-11)
    assert program.rust_program.capture([6.0]).signature.faces == 6


def test_fit_recovers_a_driving_dimension():
    m = sg.Model()
    w = m.param("w", 4.0, bounds=(1.0, 9.0))
    s = m.constraints()
    a, b, c = s.point(0.0, 0.0), s.point(4.0, 0.0), s.point(2.0, 3.0)
    sides = [s.line(a, b), s.line(b, c), s.line(c, a)]
    s.equal(sides[0], sides[1])
    s.equal(sides[1], sides[2])
    s.length(sides[0], w)
    program = m.compile(m.xy().sketch().outline(sides).extrude(1.0))
    goal = math.sqrt(3) / 4 * 49
    loss = lambda x, *_: (x[0] - goal) ** 2
    result = sg.descend(program, program.initial_theta(), loss)
    assert float(result.theta[0]) == pytest.approx(7.0, rel=1e-5)


@pytest.mark.parametrize("seed", range(60))
def test_random_sketches(seed):
    """Sketches drawn roughly: dimensions come from an exact one, points are off by up to a tenth of its half width."""
    rng = random.Random(seed)
    m = sg.Model()
    s = m.constraints()
    exact = [(rng.uniform(-5, 5), rng.uniform(-5, 5)) for _ in range(6)]
    pts = [s.point(x + rng.uniform(-0.5, 0.5), y + rng.uniform(-0.5, 0.5)) for x, y in exact]
    pairs = [(i, j) for i in range(6) for j in range(i)]
    way = lambda i, j: (exact[j][0] - exact[i][0], exact[j][1] - exact[i][1])
    theta = []

    def dim(value):
        theta.append(value)
        return m.param(f"p{len(theta)}", value)

    for _ in range(rng.randint(2, 9)):
        (i, j), (k, l) = rng.sample(pairs, 2)
        a, b = s.line(pts[i], pts[j]), s.line(pts[k], pts[l])
        (ax, ay), (bx, by) = way(i, j), way(k, l)
        kind = rng.choice(["length", "angle", "distance", "ratio"])
        if kind == "length":
            s.length(a, dim(math.hypot(ax, ay)))
        elif kind == "angle":
            s.angle(a, b, dim(math.degrees(math.atan2(ax * by - ay * bx, ax * bx + ay * by))))
        elif kind == "ratio":
            s.equal(a.length, b.length * dim(math.hypot(ax, ay) / math.hypot(bx, by)))
        elif k not in (i, j):
            px, py = way(i, k)
            s.distance(pts[k], a, dim(abs(ax * py - ay * px) / math.hypot(ax, ay)))
    program = compiled(m, s, pts)
    exprs = [c for p in pts for c in p]
    if not program.freedom(theta)[0].redundant:
        rates(program, theta, exprs)
        return
    # Too many dimensions in one place: they agree as drawn, but none of those
    # that the others already settle can move alone.
    with pytest.raises(sg.DiffError) as error:
        program.values(tensor(*theta), exprs).sum().backward()
    k = int(str(error.value).split("parameter p")[1].split()[0]) - 1
    for by in (-1e-3, 1e-3):
        moved = list(theta)
        moved[k] += by
        with pytest.raises(sg.CadBuildError, match="cannot all hold"):
            program.freedom(moved)
