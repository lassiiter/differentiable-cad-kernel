"""Programs on the new geometry core, selected with SOLIDGRAD_CORE=new."""
import math

import pytest
import torch

import solidgrad as sg


@pytest.fixture(autouse=True)
def new_core(monkeypatch):
    monkeypatch.setenv("SOLIDGRAD_CORE", "new")


def slotted(m, r, h):
    outline = m.sketch().rounded_rect(0., 0., 40., 30., r)
    return outline.extrude(h).rotate(10., 20., 30.)


CASES = {
    "drilled plate": ([3., 8.], lambda m, r, t: m.cube(40., 30., t) - m.cylinder(r, 20.).translate(15., 12., -5.)),
    "cone and ball": ([6., 8.], lambda m, a, b: m.cone(9., a, 20.) | m.sphere(b).translate(1., 0., 20.)),
    "wedge": ([10., 7.], lambda m, x, z: m.wedge(x, 12., z).mirror((-2., 0., 0.), (1., 0., 0.))),
    "prism": ([8., 5.], lambda m, r, h: m.prism(6, r, h).scale(1.5, 1.5, 1.5)),
    "rounded extrusion": ([4., 10.], slotted),
    "drilled ring": ([15., 5., 2.], lambda m, a, b, r: m.torus(a, b) - m.cylinder(r, 40.).translate(15., 1., -20.)),
    "bent bar": ([15., 5., 70.], lambda m, a, b, q: m.revolve([(a - b, 0.), (a + b, 0.), (a, 6.)], angle_deg=q)),
    "tilted loop": ([12., 2., .3], lambda m, a, b, x: m.sweep_circle(b, a, path_normal=(x, .2, 1.), path_center=(x, 3., 1.))),
    "sharp cone": ([9., 20.], lambda m, r, h: m.cone(r, 0., h)),
    "twisted loft": ([10., 6., 2.], lambda m, a, b, x: m.loft([
        {"points": [(-a, -a), (a, -a), (a, a), (-a, a)]},
        {"points": [(-b, x - b), (b, -b), (b, b), (-b, b)], "origin": (x, 0., 20.)}]) - m.cylinder(2., 40.).translate(1., 1., -10.)),
    "spring": ([1., 6., 12.], lambda m, r, a, h: m.sweep_helix(r, a, 5., h, 2.2)),
    "oval bar": ([3., 2.], lambda m, r, a: m.cylinder(r, 8.).scale(1., a, 1.) - m.box(2., 20., 3.).translate(-1., 0., 2.)),
    "bolt circle": ([2., 14.], lambda m, r, x: m.cylinder(20., 6.) - m.cylinder(r, 20.).translate(x, 0., -5.)
                    .circular_pattern(5)),
    "row of holes": ([2., 9.], lambda m, r, s: m.cube(50., 20., 6.) - m.cylinder(r, 20.).translate(8., 10., -5.)
                     .linear_pattern((1., 0., 0.), 4, s)),
    "rounded box": ([30., 3.], lambda m, w, r: m.cube(w, 20., 12.).fillet(r)),
    "bevelled boss": ([6., 1.], lambda m, r, c: (m.cube(40., 30., 5.) | m.cylinder(r, 12.).translate(20., 15., 0.))
                      .chamfer_edges(c, near=(20. + 6., 15., 12.))),
    "rounded slanted rim": ([4., 1.], lambda m, r, c: (m.cube(40., 30., 8.) - m.cylinder(r, 40.).translate(0., 0., -20.)
                            .rotate(0., 20., 0.).translate(20., 15., 4.)).fillet_edges(c, near=(21.4, 19., 8.))),
    "rounded tray": ([4., 1.5], lambda m, r, t: m.cube(40., 30., 10.).fillet_edges(r, direction=(0., 0., 1.))
                     .shell_open(t, [{"point": (20., 15., 10.)}])),
}


def compiled(case):
    values, make = CASES[case]
    m = sg.Model()
    return m.compile(make(m, *(m.param(f"p{i}", v) for i, v in enumerate(values)))), torch.tensor(values, dtype=torch.float64)


@pytest.mark.parametrize("case", CASES)
def test_rates_match_rebuilds(case):
    """Mesh volume, exact volume and centroid move as fresh builds do."""
    program, theta = compiled(case)

    def values(t):
        # A drawing of the exact solid does not depend on the mesh layout.
        return program.plate_moments(t, circle_segments=24)

    jacobian = torch.autograd.functional.jacobian(values, theta)
    h = 1e-4
    for i in range(len(theta)):
        step = torch.zeros_like(theta)
        step[i] = h
        fd = (values(theta + step) - values(theta - step)) / (2 * h)
        assert torch.allclose(jacobian[:, i], fd, rtol=1e-6, atol=1e-5)

    t = theta.clone().requires_grad_()
    v, f, meta = program.forward(t, circle_segments=192)
    a, b, c = v[f.long()].unbind(1)
    volume = (a * torch.cross(b, c, dim=1)).sum() / 6
    grad, = torch.autograd.grad(volume, t)
    exact = values(theta)[0]
    assert abs(volume.item() / exact.item() - 1) < 2e-3
    assert torch.allclose(grad, jacobian[0], rtol=1e-2, atol=1e-2 * jacobian[0].abs().max().item())


def test_both_cores_agree(monkeypatch):
    for case in ("drilled plate", "rounded extrusion", "wedge"):
        found = []
        for core in ("old", "new"):
            monkeypatch.setenv("SOLIDGRAD_CORE", core)
            program, theta = compiled(case)
            found.append(program.forward(theta, circle_segments=384)[0])
        for end in ("amin", "amax"):
            old, new = (getattr(v, end)(0) for v in found)
            assert torch.allclose(old, new, atol=2e-3)


@pytest.mark.parametrize("turn_last", [False, True])
def test_parts_far_from_the_origin_keep_their_precision(turn_last):
    """100,000 km away, coordinates are only good to 6e-8 mm."""
    def build(far):
        m = sg.Model()
        r, x = m.param("r", 3.), m.param("x", 1e8 if far else 0.)
        s = m.cube(30., 24., 10.) - m.cylinder(r, 14.).translate(15., 12., -2.)
        s = s.fillet_edges(1.2, near=(18., 12., 10.))
        s = s.translate(x, 0., 0.).rotate(0., 0., 51.) if turn_last else s.rotate(0., 0., 51.).translate(x, 0., 0.)
        p = m.compile(s)
        t = p.initial_theta(dtype=torch.float64)
        return p, t, p.capture(t, circle_segments=32)

    (_, _, near), (p, t, far) = build(False), build(True)
    v, w = (torch.frombuffer(bytearray(c.vertices_f64_bytes()), dtype=torch.float64).view(-1, 3) for c in (near, far))
    assert near.triangles_u32_bytes() == far.triangles_u32_bytes()
    angle = math.radians(51.) if turn_last else 0.
    way = torch.tensor([math.cos(angle), math.sin(angle), 0.], dtype=torch.float64)
    torch.testing.assert_close(w, v + 1e8*way, atol=5e-8, rtol=0.)
    for k in range(2):
        a, b = (torch.frombuffer(bytearray(c.forward_velocities_bytes(k)), dtype=torch.float64) for c in (near, far))
        torch.testing.assert_close(a, b, atol=1e-10, rtol=0.)
    moments = p.plate_moments(t, circle_segments=32, pre_captured=far)
    rates, = torch.autograd.grad(moments[1]/moments[0], t)
    assert rates[1].item() == pytest.approx(way[0].item(), abs=1e-6)


def test_a_rate_that_does_not_exist_is_refused():
    m = sg.Model()
    a, b = m.param("a", 8.), m.param("b", 8.)
    program = m.compile(m.cube(40., 30., a) | m.cube(20., 15., b).translate(5., 5., 0.))
    t = torch.tensor([8., 8.], dtype=torch.float64, requires_grad=True)
    v = program.forward(t)[0]
    assert math.isclose(v[:, 2].max().item(), 8.)
    with pytest.raises(sg.SolidGradError, match="no derivative"):
        v.sum().backward()


def test_an_unknown_core_is_refused(monkeypatch):
    monkeypatch.setenv("SOLIDGRAD_CORE", "newest")
    m = sg.Model()
    with pytest.raises(sg.SolidGradError, match="old or new"):
        m.compile(m.cube(1., 1., 1.))
