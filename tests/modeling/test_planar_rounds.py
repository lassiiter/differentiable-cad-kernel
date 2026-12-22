"""Planar rounds against exact volumes, not only their own finite differences.

A wrong solid can agree with its own finite differences. These cases once
did: the L-bracket returned a consistent gradient with the wrong sign.
"""

import math

import pytest
import torch

import solidgrad as sg

K = 1 - math.pi/4


def evaluate(part, model):
    p = model.compile(part)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=64, mesh_dtype=t.dtype, retain_handle=True)
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6
    g, = torch.autograd.grad(volume, t)
    edges = {e for x, y, z in f.tolist() for e in ((x, y), (y, z), (z, x))}
    assert all((y, x) in edges for x, y in edges), "open mesh"
    return volume.item(), g.tolist(), meta.handle.analytical_seeding_stats()


def check(result, volume, gradient):
    v, g, stats = result
    assert v == pytest.approx(volume, rel=3e-5)  # 128 chords per arc
    assert g == pytest.approx(gradient, rel=2e-4, abs=1e-3)
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0


def bracket(m, t, h, kind):
    if kind == "extruded":
        points = [(0., 0.), (40., 0.), (40., t), (t, t), (t, h), (0., h)]
        return m.extrude(points, (0., -20., 0.), x_dir=(1, 0, 0), y_dir=(0, 0, 1)).translate(0., 20., 0.)
    a, b = m.cube(40., 20., t), m.cube(t, 20., h)
    return a | b if kind == "union" else b | a


@pytest.mark.parametrize("kind", ["union", "swapped", "extruded"])
@pytest.mark.parametrize("radius", [1., 3., 20.])
def test_inner_corner_of_a_bracket_gains_material(kind, radius):
    m = sg.Model()
    t, h, r = m.param("t", 5.), m.param("h", 30.), m.param("r", radius)
    part = bracket(m, t, h, kind).fillet_edges(r, near=(5., 10., 5.))
    check(evaluate(part, m), 6500 + 20*K*radius**2, [1200., 100., 40*K*radius])


@pytest.mark.parametrize("kind", ["union", "extruded"])
def test_outer_edge_of_a_bracket_loses_material(kind):
    m = sg.Model()
    t, h, r = m.param("t", 5.), m.param("h", 30.), m.param("r", 2.)
    part = bracket(m, t, h, kind).fillet_edges(r, near=(40., 10., 5.))
    check(evaluate(part, m), 6500 - 20*K*4, [1200., 100., -40*K*2])


def test_a_rounded_bracket_keeps_its_gradient_through_a_cut():
    m = sg.Model()
    r = m.param("r", 3.)
    part = bracket(m, 5., 30., "union").fillet_edges(r, near=(5., 10., 5.))
    part = part - m.cube(4., 4., 20.).translate(25., 8., -5.)
    check(evaluate(part, m), 6420 + 180*K, [120*K])


def test_acute_vertical_edges():
    def exact(a, b, h, r):
        points = [(0., 0.), (a, 0.), (b, 9.)]
        cot = 0
        for i, p in enumerate(points):
            q, s = points[i-1], points[(i+1) % 3]
            u, w = (q[0]-p[0], q[1]-p[1]), (s[0]-p[0], s[1]-p[1])
            angle = math.acos((u[0]*w[0]+u[1]*w[1])/math.hypot(*u)/math.hypot(*w))
            cot += 1/math.tan(angle/2)
        return h*(4.5*a - r*r*(cot-math.pi))

    x = [12., 4., 8., 1.]
    m = sg.Model()
    a, b, h, r = (m.param(n, v) for n, v in zip("abhr", x))
    part = m.extrude([(0., 0.), (a, 0.), (b, 9.)], (0., 0., h)).fillet_edges(r, direction=(0, 0, 1))
    slope = []
    for i in range(4):
        hi, lo = list(x), list(x)
        hi[i] += 1e-5
        lo[i] -= 1e-5
        slope.append((exact(*hi)-exact(*lo))/2e-5)
    check(evaluate(part, m), exact(*x), slope)


def test_a_second_round_keeps_the_first():
    m = sg.Model()
    r = m.param("r", 2.)
    part = m.cube(12., 10., 8.).fillet_edges(r, near=(12., 10., 4.)).fillet_edges(r, near=(0., 0., 4.))
    v, (g,), _ = evaluate(part, m)
    assert v == pytest.approx(960 - 64*K, rel=1e-4)
    assert g == pytest.approx(-64*K, rel=5e-3)


@pytest.mark.parametrize("build", [
    lambda m, r: bracket(m, 5., 30., "union").fillet_edges(r, near=(5., 10., 5.)),
    lambda m, r: m.extrude([(0., 0.), (12., 0.), (4., 9.)], (0., 0., 8.)).fillet_edges(r/26., near=(6., 0., 0.)),
], ids=["wall too short", "slanted ends"])
def test_unsupported_rounds_are_refused(build):
    m = sg.Model()
    part = build(m, m.param("r", 26.))
    with pytest.raises(sg.CadBuildError):
        m.compile(part).capture([26.])
