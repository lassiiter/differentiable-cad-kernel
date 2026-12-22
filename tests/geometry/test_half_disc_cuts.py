"""A half disc cut through a block, from well inside to just past a wall.

Every case is either right or refused, and only a near miss may be refused.
The section and its rates have a closed form, so nothing here relies on
another kernel except the STEP check.
"""
from collections import Counter
import math

import pytest
import torch

import solidgrad as sg
# A near miss is a gap below this share of the block's diagonal.
NEAR = 3e-7
REFUSED = "tangent|coincident|almost meet|grazes|touch"


def vectors(data):
    return torch.frombuffer(bytearray(data), dtype=torch.float64).reshape(-1, 3)


def cut(gap, reverse=False, scale=1., shift=0., angle=-21., keep=False):
    """The disc's rightmost point is `gap` inside the wall at x = 12 scale.

    Its flat side starts at `angle`. `keep` returns the overlap with the
    block and otherwise it is cut away.
    """
    m = sg.Model()
    r = m.param("radius", 1.7*scale)
    x = m.param("x", (12.-1.7)*scale-gap)
    a = math.radians(73.)
    start = -r if reverse else r
    path = m.sketch().move_to(start, 0.)
    path.arc_to(r*math.cos(a), r*math.sin(a), center=(0., 0.), ccw=not reverse)
    path.arc_to(-start, 0., center=(0., 0.), ccw=not reverse).close()
    tool = path.extrude(12.*scale).rotate(0., 0., angle).translate(x, 5.*scale+shift, -scale)
    block = m.cube(12.*scale, 10.*scale, 10.*scale)
    return m.compile(tool & block if keep else block-tool)


def section(r, x, angle, scale):
    """Swept arc angle and wall opening, and the ends of that opening."""
    a, d = math.radians(angle) % math.tau, 12.*scale-x
    if d >= r:
        return math.pi, []
    beta = math.acos(d/r)
    # The part of the arc past the wall lies within beta of 0 or a full turn.
    lost = sum(max(0., min(a+math.pi, c+beta)-max(a, c-beta)) for c in (0., math.tau))
    half = math.sqrt((r-d)*(r+d))
    lo, hi = -half, half
    if abs(math.cos(a)) > 1e-12:
        y = d*math.tan(a)
        lo, hi = (max(lo, y), hi) if math.cos(a) > 0. else (lo, min(hi, y))
    elif math.sin(a) > 0.:
        lo, hi = 0., 0.
    ends = [(y, abs(abs(y)-half) < 1e-12) for y in (lo, hi)] if hi > lo else []
    return math.pi-lost, ends


def check(case, keep=False, reverse=False, step=None):
    """Whether the case was built. It raises if a built one is wrong."""
    scale, angle, shift, gap = case
    p = cut(gap, reverse, scale, shift, angle, keep)
    t = p.initial_theta(dtype=torch.float64)
    r, x = t.detach().tolist()
    d, a = 12.*scale-x, math.radians(angle)
    size = math.sqrt(12.**2+2*10.**2)*scale
    margin = min([abs(d-r)]+[abs(d-s*r*math.cos(a)) for s in (1., -1.)])
    try:
        v, f, _, _, _, meta = p.forward_with_normals(
            t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    except sg.CadBuildError as e:
        assert margin < NEAR*size, f"{case}: {e}"
        assert any(k in str(e) for k in REFUSED.split("|")), e
        return False
    h, height = meta.handle, 10.*scale
    sweep, ends = section(r, x, angle, scale)
    opening = ends[1][0]-ends[0][0] if ends else 0.
    area = r*r*sweep/2.+d*opening/2.
    volume = height*(area if keep else 120.*scale**2-area)
    rates = t.new_tensor([height*r*sweep, -height*opening])*(1. if keep else -1.)

    # Exact measurements of the solid.
    exact = p.plate_moments(t, circle_segments=48, pre_captured=h)[0]
    assert float(exact.detach()) == pytest.approx(volume, rel=1e-10)
    got, = torch.autograd.grad(exact, t)
    torch.testing.assert_close(got, rates, rtol=1e-8, atol=1e-8)

    # The mesh is closed and faces outwards, and its volume is close.
    pairs = Counter((i, j) for tri in f.tolist() for i, j in zip(tri, tri[1:]+tri[:1]))
    assert all(i != j and n == pairs[j, i] == 1 for (i, j), n in pairs.items())
    q, w, e = v.detach()[f.long()].unbind(1)
    assert float((q*torch.linalg.cross(w, e)).sum()/6.) == pytest.approx(volume, rel=5e-3)

    # The corners of the opening slide along the wall.
    for y, round_end in ends:
        rate = [r/y, d/y] if round_end else [0., -math.tan(a)]
        for z in (0., height):
            corner = t.new_tensor([12.*scale, 5.*scale+shift+y, z])
            distance, i = (v.detach()-corner).norm(dim=1).min(0)
            assert distance < 1e-8*scale
            for j in range(2):
                speed = vectors(h.forward_velocities_bytes(j))[i]
                torch.testing.assert_close(speed, t.new_tensor([0., rate[j], 0.]), rtol=1e-7, atol=1e-7)
    if step is not None:
        cq = pytest.importorskip("cadquery")
        p.export_step(t, step)
        assert step.read_bytes() == h.export_step_bytes()
        part = cq.importers.importStep(str(step)).val()
        assert part.isValid() and len(part.Solids()) == 1
        assert part.Volume(1e-10) == pytest.approx(volume, rel=1e-7)
    return True


def cases():
    # Scale, angle, shift and gap.
    out = [(1., angle, 0., gap) for angle in (-73., -21., 0., 25.)
           for gap in (.01, 5e-5, 1e-5, 0., -1e-5, -1e-4, -.001, -.01, -.1)]
    out += [(k, -21., .13*k, -k*(1.7*(1.-math.cos(math.radians(21.)))+off))
            for k in (.5, 1., 3.) for off in (.0005, 1e-5)]
    out += [(.6, -33., -.4557721150877371, g) for g in (-.1645811808127058, -.16466504786950034)]
    out += [(1.4, -33., -.6497511023953371, -.3840730754637236)]
    out += [(.75, -16., .5936987215491305, -.049471), (1.1, 16., -.4834328897860892, -.07257)]
    # The arc's end lies near the wall.
    for depth in (1e-5, .001, .1):
        for side in (1., -1.):
            a = side*math.degrees(math.acos(1.-depth/1.7))
            out += [(1., a+off, 0., -depth) for off in ((.001, -.001) if depth < 1e-4 else (.5, -.5, .001, -.001))]
    # Near misses.
    out += [(k, angle, .13*k, sign*g) for k, angle in ((.5, -31.8), (3., -23.))
            for sign in (1., -1.) for g in (2.5e-7*k, 1e-6*k)]
    return out


@pytest.mark.parametrize("i", range(len(cases())))
def test_right_or_refused(i):
    check(cases()[i], keep=i % 2 == 0, reverse=i % 4 < 2)


@pytest.mark.parametrize("keep", [False, True])
@pytest.mark.parametrize("case", [
    (1., -21., 0., 5e-5), (1., -21., 0., -1e-5), (1., -73., 0., -.01), (1., 0., 0., -.001),
    (1.4, -33., -.6497511023953371, -.3840730754637236), (1., 25., 0., -.1),
])
def test_step_reads_back(case, keep, tmp_path):
    assert check(case, keep, step=tmp_path/"part.step")


@pytest.mark.parametrize("keep", [False, True])
@pytest.mark.parametrize("depth", [.001, .1])
@pytest.mark.parametrize("side", [-1., 1.])
def test_an_arc_that_ends_on_the_wall_has_a_volume_rate_but_no_mesh_rate(side, depth, keep):
    angle = side*math.degrees(math.acos(1.-depth/1.7))
    p = cut(-depth, angle=angle, keep=keep)
    t = p.initial_theta(dtype=torch.float64)
    if side > 0. and not keep:
        # The block would hang together along a line only.
        with pytest.raises(sg.CadBuildError, match="more than two faces meet"):
            p.capture(t, circle_segments=48)
        return
    h = p.capture(t, circle_segments=48)
    r, x = t.detach().tolist()
    sweep, ends = section(r, x, angle, 1.)
    opening = 0. if side > 0. else 2.*math.sqrt(r*r-(12.-x)**2)
    volume = p.plate_moments(t, circle_segments=48, pre_captured=h)[0]
    rates, = torch.autograd.grad(volume, t)
    sign = 1. if keep else -1.
    torch.testing.assert_close(rates, t.new_tensor([10.*r*sweep*sign, -10.*opening*sign]),
                               rtol=1e-7, atol=1e-6)
    with pytest.raises(sg.DiffError, match="has no derivative at this shape"):
        h.forward_velocities_bytes(1)


@pytest.mark.parametrize("gap,move", [(-.1, -.2), (-.001, -.002), (.001, .002)])
def test_opening_or_closing_the_wall_needs_a_new_capture(gap, move):
    p = cut(gap)
    t = p.initial_theta(dtype=torch.float64).detach()
    h = p.capture(t, circle_segments=48)
    t[1] += move
    with pytest.raises(sg.TopologyChangedError):
        h.evaluate_frozen_f64_bytes(t.tolist())


@pytest.mark.parametrize("segments", [48, 128])
@pytest.mark.parametrize("gap,angle", [(-1e-5, -21.), (-.001, -21.), (-.1, -61.), (-.02, 25.)])
def test_mesh_rates_are_those_of_a_rebuilt_mesh(gap, angle, segments):
    p = cut(gap, angle=angle)
    t = p.initial_theta(dtype=torch.float64)
    h = p.capture(t, circle_segments=segments)
    for j in range(2):
        step = torch.zeros_like(t)
        step[j] = 1e-7
        ends = []
        for u in (t+step, t-step):
            fresh = p.capture(u, circle_segments=segments)
            assert h.same_mesh_layout(fresh)
            points = vectors(fresh.vertices_f64_bytes())
            replay = vectors(h.evaluate_frozen_f64_bytes(u.tolist()))
            torch.testing.assert_close(replay, points, atol=1e-9, rtol=0.)
            ends.append(points)
        speed = vectors(h.forward_velocities_bytes(j))
        torch.testing.assert_close((ends[0]-ends[1])/2e-7, speed, atol=1e-3, rtol=1e-4)
