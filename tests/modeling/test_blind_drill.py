"""Holes that end inside a round bar: the floor, the rim and their motion."""
import json
import math

import pytest
import torch

import solidgrad as dc

NEAR = "tangent|coincident|almost meet|grazes|touch"


def vectors(data):
    return torch.frombuffer(bytearray(data), dtype=torch.float64).reshape(-1, 3)


def checked_volume(v, f, normals, attr):
    directed = torch.cat([f[:, [i, (i+1) % 3]] for i in range(3)]).long()
    ids = directed[:, 0]*len(v)+directed[:, 1]
    opposite = directed[:, 1]*len(v)+directed[:, 0]
    assert len(ids.unique()) == len(ids)
    assert torch.equal(ids.sort().values, opposite.sort().values)
    a, b, d = v[f.long()].unbind(1)
    area = torch.cross(b-a, d-a, dim=1)
    assert ((area[:, None]*normals[attr.long()]).sum(-1) > 0.).all()
    return (a*area).sum()/6


def capture(p, t):
    return p.capture(t, circle_segments=48, height_segments=1)


def chord(big, radius, offset=0.):
    """Mean half chord of the bar over the drill's circumference."""
    return sum(math.sqrt(big**2-(offset+radius*math.sin(math.tau*i/256))**2) for i in range(256))/256


def local_drill():
    model = dc.Model()
    y = model.param("offset", 0.)
    floor = model.param("floor", -4.25)
    stock = model.cylinder(5., 16., segments=48)
    tool = model.cylinder(1.5, 10.+floor, segments=48).translate(0., 0., -10.)
    tool = tool.rotate(0., 90., 19.).translate(0., y, 8.)
    return model.compile(stock.blind_drill(tool))


@pytest.mark.parametrize("tilt,sign", [(0., 1), (0., -1), (30., 1), (-30., -1)])
@pytest.mark.parametrize("reverse", [False, True])
def test_blind_floor_motion(tilt, sign, reverse):
    m = dc.Model()
    floor = m.param("floor", 0.)
    angle = m.param("tilt", tilt)
    spin = m.param("spin", 19.)
    entrance = m.param("entrance", 10.)
    r = m.param("radius", 1.5)
    bar = m.cylinder(5., 16., segments=48)
    tool = m.cylinder(r, entrance+floor, segments=48)
    tool = tool.translate(0., 0., -floor if reverse else -entrance)
    axis = -sign if reverse else sign
    tool = tool.rotate(0., axis*90.-angle, spin).translate(0., .35, 8.)
    p = m.compile(bar-tool)
    t = p.initial_theta(dtype=torch.float64)
    v, f, n, a, _, meta = p.forward_with_normals(
        t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    assert b"B_SPLINE_CURVE_WITH_KNOTS" in h.export_step_bytes()
    grad, = torch.autograd.grad(p.plate_moments(t, circle_segments=48, height_segments=1, pre_captured=h)[0], t)
    mean = chord(5., 1.5, .35)/math.cos(math.radians(tilt))
    want = [-math.pi*1.5**2, None, 0., 0., -math.tau*1.5*mean]
    for got, value in zip(grad.tolist(), want):
        assert value is None or got == pytest.approx(value, rel=1e-8, abs=1e-8)
    assert float(checked_volume(v, f, n, a).detach()) == pytest.approx(h.plate_moments()[0], rel=.01)

    # Every point of the floor moves as the floor does.
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    x, y, z = v.detach().T
    z = z-8.
    disk = (torch.hypot(x, y) < 5.-1e-8) & ((x*c+z*s).abs() < 1e-9)
    assert disk.sum() >= 48
    push = t.new_tensor([sign*c, 0., sign*s])
    speed = vectors(h.forward_velocities_bytes(0))
    torch.testing.assert_close(speed[disk]@push, torch.ones_like(x[disk]), atol=1e-9, rtol=0.)
    for i in range(len(t)):
        samples = []
        for side in (1, -1):
            u = t.detach().clone()
            u[i] += side*1e-6
            fresh = capture(p, u)
            assert meta.signature == fresh.signature and h.num_vertices == fresh.num_vertices
            for old, new in ((h.evaluate_frozen_f64_bytes, fresh.vertices_f64_bytes),
                             (h.evaluate_frozen_normals_f64_bytes, fresh.corner_normals_f64_bytes)):
                torch.testing.assert_close(vectors(old(u.tolist())), vectors(new()), atol=1e-7, rtol=0.)
            samples.append(vectors(fresh.vertices_f64_bytes()))
        torch.testing.assert_close(vectors(h.forward_velocities_bytes(i)), (samples[0]-samples[1])/2e-6,
                                   atol=1e-6, rtol=0.)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("side", [-1., 1.])
@pytest.mark.parametrize("tilt", [0., 30., -30.])
def test_floor_close_to_the_wall_and_past_it(tilt, side, reverse):
    # At zero offset the first limiting point is lateral at 0 degrees
    # and in the meridian at 30 degrees. Place the entrance near a cap.
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    limit = (5.-1.5*abs(s))/c if tilt else math.sqrt(25.-1.5**2)
    reach = (5.*abs(s)+1.5)/c
    z = 16.-reach-.001 if s < 0. else reach+.001
    m = dc.Model()
    floor = m.param("floor", side*(limit-.001))
    r = m.param("radius", 1.5)
    bar = m.cylinder(5., 16., segments=48)
    tool = m.cylinder(r, 10.+floor, segments=48)
    tool = tool.translate(0., 0., -floor if reverse else -10.)
    tool = tool.rotate(0., (-90. if reverse else 90.)-tilt, 19.).translate(0., 0., z)
    p = m.compile(bar-tool)
    t = p.initial_theta(dtype=torch.float64)
    h = capture(p, t)
    assert b"B_SPLINE_CURVE_WITH_KNOTS" in h.export_step_bytes()
    expected = [-math.pi*1.5**2, -math.tau*1.5*(chord(5., 1.5)/c+float(t[0].detach()))]
    assert [row[0] for row in h.plate_moments_jacobian()] == pytest.approx(expected, rel=1e-8)

    u = t.detach().clone()
    u[0] = side*limit
    # Here it touches the wall from inside.
    touching = h.plate_moments()[0]-math.pi*1.5**2*side*.001
    assert capture(p, u).plate_moments()[0] == pytest.approx(touching, rel=1e-10)
    # Past the limit the floor breaks through the wall, which is another shape.
    u[0] = side*(limit+.01)
    assert capture(p, u).signature != h.signature
    with pytest.raises(dc.TopologyChangedError):
        h.evaluate_frozen_f64_bytes(u.tolist())


@pytest.mark.parametrize("big, radius, offset, spin", [
    (4., 1.75, 0., 19.),
    (4., 1.75, .35, 19.),
    (4.310994742729104, 1.403057477196628, .2351242247996656, 40.739408802254346),
    (4., 1., 0., 19.),
])
def test_shallow_hole(big, radius, offset, spin):
    """The rim dips to within a thousandth of the floor."""
    depth = -math.sqrt(big**2-(offset+radius)**2)+.001
    m = dc.Model()
    floor = m.param("floor", depth)
    r = m.param("radius", radius)
    bar = m.cylinder(big, 16., segments=48)
    tool = m.cylinder(r, 10.+floor, segments=48).translate(0., 0., -10.)
    tool = tool.rotate(0., 90., spin).translate(0., offset, 8.)
    p = m.compile(bar.blind_drill(tool).rotate(13., 0., 0.).translate(-2., 0., 0.))
    t = p.initial_theta(dtype=torch.float64)
    v, f, n, a, _, meta = p.forward_with_normals(
        t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
    assert float(checked_volume(v, f, n, a).detach()) == pytest.approx(meta.handle.plate_moments()[0], rel=.01)
    expected = [-math.pi*radius**2, -math.tau*radius*(chord(big, radius, offset)+depth)]
    assert [row[0] for row in meta.handle.plate_moments_jacobian()] == pytest.approx(expected, rel=1e-7)


def test_blind_drill_is_a_difference(tmp_path):
    p = local_drill()
    # It once refused a hole that goes through or misses. Both are plain cuts now.
    through = p.capture([0., 10.]).plate_moments()[0]
    assert through < p.capture([0., -4.25]).plate_moments()[0]
    m = dc.Model()
    r = m.param("radius", 1.5)
    stock = m.cylinder(5., 16., segments=48)
    far = m.cylinder(r, 10., segments=48).translate(0., 20., 0.)
    missed = m.compile(stock.blind_drill(far)).capture([1.5])
    assert missed.plate_moments()[0] == pytest.approx(math.pi*25.*16.)
    assert missed.plate_moments_jacobian()[0][0] == 0.


def test_saved_programs_still_load():
    p = local_drill()
    spec = json.loads(p.spec_json)
    text = json.dumps(spec).replace('"difference"', '"blind_drill"')
    assert text != json.dumps(spec)
    old = type(p.rust_program).from_json(text)
    left, right = old.capture([5e-5, -4.25], 48, 1), capture(p, [5e-5, -4.25])
    assert left.vertices_f64_bytes() == right.vertices_f64_bytes()
    assert left.triangles_u32_bytes() == right.triangles_u32_bytes()


@pytest.mark.parametrize("motion", ["stock", "part", "tool", "tilt", "frame"])
def test_only_real_motion_shows_in_the_measurements(motion):
    m = dc.Model()
    angle = m.param("angle", 0.)
    stock = m.cylinder(5., 16., segments=48)
    tool = m.cylinder(1.5, 10., segments=48).translate(0., 0., -10.)
    tool = tool.rotate(0., 73., 19.).translate(0., .35, 8.)
    if motion == "stock":
        stock = stock.rotate(0., 0., angle)
    elif motion == "frame":
        stock = stock.rotate(angle, 27., -39.)
        tool = tool.rotate(angle, 27., -39.)
    elif motion == "tilt":
        stock = stock.rotate(angle, 0., 0.)
    elif motion == "tool":
        tool = tool.rotate(0., 0., -angle)
    cut = stock.blind_drill(tool)
    if motion == "part":
        cut = cut.rotate(0., 0., angle)
    elif motion == "frame":
        cut = cut.rotate(-angle, 0., 0.).rotate(0., -27., 0.).rotate(0., 0., 39.)
    p = m.compile(cut)
    t = p.initial_theta(dtype=torch.float64)
    h = capture(p, t)
    row = t.new_tensor(h.plate_moments_jacobian())[0]
    if motion in ("stock", "frame"):
        assert row.abs().max() < 1e-7
        for turn in (19., 91.):
            torch.testing.assert_close(t.new_tensor(capture(p, [turn]).plate_moments()),
                                       t.new_tensor(h.plate_moments()), atol=1e-7, rtol=0.)
    else:
        assert row.abs().max() > .01
    if motion == "frame":
        assert vectors(h.forward_velocities_bytes(0)).abs().max() < 1e-9
    step = 1e-4
    ends = [capture(p, [k]) for k in (step, -step)]
    rate = (t.new_tensor(ends[0].plate_moments())-t.new_tensor(ends[1].plate_moments()))/(2*step)
    torch.testing.assert_close(row, rate, atol=1e-6, rtol=1e-7)
    if h.num_vertices == ends[0].num_vertices == ends[1].num_vertices:
        points = [vectors(e.vertices_f64_bytes()) for e in ends]
        torch.testing.assert_close(vectors(h.forward_velocities_bytes(0)), (points[0]-points[1])/(2*step),
                                   atol=1e-5, rtol=0.)
