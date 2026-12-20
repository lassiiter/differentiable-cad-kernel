"""Verify the opening and material floor on a finite cylinder subtraction."""

import json
import math

import pytest
import torch

import solidgrad as dc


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

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, a, _, meta = sample(t)
    handle = meta.handle
    assert b"B_SPLINE_CURVE_WITH_KNOTS" in handle.export_step_bytes()
    stats = handle.analytical_seeding_stats()
    assert stats["full_fallback_params"] == stats["local_probe_steps"] == 0
    c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    x, y, z = v.detach().T
    z = z-8.
    disk = torch.hypot(x, y) < 5.-1e-8
    opening = (~disk) & (z.abs() < 7.)
    assert int(disk.sum()) == 88 and int(opening.sum()) == 89
    assert (sign*x[opening] < 0.).all()
    assert (x[disk]*c+z[disk]*s).abs().max() < 1e-9
    on_tool = torch.hypot(y-.35, c*z-s*x)
    assert (on_tool[disk | opening]-1.5).abs().max() < 1e-9
    a0, b0, c0 = v[f.long()].unbind(1)
    grad, = torch.autograd.grad((a0*torch.cross(b0, c0, dim=1)).sum()/6, t)
    assert abs(float(grad[0])/(-math.pi*1.5**2)-1.) < .01
    assert abs(float(grad[3])) < 1e-9
    for i in range(len(t)):
        speed = torch.frombuffer(bytearray(handle.forward_velocities_bytes(i)), dtype=t.dtype).reshape_as(v)
        if i == 0:
            assert speed[~disk].abs().max() < 1e-9
            torch.testing.assert_close(speed[disk], t.new_tensor([sign*c, 0., sign*s]).expand_as(speed[disk]),
                                       atol=1e-9, rtol=0.)
        if i == 2:
            expected = torch.stack((s*(.35-y), s*x-c*z, c*(y-.35)), dim=1)*math.radians(axis)
            torch.testing.assert_close(speed[disk], expected[disk], atol=1e-9, rtol=0.)
        samples = []
        for side in (1, -1):
            u = t.detach().clone()
            u[i] += side*1e-6
            w, g, normals, indices, _, fresh = sample(u)
            assert meta.signature == fresh.signature and handle.same_mesh_layout(fresh.handle)
            assert torch.equal(g, f) and torch.equal(indices, a)
            for raw, actual in [(handle.evaluate_frozen_f64_bytes(u.tolist()), w),
                                (handle.evaluate_frozen_normals_f64_bytes(u.tolist()), normals)]:
                frozen = torch.frombuffer(bytearray(raw), dtype=t.dtype).reshape_as(actual)
                torch.testing.assert_close(frozen, actual, atol=1e-7, rtol=0.)
            samples.append(w)
        torch.testing.assert_close(speed, (samples[0]-samples[1])/2e-6, atol=1e-6, rtol=0.)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("side", [-1., 1.])
@pytest.mark.parametrize("tilt", [0., 30., -30.])
def test_floor_at_wall_and_near_stock_cap(tmp_path, tilt, side, reverse):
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

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, normals, attr, _, meta = sample(t)
    handle = meta.handle
    assert b"B_SPLINE_CURVE_WITH_KNOTS" in handle.export_step_bytes()
    grad, = torch.autograd.grad(checked_volume(v, f, normals, attr), t)
    # Integrate the stock half-chord over the cutter circumference.
    mean = sum(math.sqrt(25.-(1.5*math.sin(math.tau*i/256))**2) for i in range(256))/256
    expected = -math.tau*1.5*(mean/c+float(t[0].detach()))
    assert abs(float(grad[1])/expected-1.) < .01
    assert abs(float(grad[0])/(-math.pi*1.5**2)-1.) < .01
    for clip in (0., .01):
        u = t.detach().clone()
        u[0] = side*(limit+clip)
        for action in (lambda: sample(u), lambda: p.export_step(u, tmp_path/"out.step"),
                       lambda: handle.evaluate_frozen_f64_bytes(u.tolist()),
                       lambda: handle.evaluate_frozen_normals_f64_bytes(u.tolist())):
            with pytest.raises(dc.CadBuildError, match="uncertified surface-surface intersection"):
                action()


@pytest.mark.parametrize("offset", [0., .35])
def test_shallow_stock_and_trim_stay_sewn(offset):
    # Tripling only the opening grid left the stock open at both offsets.
    m = dc.Model()
    r = m.param("radius", 1.75)
    depth = -math.sqrt(4.**2-(offset+1.75)**2)+.001
    floor = m.param("floor", depth)
    tool = m.cylinder(r, 10.+floor, segments=48).translate(0., 0., -10.)
    tool = tool.rotate(0., 90., 19.).translate(0., offset, 8.)
    part = (m.cylinder(4., 16., segments=48)-tool).rotate(13., 0., 0.)
    p = m.compile(part.translate(-2., 0., 0.))
    t = p.initial_theta(dtype=torch.float64)
    v, f, n, a, _, meta = p.forward_with_normals(
        t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
    grad, = torch.autograd.grad(checked_volume(v, f, n, a), t)
    mean = sum(math.sqrt(16.-(offset+1.75*math.sin(math.tau*i/256))**2) for i in range(256))/256
    assert abs(float(grad[0])/(-math.tau*1.75*(mean+depth))-1.) < .01
    # A substantially deeper edit changes the sampling level. Never
    # reuse an old tensor layout if the new signature differs.
    u = t.detach().clone()
    u[1] = 0.
    fresh_values = p.forward_with_normals(
        u, circle_segments=48, height_segments=1, mesh_dtype=u.dtype, retain_handle=True)
    for evaluate, actual in ((meta.handle.evaluate_frozen_f64_bytes, fresh_values[0]),
                             (meta.handle.evaluate_frozen_normals_f64_bytes, fresh_values[2])):
        if meta.signature != fresh_values[-1].signature:
            with pytest.raises(dc.TopologyChangedError):
                evaluate(u.tolist())
        else:
            replay = torch.frombuffer(bytearray(evaluate(u.tolist())), dtype=t.dtype).reshape_as(actual)
            torch.testing.assert_close(replay, actual, atol=1e-7, rtol=0.)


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


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("case", ["center", "cap_alignment"])
def test_shallow_radius_flux_and_stock_motion(reverse, case):
    if case == "center":
        big, radius, y, spin = 4., 1., 0., 19.
    else:
        big, radius, spin = 6.664891299726532, 1.088147840274098, 31.864347729849545
        # One tip lies between the cap setback and the old 10 microradian
        # allowance for a nearly vertical edge on an unrelated face.
        n = math.ceil(math.pi/math.acos(1.-.001/big))
        y = big*math.sin(33*math.tau/(6*n)-7.5e-6)-radius
    floor = -math.sqrt(big*big-(radius+y)**2)+.001
    m = dc.Model()
    r = m.param("radius", radius)
    bar = m.cylinder(big, 16., segments=48)
    tool = m.cylinder(r, 10.+floor, segments=48)
    tool = tool.translate(0., 0., -floor if reverse else -10.)
    tool = tool.rotate(0., -90. if reverse else 90., spin).translate(0., y, 8.)
    p = m.compile(bar-tool)
    t = p.initial_theta(dtype=torch.float64)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, a, _, meta = sample(t)
    handle = meta.handle
    assert b"B_SPLINE_CURVE_WITH_KNOTS" in handle.export_step_bytes()
    grad, = torch.autograd.grad(checked_volume(v, f, n, a), t)
    mean = sum(math.sqrt(big**2-(y+radius*math.sin(math.tau*i/256))**2) for i in range(256))/256
    exact = -math.tau*radius*(mean+floor)
    assert abs(float(grad[0])/exact-1.) < .01
    # Interior samples between the stock caps and rim stay on the
    # stock and have zero instantaneous radial velocity.
    x, w, z = v.detach().T
    interior = ((z-8.).abs() > 2.) & ((z-8.).abs() < 7.99)
    assert interior.any()
    assert (torch.hypot(x, w)[interior]-big).abs().max() < 1e-8
    dv = torch.frombuffer(bytearray(handle.forward_velocities_bytes(0)), dtype=t.dtype).reshape_as(v)
    assert (x*dv[:, 0]+w*dv[:, 1])[interior].abs().max() < 1e-8
    samples = []
    for side in (-1, 1):
        u = t.detach()+side*1e-6
        points, _, normals, _, _, fresh = sample(u)
        assert meta.signature == fresh.signature and handle.same_mesh_layout(fresh.handle)
        for evaluate, actual in ((handle.evaluate_frozen_f64_bytes, points),
                                 (handle.evaluate_frozen_normals_f64_bytes, normals)):
            replay = torch.frombuffer(bytearray(evaluate(u.tolist())), dtype=t.dtype).reshape_as(actual)
            torch.testing.assert_close(replay, actual, atol=1e-7, rtol=0.)
        samples.append(points)
    torch.testing.assert_close((samples[1]-samples[0])/2e-6, dv, atol=1e-6, rtol=0.)


def local_drill():
    model = dc.Model()
    y = model.param("offset", 0.)
    floor = model.param("floor", -4.25)
    stock = model.cylinder(5., 16., segments=48)
    tool = model.cylinder(1.5, 10.+floor, segments=48).translate(0., 0., -10.)
    tool = tool.rotate(0., 90., 19.).translate(0., y, 8.)
    return model.compile(stock.blind_drill(tool))


@pytest.mark.parametrize("station, h, slope", [
    (None, 5e-6, -math.pi*1.5**2),
    # Lateral rates from integration of the stock chord over the tool disk.
    (10.5, 5e-6, .1897824767116746),
    (11.5, 5e-5, .4543847532884),
])
def test_blind_drill_local_sampling(station, h, slope):
    p = local_drill()
    pitch = math.tau/math.ceil(math.pi/math.acos(1.-.001/5.))
    if station is None:
        x, parameter = (0., -4.25), 1
    else:
        y = 5.*math.sin(station*pitch)*math.cos(.5*pitch)-1.5-10.*pitch
        x, parameter = (y, -4.4), 0
    builds = []
    for sign in (-1., 1.):
        t = torch.tensor(x, dtype=torch.float64)
        t[parameter] += sign*h
        t.requires_grad_()
        v, f, n, a, _, meta = p.forward_with_normals(
            t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
        v0, v1, v2 = v[f.long()].unbind(1)
        volume = (v0*torch.cross(v1, v2, dim=1)).sum()/6.
        grad, = torch.autograd.grad(volume, t)
        assert abs(float(grad[1])/(-math.pi*1.5**2)-1.) < .01
        builds.append((t.tolist(), v, n, f, a, meta, volume.item()))
    left, right = builds
    assert left[5].signature == right[5].signature
    assert left[5].handle.same_mesh_layout(right[5].handle)
    assert torch.equal(left[3], right[3]) and torch.equal(left[4], right[4])
    for (q, v, n, *_), other in zip(builds, reversed(builds), strict=True):
        handle = other[5].handle
        for expected, evaluate in ((v, handle.evaluate_frozen_f64_bytes),
                                   (n, handle.evaluate_frozen_normals_f64_bytes)):
            replay = torch.frombuffer(bytearray(evaluate(q)), dtype=v.dtype).reshape_as(expected)
            torch.testing.assert_close(replay, expected, atol=1e-7, rtol=0.)
    assert abs((right[6]-left[6])/(2.*h)/slope-1.) < .01

    center = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    v, _, n, _, _, meta = p.forward_with_normals(
        center, circle_segments=48, height_segments=1, mesh_dtype=center.dtype, retain_handle=True)
    rng = torch.Generator().manual_seed(289)
    for index, actual, evaluate in (
        (1, v, meta.handle.evaluate_frozen_f64_bytes),
        (2, n, meta.handle.evaluate_frozen_normals_f64_bytes),
    ):
        weight = torch.randn(actual.shape, generator=rng, dtype=actual.dtype)/len(actual)
        rate, = torch.autograd.grad((actual*weight).sum(), center, retain_graph=index == 1)
        samples = []
        for end in (left, right):
            assert meta.handle.same_mesh_layout(end[5].handle)
            samples.append(torch.frombuffer(bytearray(evaluate(end[0])), dtype=actual.dtype).reshape_as(actual))
        for minus, plus in ((left[index], right[index]), samples):
            fd = (plus-minus)/(2.*h)
            torch.testing.assert_close(rate[parameter], (weight*fd).sum(), atol=1e-6, rtol=0.)
            if index == 1:
                raw = meta.handle.forward_velocities_bytes(parameter)
                velocity = torch.frombuffer(bytearray(raw), dtype=actual.dtype).reshape_as(actual)
                torch.testing.assert_close(velocity, fd, atol=1e-6, rtol=0.)


def test_blind_drill_rejects_through_or_unresolved_floor(tmp_path):
    p = local_drill()
    handle = p.capture([0., -4.25])
    for values in ([0., -5.1], [0., 10.], [3.49, 0.]):
        with pytest.raises(dc.CadBuildError, match="blind_drill"):
            p.export_step(values, tmp_path/"bad.step")
        assert not (tmp_path/"bad.step").exists()
        with pytest.raises(dc.SolidGradError):
            handle.evaluate_frozen_f64_bytes(values)


@pytest.mark.parametrize("big, radius, offset, spin", [
    (4., 1.75, 0., 19.),
    (4., 1.75, .35, 19.),
    (4.310994742729104, 1.403057477196628, .2351242247996656, 40.739408802254346),
])
def test_fixed_blind_drill_short_wall(big, radius, offset, spin):
    # A floor sampled eight times more sparsely than the rim either
    # lost an entire strip or flipped one triangle in these cuts.
    m = dc.Model()
    floor = m.param("floor", -math.sqrt(big**2-(offset+radius)**2)+.001)
    bar = m.cylinder(big, 16., segments=48)
    tool = m.cylinder(radius, 10.+floor, segments=48).translate(0., 0., -10.)
    tool = tool.rotate(0., 90., spin).translate(0., offset, 8.)
    p = m.compile(bar.blind_drill(tool).rotate(13., 0., 0.).translate(-2., 0., 0.))
    t = p.initial_theta(dtype=torch.float64)
    v, f, n, a, *_ = p.forward_with_normals(t, circle_segments=48, height_segments=1, mesh_dtype=t.dtype)
    grad, = torch.autograd.grad(checked_volume(v, f, n, a), t)
    assert abs(float(grad[0])/(-math.pi*radius**2)-1.) < .01


def test_blind_drill_requires_a_new_cut(tmp_path):
    # An earlier operation's verified floor cannot certify a disjoint tool.
    m = dc.Model()
    r = m.param("radius", 1.5)
    stock = m.cylinder(5., 16., segments=48)
    tool = m.cylinder(r, 10., segments=48).translate(0., 0., -10.)
    tool = tool.rotate(0., 90., 19.).translate(0., 0., 8.)
    first = stock.blind_drill(tool)
    far = tool.translate(0., 20., 0.)
    for part in (stock.blind_drill(far), first.blind_drill(far), m.cube(4., 4., 4.).blind_drill(tool)):
        with pytest.raises(dc.CadBuildError, match="blind_drill"):
            m.compile(part).export_step([1.5], tmp_path/"bad.step")
        assert not (tmp_path/"bad.step").exists()


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("sign", [1, -1])
def test_blind_drill_inclined_tip_motion(sign, reverse):
    # Centre the upper tip at a refined stock station. At each endpoint
    # it lies on a different side of the cap vertex.
    big, radius = 5., 1.5
    pitch = math.tau/(24*math.ceil(math.pi/math.acos(1.-.001/big)))
    y = big*math.sin(round(math.asin(1.85/big)/pitch)*pitch)-radius
    m = dc.Model()
    offset = m.param("offset", y)
    stock = m.cylinder(big, 16., segments=48)
    tool = m.cylinder(radius, 9., segments=48).translate(0., 0., 1. if reverse else -10.)
    axis = -sign if reverse else sign
    tool = tool.rotate(0., axis*90.-23., 37.).translate(0., offset, 8.)
    p = m.compile(stock.blind_drill(tool))
    center = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(t):
        return p.forward_with_normals(t, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, a, _, meta = sample(center)
    handle = meta.handle
    velocity = torch.frombuffer(bytearray(handle.forward_velocities_bytes(0)), dtype=v.dtype).reshape_as(v)
    generator = torch.Generator().manual_seed(289)
    weights = torch.randn(n.shape, generator=generator, dtype=n.dtype)/len(n)
    normal_rate, = torch.autograd.grad((n*weights).sum(), center)
    h = 5e-5
    endpoints = []
    for side in (1, -1):
        t = center.detach()+side*h
        w, g, normals, indices, _, fresh = sample(t)
        assert meta.signature == fresh.signature and handle.same_mesh_layout(fresh.handle)
        assert torch.equal(g, f) and torch.equal(indices, a)
        checked_volume(w, g, normals, indices)
        for raw, actual in ((handle.evaluate_frozen_f64_bytes(t.tolist()), w),
                            (handle.evaluate_frozen_normals_f64_bytes(t.tolist()), normals)):
            replay = torch.frombuffer(bytearray(raw), dtype=w.dtype).reshape_as(actual)
            torch.testing.assert_close(replay, actual, atol=1e-7, rtol=0.)
        endpoints.append((w, normals))
    (vp, np), (vm, nm) = endpoints
    torch.testing.assert_close(velocity, (vp-vm)/(2*h), atol=1e-6, rtol=0.)
    torch.testing.assert_close(normal_rate[0], (weights*(np-nm)).sum()/(2*h), atol=1e-6, rtol=0.)
    with pytest.raises(dc.TopologyChangedError):
        handle.evaluate_frozen_f64_bytes([y+.1])


def test_blind_drill_reference_persistence_and_legacy_input():
    p = local_drill()
    spec = json.loads(p.spec_json)
    node = spec["nodes"][spec["output"]]
    assert node["reference"] == [0., -4.25]
    program = type(p.rust_program)
    restored = program.from_json(p.spec_json)
    t = [5e-5, -4.25]

    def compare(left, right):
        # Independent programs cannot share handles, even when all
        # geometry and face assignments match after deserialization.
        assert not left.same_mesh_layout(right)
        assert left.signature == right.signature
        assert left.vertices_f64_bytes() == right.vertices_f64_bytes()
        assert left.triangles_u32_bytes() == right.triangles_u32_bytes()
        assert left.corner_normals_f64_bytes() == right.corner_normals_f64_bytes()
        assert left.attr_triangles_u32_bytes() == right.attr_triangles_u32_bytes()
        assert left.triangle_faces_u32_bytes() == right.triangle_faces_u32_bytes()

    compare(restored.capture(t, 48, 1), p.capture(t, circle_segments=48, height_segments=1))
    node["reference"] = [0.]
    with pytest.raises(dc.SolidGradError, match="invalid reference"):
        program.from_json(json.dumps(spec))

    # Invalid initial tool height cannot provide anchors. It must not
    # block a valid later edit or suppress errors at the actual height.
    node["reference"] = [0., -12.]
    fallback = program.from_json(json.dumps(spec))
    with pytest.raises(dc.CadBuildError):
        fallback.capture(node["reference"], 48, 1)
    del node["reference"]
    legacy = program.from_json(json.dumps(spec))
    compare(fallback.capture(t, 48, 1), legacy.capture(t, 48, 1))


def test_blind_drill_translated_partition_rejects_stale_geometry():
    # Both cap connections advance by one station. Face, vertex and
    # triangle counts survive, but frozen corner normals no longer fit.
    big, radius = 5.594551081820093, 1.3315283268081064
    y = -.268338671930372
    m = dc.Model()
    offset = m.param("offset", y)
    stock = m.cylinder(big, 16., segments=48)
    tool = m.cylinder(radius, 10.77771178049701, segments=48).translate(0., 0., -10.)
    tool = tool.rotate(0., -90.+24.593486824533723, 14.181031132545202).translate(0., offset, 8.)
    p = m.compile(stock.blind_drill(tool))
    pitch = math.tau/(24*math.ceil(math.pi/math.acos(1.-.001/big)))
    h = big*pitch/32.
    handle = p.capture([y], circle_segments=48, height_segments=1)
    near = p.capture([y+.95*h], circle_segments=48, height_segments=1)
    assert handle.same_mesh_layout(near)
    q = [y+1.05*h]
    far = p.capture(q, circle_segments=48, height_segments=1)
    assert handle.num_vertices == far.num_vertices and handle.num_triangles == far.num_triangles
    assert not handle.same_mesh_layout(far) and handle.signature != far.signature
    for old, theta in ((handle, q), (far, [y])):
        with pytest.raises(dc.TopologyChangedError):
            old.evaluate_frozen_f64_bytes(theta)
        with pytest.raises(dc.TopologyChangedError):
            old.evaluate_frozen_normals_f64_bytes(theta)


@pytest.mark.parametrize("motion", ["stock", "grid", "tool", "tilt", "frame"])
def test_blind_drill_stock_meridian(motion):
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
    else:
        tool = tool.rotate(0., 0., -angle)
    cut = stock.blind_drill(tool)
    if motion == "grid":
        cut = cut.rotate(0., 0., angle)
    elif motion == "frame":
        cut = cut.rotate(-angle, 0., 0.).rotate(0., -27., 0.).rotate(0., 0., 39.)
    p = m.compile(cut)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, a, _, meta = sample(t)
    h = meta.handle
    assert h.analytical_seeding_stats()["full_fallback_params"] == 0
    assert h.analytical_seeding_stats()["local_probe_steps"] == 0
    dv = torch.frombuffer(bytearray(h.forward_velocities_bytes(0)), dtype=t.dtype).reshape_as(v)
    rng = torch.Generator().manual_seed(289)
    w, z = [torch.randn(q.shape, generator=rng, dtype=t.dtype)/len(q) for q in (v, n)]
    gv, = torch.autograd.grad((v*w).sum(), t, retain_graph=True)
    gn, = torch.autograd.grad((n*z).sum(), t)
    torch.testing.assert_close(gv[0], (dv*w).sum(), atol=1e-9, rtol=0.)
    invariant = motion in ("stock", "grid", "frame")
    if invariant:
        assert dv.abs().max() < 1e-10
    else:
        assert dv.abs().max() > .01
    step = 1e-5
    ends = []
    for delta in ([-step, step, 19., 91.] if invariant else [-step, step]):
        u = t.detach()+delta
        q, g, r, b, _, fresh = sample(u)
        assert meta.signature == fresh.signature and h.same_mesh_layout(fresh.handle)
        assert torch.equal(f, g) and torch.equal(a, b)
        if invariant:
            torch.testing.assert_close(v, q, atol=1e-8, rtol=0.)
            torch.testing.assert_close(n, r, atol=1e-8, rtol=0.)
        for raw, actual in ((h.evaluate_frozen_f64_bytes(u.tolist()), q),
                            (h.evaluate_frozen_normals_f64_bytes(u.tolist()), r)):
            replay = torch.frombuffer(bytearray(raw), dtype=t.dtype).reshape_as(actual)
            torch.testing.assert_close(replay, actual, atol=1e-7, rtol=0.)
        ends.append((q, r))
    (lo, nl), (hi, nh) = ends[:2]
    torch.testing.assert_close(dv, (hi-lo)/(2*step), atol=1e-6, rtol=0.)
    torch.testing.assert_close(gn[0], ((nh-nl)*z).sum()/(2*step), atol=1e-6, rtol=0.)


@pytest.mark.parametrize("azimuth", [19., 117., -154., -56.])
def test_blind_drill_axis_motion_in_world_coordinates(azimuth):
    # Turning only the cutter around the tilted stock's axis turns the
    # entire sampled part. Test the physical rate without undoing it.
    m = dc.Model()
    angle = m.param("angle", azimuth)
    origin = (31., -12., 9.)
    stock = m.cylinder(5., 16., segments=48).rotate(-24., 37., 8.).translate(*origin)
    tool = m.cylinder(1.5, 10., segments=48).translate(0., 0., -10.)
    tool = tool.rotate(0., 73., 19.).translate(0., .35, 8.)
    tool = tool.rotate(-24., 37., angle).translate(*origin)
    p = m.compile(stock.blind_drill(tool))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, _, n, _, _, meta = p.forward_with_normals(t, circle_segments=48, height_segments=1,
                                                  mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    assert h.analytical_seeding_stats()["full_fallback_params"] == 0
    assert h.analytical_seeding_stats()["local_probe_steps"] == 0
    a, b = map(math.radians, (-24., 37.))
    axis = t.new_tensor([math.sin(b), -math.sin(a)*math.cos(b), math.cos(a)*math.cos(b)])
    omega = axis*(math.pi/180.)
    dv = torch.linalg.cross(omega.expand_as(v), v-t.new_tensor(origin))
    dn = torch.linalg.cross(omega.expand_as(n), n)
    speed = torch.frombuffer(bytearray(h.forward_velocities_bytes(0)), dtype=t.dtype).reshape_as(v)
    torch.testing.assert_close(speed, dv, atol=1e-8, rtol=0.)
    rng = torch.Generator().manual_seed(289)
    for value, rate in ((v, dv), (n, dn)):
        w = torch.randn(value.shape, generator=rng, dtype=t.dtype)/len(value)
        gradient, = torch.autograd.grad((w*value).sum(), t, retain_graph=value is v)
        torch.testing.assert_close(gradient[0], (rate*w).sum(), atol=1e-9, rtol=0.)
