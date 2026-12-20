"""An untrimmed plane near a circular rim need not constrain its motion."""
import math

import pytest
import torch

import solidgrad as dc


def cut(gap, reverse, scale=1., shift=0., angle=-21.):
    model = dc.Model()
    radius = 1.7*scale
    r = model.param("radius", radius)
    x = model.param("x", 12.*scale-radius-gap)
    start = -r if reverse else r
    a = math.radians(73.)
    path = model.sketch().move_to(start, 0.)
    path.arc_to(r*math.cos(a), r*math.sin(a), center=(0., 0.), ccw=not reverse)
    path.arc_to(-start, 0., center=(0., 0.), ccw=not reverse).close()
    tool = path.extrude(12.*scale).rotate(0., 0., angle).translate(x, 5.*scale+shift, -scale)
    return model.compile(model.cube(12.*scale, 10.*scale, 10.*scale)-tool)


def vectors(data):
    return torch.frombuffer(bytearray(data), dtype=torch.float64).reshape(-1, 3)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("gap", [5e-5, 1e-5, -1e-2])
def test_wall_clearance(gap, reverse):
    program = cut(gap, reverse)
    t = program.initial_theta(dtype=torch.float64)
    v, _, _, _, _, meta = program.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    r, cx = t.detach().tolist()
    if gap > 0.:
        # At the rightmost point, changes of phase have no x component.
        point, component = [cx+r, 5., 0.], 0
        expected = [1., 1.]
    else:
        # At a crossing the stock limits x. The circle determines y.
        dy = math.sqrt(r*r - (12.-cx)**2)
        point, component = [12., 5.+dy, 0.], 1
        expected = [r/dy, (12.-cx)/dy]
    d, i = (v.detach()-t.new_tensor(point)).norm(dim=1).min(0)
    assert d < 1e-8
    grad, = torch.autograd.grad(v[i, component], t)
    torch.testing.assert_close(grad, t.new_tensor(expected), atol=1e-7, rtol=0.)
    for j in range(2):
        velocity = vectors(h.forward_velocities_bytes(j))[i]
        assert abs(float(velocity[component])-expected[j]) < 1e-7
        if gap < 0.:
            assert abs(float(velocity[0])) < 1e-9
        delta = torch.zeros_like(t)
        delta[j] = 1e-6
        plus, minus = [vectors(h.evaluate_frozen_f64_bytes(q.tolist()))[i, component]
                       for q in (t+delta, t-delta)]
        assert abs(float((plus-minus)/2e-6)-expected[j]) < 1e-6


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("overlap,angle,shift", [
    (1e-5, -21., 0.), (5e-5, -21., 0.), (1e-4, -21., 0.),
    (6e-6, -17., .846609721826658), (6e-6, -39., .6611402336278323),
    (6e-6, -61., -.6617087201589023), (.1, -21., 0.),
])
def test_shallow_crossing_removes_strip_between_generators(overlap, reverse, angle, shift):
    from collections import Counter

    program = cut(-overlap, reverse, angle=angle, shift=shift)
    t = program.initial_theta(dtype=torch.float64)
    v, faces, _, _, _, meta = program.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    directed = Counter((a, b) for tri in faces.tolist() for a, b in zip(tri, tri[1:] + tri[:1]))
    assert all(a != b and n == 1 and directed[b, a] == 1 for (a, b), n in directed.items())
    # No triangle on the side plane may cover the mouth of the opening.
    r, cx = t.detach().tolist()
    d = 12.-cx
    dy = math.sqrt(r*r-d*d)
    triangles = v.detach()[faces.long()]
    side = triangles[((triangles[:, :, 0]-12.).abs() < 1e-9).all(1)]
    assert len(side) >= 4
    assert ((side[:, :, 1].mean(1)-(5.+shift)).abs() >= dy-1e-9).all()
    for sign in (-1., 1.):
        for z in (0., 10.):
            point = t.new_tensor([12., 5.+shift+sign*dy, z])
            dist, idx = (v.detach()-point).norm(dim=1).min(0)
            assert dist < 1e-8
            expected = sign*t.new_tensor([r/dy, d/dy])
            grad, = torch.autograd.grad(v[idx, 1], t, retain_graph=True)
            torch.testing.assert_close(grad, expected, atol=1e-7, rtol=0.)
            for i in range(2):
                speed = vectors(meta.handle.forward_velocities_bytes(i))[idx]
                torch.testing.assert_close(speed, t.new_tensor([0., expected[i], 0.]), atol=1e-7, rtol=0.)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("scale,angle,shift", [
    (.5, -31.839969805538416, -.14897567965776398),
    (1., -18.666021677387555, .6630107701912002),
    (3., -23.039937300544125, -.47411771665638636),
])
@pytest.mark.parametrize("depth", [2.5e-7, 5e-7, 1e-6])
def test_near_tangent_opening_tracks_two_distinct_generators(scale, angle, shift, depth, reverse):
    from collections import Counter

    program = cut(-depth, reverse, scale=scale, angle=angle, shift=shift)
    t = program.initial_theta(dtype=torch.float64)
    v, f, n, attr, _, meta = program.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    pairs = Counter((a, b) for tri in f.tolist() for a, b in zip(tri, tri[1:]+tri[:1]))
    assert all(a != b and count == pairs[b, a] == 1 for (a, b), count in pairs.items())
    wall, cy = 12.*scale, 5.*scale+shift
    r, x = t.detach().tolist()
    d = wall-x
    s = math.sqrt((r-d)*(r+d))
    tri = v.detach()[f.long()]
    side = tri[((tri[:, :, 0]-wall).abs() < 1e-9).all(1)]
    assert len(side) >= 4
    y = side[:, :, 1]-cy
    assert ((y.min(1).values >= s-1e-8) | (y.max(1).values <= -s+1e-8)).all()
    h = meta.handle
    speeds = [vectors(h.forward_velocities_bytes(j)) for j in (0, 1)]
    for z in (0., 10.*scale):
        for sign in (-1., 1.):
            q = t.new_tensor([wall, cy+sign*s, z])
            distance, i = (v.detach()-q).norm(dim=1).min(0)
            assert distance < 1e-8
            expected = sign*t.new_tensor([r, d])/s
            grad, = torch.autograd.grad(v[i, 1], t, retain_graph=True)
            torch.testing.assert_close(grad, expected, rtol=1e-8, atol=1e-8)
            for j, speed in enumerate(speeds):
                torch.testing.assert_close(speed[i], t.new_tensor([0., expected[j], 0.]),
                                           rtol=1e-8, atol=1e-8)
            choices = attr[f == i].long().unique()
            normal = t.new_tensor([-d/r, -sign*s/r, 0.])
            slot = choices[(n.detach()[choices]-normal).norm(dim=1).argmin()]
            torch.testing.assert_close(n[slot], normal, rtol=0., atol=1e-8)
            dn, = torch.autograd.grad(n[slot, 1], t, retain_graph=True)
            target = -sign*t.new_tensor([d*d/(s*r*r), d/(s*r)])
            torch.testing.assert_close(dn, target, rtol=1e-8, atol=1e-8)
    # The cut becomes a closed aperture if the circle moves inside.
    with pytest.raises(dc.TopologyChangedError):
        h.evaluate_frozen_f64_bytes([r, x-2.*depth])


@pytest.mark.parametrize("scale,overlap", [
    (.5, .096), (.5, .1), (.5, .106), (.5, .108), (.5, .11),
    (1., .106), (1., .108), (1., .11), (3., .11),
])
def test_short_line_exit_preserves_both_caps(scale, overlap):
    from collections import Counter

    p = cut(-scale*overlap, False, scale=scale)
    t = p.initial_theta(dtype=torch.float64)
    v, f, _, _, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    edges = Counter((a, b) for tri in f.tolist() for a, b in zip(tri, tri[1:]+tri[:1]))
    assert all(a != b and n == 1 and edges[b, a] == 1 for (a, b), n in edges.items())
    r, x = t.detach().tolist()
    wall = 12.*scale
    d = wall-x
    half = math.sqrt(r*r-d*d)
    for z in (0., 10.*scale):
        for sign in (-1., 1.):
            end = t.new_tensor([wall, 5.*scale+sign*half, z])
            dist, i = (v.detach()-end).norm(dim=1).min(0)
            assert dist < 1e-8
            grad, = torch.autograd.grad(v[i, 1], t, retain_graph=True)
            torch.testing.assert_close(grad, sign*t.new_tensor([r, d])/half, rtol=1e-8, atol=1e-8)
    m = p.plate_moments(t, circle_segments=48, pre_captured=meta.handle)
    dv, = torch.autograd.grad(m[0], t)
    expected = 10.*scale*t.new_tensor([-r*(math.pi-2.*math.acos(d/r)), 2.*half])
    torch.testing.assert_close(dv, expected, atol=1e-8, rtol=1e-8)


@pytest.mark.parametrize("scale", [.5, 1., 3.])
@pytest.mark.parametrize("reverse", [False, True])
def test_tangent_segment_cannot_return_an_open_mesh(scale, reverse):
    p = cut(0., reverse, scale=scale)
    with pytest.raises(dc.CadBuildError):
        p.capture(p.initial_theta(dtype=torch.float64), circle_segments=48)
