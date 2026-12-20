"""A fully enclosed through cut has a separate inner wire on each cap."""
from collections import Counter
import math

import pytest
import torch

import solidgrad as dc
from tests.geometry.test_rim_clearance import cut, vectors


def cap_loops(vertices, faces, z):
    """Return the two oriented loops on a triangulated end of the plate."""
    cap = faces[((vertices[faces, 2]-z).abs() < 1e-8).all(1)]
    a, b, c = vertices[cap].unbind(1)
    sign = 1. if z else -1.
    assert (sign*torch.linalg.cross(b-a, c-a)[:, 2] > 0.).all()
    directed = Counter((i, j) for tri in cap.tolist() for i, j in zip(tri, tri[1:]+tri[:1]))
    boundary = [(i, j) for i, j in directed if not directed[j, i]]
    edges = dict(boundary)
    assert len(edges) == len(set(edges.values())) == len(boundary)
    loops = {}
    while edges:
        i = start = next(iter(edges))
        ring = []
        while i in edges:
            ring.append(i)
            i = edges.pop(i)
        assert i == start and len(ring) >= 3
        xy = vertices[ring, :2]
        xy = xy-xy[0]
        area = (xy[:, 0]*xy[:, 1].roll(-1)-xy[:, 1]*xy[:, 0].roll(-1)).sum()/2.
        assert area != 0.
        key = "outer" if sign*area > 0. else "inner"
        assert key not in loops
        loops[key] = ring
    assert set(loops) == {"outer", "inner"}
    return loops


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("scale,angle,shift,gap", [
    (.5, -31.839969805538416, -.14897567965776398, 2.5e-7),
    (1., -18.666021677387555, .6630107701912002, 1e-6),
    (3., -23.039937300544125, -.47411771665638636, 7.5e-7),
])
def test_matched_inward_edit(scale, angle, shift, gap, reverse):
    p = cut(-gap, reverse, scale, shift, angle)
    t = p.initial_theta(dtype=torch.float64)
    prev = p.capture(t, circle_segments=48)
    t = (t.detach()-t.new_tensor([0., 2.*gap])).requires_grad_()
    with pytest.raises(dc.TopologyChangedError):
        prev.evaluate_frozen_f64_bytes(t.tolist())

    v, f, n, attr, _, meta = p.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    directed = Counter((a, b) for tri in f.tolist() for a, b in zip(tri, tri[1:]+tri[:1]))
    assert all(i != j and count == directed[j, i] == 1 for (i, j), count in directed.items())
    r, x = t.detach().tolist()
    wall = 12.*scale
    for z in (0., 10.*scale):
        loops = cap_loops(v.detach(), f.long(), z)
        assert len(loops["outer"]) == 4
        inner = loops["inner"]
        tip = inner[int(v.detach()[inner, 0].argmax())]
        q = t.new_tensor([x+r, 5.*scale+shift, z])
        torch.testing.assert_close(v[tip], q, atol=1e-8, rtol=0.)
        assert float(wall-v[tip, 0].detach()) == pytest.approx(gap, abs=1e-10)
        gradient, = torch.autograd.grad(v[tip, 0], t, retain_graph=True)
        torch.testing.assert_close(gradient, t.new_ones(2), rtol=0., atol=1e-7)
        for j in range(2):
            speed = vectors(h.forward_velocities_bytes(j))[tip]
            torch.testing.assert_close(speed, t.new_tensor([1., 0., 0.]), atol=1e-7, rtol=0.)
        normals = n[attr[f == tip].long().unique()]
        assert (normals-t.new_tensor([-1., 0., 0.])).norm(dim=1).min() < 1e-8
    m = p.plate_moments(t, circle_segments=48, pre_captured=h)
    expected = 10.*scale*(120.*scale**2-math.pi*r*r/2.)
    assert float(m[0].detach()) == pytest.approx(expected, rel=1e-10)
    slope, = torch.autograd.grad(m[0], t)
    torch.testing.assert_close(slope, t.new_tensor([-10.*scale*math.pi*r, 0.]), rtol=0., atol=1e-8)


@pytest.mark.parametrize("reverse", [False, True])
def test_minimum_clearance_sample_does_not_split_step_arc(tmp_path, reverse):
    cq = pytest.importorskip("cadquery")
    p = cut(2.5e-7, reverse, angle=-31.)
    t = p.initial_theta(dtype=torch.float64)
    path = tmp_path/"thin.step"
    h = p.capture(t, circle_segments=48)
    p.export_step(t, path)
    for retained in (False, True):
        if retained:
            path.write_bytes(h.export_step_bytes())
        solid = cq.importers.importStep(str(path)).val()
        assert solid.isValid() and len(solid.Solids()) == 1
        walls = [f for f in solid.Faces() if f.geomType() == "CYLINDER"]
        assert len(walls) == 2
        spans = sorted(f.Area()/17. for f in walls)
        assert spans == pytest.approx([math.radians(73.), math.radians(107.)], abs=1e-8)
        caps = [f for f in solid.Faces() if f.geomType() == "PLANE" and abs(f.normalAt().z) > .99]
        assert [len(f.Wires()) for f in caps] == [2, 2]
