"""Moving floors and shoulders must participate in both volume and first moments."""
import math

import solidgrad as dc
import pytest
import torch

from tests.occt import assert_same


@pytest.mark.parametrize("bottom", [False, True])
@pytest.mark.parametrize("through", [False, True])
def test_floor_and_shoulder_rates(bottom, through):
    m = dc.Model()
    depth = m.param("depth", 3.)
    h = m.param("height", 10.)
    x = m.param("x", 6.)
    stock = m.cube(20., 15., h)
    part = stock - m.cylinder(3., depth+1.).translate(x, 6., -1. if bottom else h-depth)
    if through:
        part = part - m.cylinder(1., h+2.).translate(x, 6., -1.)
    p = m.compile(part)
    t = p.initial_theta(dtype=torch.float64)
    a = p.plate_moments(t, circle_segments=24)
    b = p.plate_moments(t, circle_segments=48)
    torch.testing.assert_close(a, b, rtol=0., atol=1e-9)
    radius_sq = float(through)
    shoulder = math.pi*(9.-radius_sq)
    removed = math.pi*10.*radius_sq+3.*shoulder
    assert a[0].item() == pytest.approx(3000.-removed, abs=1e-9)
    dv, = torch.autograd.grad(a[0], t, retain_graph=True)
    assert dv.tolist() == pytest.approx([-shoulder, 300.-math.pi*radius_sq, 0.], abs=1e-9)
    mx, = torch.autograd.grad(a[1], t, retain_graph=True)
    mz, = torch.autograd.grad(a[3], t)
    assert mx[2].item() == pytest.approx(-removed, abs=1e-9)
    assert mz[0].item() == pytest.approx(-shoulder*(3. if bottom else 7.), abs=1e-9)
    assert torch.autograd.gradcheck(p.plate_moments, t, eps=1e-5, atol=1e-6)


@pytest.mark.parametrize("kind", ["side", "overlap", "clipped_floor"])
def test_partial_walls(kind, tmp_path):
    m = dc.Model()
    r = m.param("r", 3.)
    part = m.cube(20., 15., 10.)
    part = part - m.cylinder(r, 4.).translate(1. if kind == "side" else 6., 6., 7.)
    if kind == "overlap":
        part = part - m.cylinder(2., 4.).translate(10., 6., 7.)
    elif kind == "clipped_floor":
        part = part - m.cube(2., 2., 12.).translate(5., 5., -1.)

    def reference(cq):
        w = cq.Workplane().box(20., 15., 10., centered=False)
        w = w.cut(cq.Workplane().circle(3.).extrude(4.).translate((1. if kind == "side" else 6., 6., 7.)))
        if kind == "overlap":
            w = w.cut(cq.Workplane().circle(2.).extrude(4.).translate((10., 6., 7.)))
        elif kind == "clipped_floor":
            w = w.cut(cq.Workplane().box(2., 2., 12., centered=False).translate((5., 5., -1.)))
        return w

    assert_same(m.compile(part), [3.], reference, tmp_path/"part.step")


@pytest.mark.parametrize("rounded", [False, True])
def test_blind_floor_fan_follows_the_material_rim(rounded):
    m = dc.Model()
    radius = m.param("radius", 2.75)
    tilt = m.param("tilt", 17.)
    plate = m.cube(20., 15., 10.)
    if rounded:
        plate = plate.fillet_edges(1.5, direction=(0., 0., 1.))
    plate = plate - m.cylinder(radius, 4.).translate(5., 6., 7.)
    p = m.compile(plate.rotate(tilt, 0., 0.).translate(0., 2., 0.))
    q = p.initial_theta(dtype=torch.float64)
    h = p.capture(q, circle_segments=48)
    for step in ((1e-5, 0.), (0., -5e-6)):
        edited = q.detach()+q.new_tensor(step)
        v, _, _, _, _, meta = p.forward_with_normals(
            edited, circle_segments=48, mesh_dtype=q.dtype, retain_handle=True)
        assert h.same_mesh_layout(meta.handle)
        replay = h.evaluate_frozen_f64_bytes(edited.tolist())
        ref = torch.frombuffer(bytearray(replay), dtype=q.dtype).reshape(-1, 3)
        torch.testing.assert_close(v, ref, atol=1e-7, rtol=0.)


def test_counterbore_preserves_oriented_triangle_order():
    # Seed 963481, lower counterbores on the second two-hole plate.
    m = dc.Model()
    head = m.param("head", 3.0870810214964557)
    plate = m.cube(20., 15., 10.)
    for x, y in [(5., 6.), (15., 9.)]:
        center = (x+0.2442347606998181, y, -1.)
        plate = plate - m.cylinder(1.0038664150360477, 12.).translate(*center)
        plate = plate - m.cylinder(head, 6.035209671374869).translate(*center)
    p = m.compile(plate.rotate(-22.617606603620942, 0., 0.).translate(0., 4.328520310607372, 0.))
    q = p.initial_theta(dtype=torch.float64)
    base = p.capture(q, circle_segments=48)
    for h in (1e-5, -1e-5):
        assert base.same_mesh_layout(p.capture(q+h, circle_segments=48))
