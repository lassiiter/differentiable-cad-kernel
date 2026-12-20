"""Exact-mode surface intersection regressions."""

import math
from collections import Counter

import pytest
import torch

import solidgrad as dc


def test_fillet_step_corner_edges_are_circular(tmp_path):
    cq = pytest.importorskip("cadquery")
    m = dc.Model()
    p = m.compile(m.cube(60, 40, 10).fillet(2) - m.cylinder(4, 20).translate(30, 20, -5))
    path = p.export_step(p.initial_theta(), tmp_path / "rounded.step")
    shape = cq.importers.importStep(str(path)).val()
    assert shape.isValid()
    arcs = [edge for edge in shape.Edges() if edge.geomType() == "CIRCLE"
            and math.isclose(edge.radius(), 2.0, abs_tol=1e-6)]
    assert len(arcs) == 24
    assert all(math.isclose(edge.Length(), math.pi, abs_tol=1e-6) for edge in arcs)


@pytest.mark.parametrize("rows", [2, 4])
def test_drilled_fillet_has_no_unmatched_edges(rows):
    m = dc.Model()
    body = m.cube(102, 76, 22).fillet(2.6)
    for x, y, radius in [(0.21, 0.29, 4), (0.54, 0.57, 5), (0.74, 0.24, 3)]:
        body = body - m.cylinder(radius, 30, segments=24).translate(x * 102, y * 76, -4)
    program = m.compile(body.translate(-51, -38, -11))
    _, faces, _ = program.forward(program.initial_theta(), circle_segments=24, height_segments=rows)
    edges = Counter(tuple(sorted((a, b))) for tri in faces.tolist()
                    for a, b in zip(tri, tri[1:] + tri[:1]))
    assert Counter(edges.values()) == {2: len(edges)}


def test_fillet_strip_clear_of_through_hole():
    # Housing event 8, reduced to its last cut. The hole clears the
    # tangent plane of the rounded edge by over 2 mm.
    m = dc.Model()
    body = m.cube(118.7411601911446, 88.88883151549244, 25.638559946628376).fillet(2.97)
    hole = m.cylinder(4.618746422359513, 36, segments=24).translate(
        118.7411601911446 * 0.9177856250225003, 88.88883151549244 * 0.8388482190352159, -4
    )
    p = m.compile(body - hole)
    _, _, meta = p.forward(p.initial_theta())
    assert meta.all_analytic and meta.census["cylinder"] == 13


def test_rim_resolution_keeps_sampling_stable_but_rejects_open_edge_cut():
    m = dc.Model()
    r = m.param("r", 6.421687434308157)
    x = m.param("x", 30.0)
    cutter = m.cylinder(r, 18, segments=192).translate(x, 20, -4)
    p = m.compile(m.cube(60, 40, 10) - cutter)
    theta = p.initial_theta(requires_grad=False)
    _, _, meta = p.forward(theta)
    changed = theta.clone()
    changed[0] -= .002
    p.forward(changed, expected_signature=meta.signature)
    changed[1] = 59.
    with pytest.raises(dc.TopologyChangedError):
        p.forward(changed, expected_signature=meta.signature)


@pytest.mark.parametrize("scale", [1.0, 10.0])
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("subtract", [False, True])
def test_shallow_coaxial_torus_cylinder_trim(scale, reverse, subtract):
    major, minor, radius = 5.0 * scale, 2.0 * scale, 3.23 * scale
    half_height = 3.0 * scale
    # At rho=radius the torus equation has two real roots on the cylinder
    # wall, strictly between the caps. The overlap has positive volume.
    z_squared = minor**2 - (radius - major)**2
    assert 0.0 < z_squared
    assert math.sqrt(z_squared) < half_height

    model = dc.Model()
    torus = model.torus(major, minor)
    c = model.param("radius", radius)
    cylinder = model.cylinder(c, 2.0 * half_height).translate(0, 0, -half_height)
    left, right = (cylinder, torus) if reverse else (torus, cylinder)
    if subtract:
        result = torus - cylinder.rotate(180 if reverse else 0, 0, 0)
    else:
        result = left.intersection(right)
    program = model.compile(result)
    theta = program.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, meta = program.forward(theta, circle_segments=64, mesh_dtype=torch.float64)
    assert meta.all_analytic and meta.census["cylinder"] == meta.census["torus"] == 1
    a, b, d = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, d, dim=1)).sum()/6
    grad, = torch.autograd.grad(volume, theta)
    span = math.sqrt(z_squared)
    u = radius-major
    area = minor**2*math.acos(-u/minor) + u*span
    expected = 2*math.pi*(major*area - 2*span**3/3)
    if subtract:
        expected = 2*math.pi**2*major*minor**2 - expected
    assert volume.item() == pytest.approx(expected, rel=0.01)
    assert grad.item() == pytest.approx((-4 if subtract else 4)*math.pi*radius*span, rel=0.01)


@pytest.mark.parametrize("angle", [0, 0.00001, 20, 90])
@pytest.mark.parametrize("op", ["intersection", "union", "difference"])
@pytest.mark.parametrize("reverse", [False, True])
def test_torus_plane_cut_needs_certified_trim(angle, op, reverse):
    # Every central plane halves the volume. Returning a disk, the entire
    # torus or an empty solid would silently invalidate the fit and gradients.
    model = dc.Model()
    torus = model.torus(5, 2)
    box = model.cube(30, 30, 20).translate(-15, -15, -20).rotate(angle, 0, 0)
    a, b = (box, torus) if reverse else (torus, box)
    result = a - b if op == "difference" else getattr(a, op)(b)
    program = model.compile(result)
    if angle == 0 and (op == "intersection" or (op == "difference" and not reverse)):
        v, f, meta = program.forward(program.initial_theta(), circle_segments=32)
        assert meta.all_analytic and meta.census["torus"] == meta.census["plane"] == 1
        a, b, c = v[f.long()].unbind(1)
        volume = (a * torch.cross(b, c, dim=1)).sum() / 6
        assert volume.item() == pytest.approx(20 * math.pi**2, rel=0.01)
        return
    with pytest.raises(dc.CadBuildError, match="uncertified surface-surface intersection"):
        program.forward(program.initial_theta())


@pytest.mark.parametrize("inside_bore", [True, False])
def test_torus_plane_certified_clearance(inside_bore):
    model = dc.Model()
    torus = model.torus(5, 2)
    if inside_bore:
        box = model.cube(4, 4, 4).translate(-2, -2, -2)
    else:
        # Plane offset 4 exceeds the torus extent along this normal.
        box = model.cube(30, 30, 20).translate(-15, -15, -24).rotate(20, 0, 0)
    program = model.compile(torus.intersection(box))
    vertices, faces, _ = program.forward(program.initial_theta())
    assert len(vertices) == len(faces) == 0


@pytest.mark.parametrize("height", [-1., 0., 1.])
def test_axial_torus_lower_cap(height, tmp_path):
    cq = pytest.importorskip("cadquery")
    m = dc.Model()
    h = m.param("height", height)
    tool = m.cube(30, 30, 20).translate(-12, -13, h)
    p = m.compile(m.torus(5, 2).intersection(tool))
    theta = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _ = p.forward(theta, circle_segments=64, mesh_dtype=torch.float64)
    a, b, c = v[f.long()].unbind(1)
    volume = (a * torch.cross(b, c, dim=1)).sum() / 6
    grad, = torch.autograd.grad(volume, theta)
    d = math.sqrt(4 - height**2)
    assert grad.item() == pytest.approx(-20 * math.pi * d, rel=0.005)
    path = p.export_step(theta.detach(), tmp_path / "upper.step")
    shape = cq.importers.importStep(str(path)).val()
    assert shape.isValid() and len(shape.Solids()) == 1
    exact = 10 * math.pi * (4 * math.acos(height / 2) - height * d)
    assert shape.Volume(1e-9) == pytest.approx(exact, rel=1e-6)


@pytest.mark.parametrize("subtract", [False, True])
def test_axial_torus_rejects_slab(subtract):
    m = dc.Model()
    slab = m.cube(30, 30, 2).translate(-15, -15, -1)
    ring = m.torus(5, 2)
    p = m.compile(ring - slab if subtract else slab.intersection(ring))
    with pytest.raises(dc.CadBuildError, match="uncertified"):
        p.forward(p.initial_theta())


@pytest.mark.parametrize("subtract", [False, True])
def test_axial_torus_rejects_relative_tilt_derivative(subtract):
    m = dc.Model()
    angle = m.param("tilt", 0.)
    tool = m.cube(30, 30, 20).translate(-15, -15, -20).rotate(angle, 0, 0)
    ring = m.torus(5, 2)
    p = m.compile(ring - tool if subtract else ring.intersection(tool))
    v, _, meta = p.forward(p.initial_theta(requires_grad=True), retain_handle=True)
    with pytest.raises(dc.DiffError, match="tilts the cutting plane"):
        meta.handle.forward_velocities_bytes(0, 1e-6)
    with pytest.raises(dc.DiffError, match="tilts the cutting plane"):
        v.sum().backward()


def test_axial_torus_moving_wall_and_stale_signature():
    # The cutter stays fixed as the torus slides, spins and changes tube radius.
    m = dc.Model()
    r, z, spin = [m.param(name, value) for name, value in
                  (("r", 2.), ("z", -0.8), ("spin", 13.))]
    ring = m.torus(5, r).rotate(0, 0, spin).translate(0, 0, z)
    p = m.compile(m.cube(30, 30, 20).translate(-15, -15, -20).intersection(ring))
    theta = p.initial_theta(dtype=torch.float64, requires_grad=True)

    def sample(t):
        v, _, n, _, _, meta = p.forward_with_normals(t, circle_segments=24, mesh_dtype=torch.float64)
        return v, n, meta

    v, n, meta = sample(theta)
    generator = torch.Generator().manual_seed(55)
    weights = [torch.randn(x.shape, generator=generator, dtype=x.dtype) for x in (v, n)]

    def loss(u, normals):
        return (u*weights[0]).mean() + (normals*weights[1]).mean()

    g, = torch.autograd.grad(loss(v, n), theta)
    for i, step in enumerate(1e-5 * torch.eye(3, dtype=theta.dtype)):
        plus, minus = (loss(*sample(t)[:2]) for t in (theta.detach()+step, theta.detach()-step))
        assert g[i].item() == pytest.approx(((plus-minus)/2e-5).item(), abs=1e-8)
    moved = theta.detach().clone()
    moved[1] = -3.
    with pytest.raises(dc.TopologyChangedError):
        p.forward(moved, circle_segments=24, expected_signature=meta.signature)


@pytest.mark.parametrize("above", [False, True])
def test_axial_difference_tool_motion_and_edit(above, tmp_path):
    cq = pytest.importorskip("cadquery")
    m = dc.Model()
    z = m.param("z", 0.5)
    tool = m.cube(30, 30, 20).translate(-11, -12, z if above else z-20)
    p = m.compile(m.torus(5, 2) - tool)
    theta = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, meta = p.forward(theta, circle_segments=64, mesh_dtype=torch.float64)
    a, b, c = v[f.long()].unbind(1)
    volume = (a * torch.cross(b, c, dim=1)).sum() / 6
    grad, = torch.autograd.grad(volume, theta)
    sign = 1 if above else -1
    assert grad.item() == pytest.approx(sign * 20 * math.pi * math.sqrt(3.75), rel=0.005)

    # Switch short and long arcs without passing through a topological event.
    edit = theta.detach().new_tensor([-1.])
    p.forward(edit, circle_segments=64, expected_signature=meta.signature)
    path = p.export_step(edit, tmp_path / "edited.step")
    shape = cq.importers.importStep(str(path)).val()
    assert shape.isValid() and len(shape.Solids()) == 1
    h = sign * edit.item()
    exact = 10 * math.pi * (4 * math.acos(-h/2) + h * math.sqrt(4-h*h))
    assert shape.Volume(1e-9) == pytest.approx(exact, rel=1e-6)
    cap, = (face for face in shape.Faces() if face.geomType() == "PLANE")
    assert cap.normalAt().z == pytest.approx(sign)
    assert cap.Center().z == pytest.approx(edit.item())

    # Moving the tool past the torus removes both rims.
    with pytest.raises(dc.TopologyChangedError):
        p.forward(edit.new_tensor([3.*sign]), circle_segments=64, expected_signature=meta.signature)


@pytest.mark.parametrize("height", [1.99999, -1.99])
def test_thin_axial_remnant_volume_and_gradient(height):
    m = dc.Model()
    h = m.param("h", height)
    p = m.compile(m.torus(5, 2) - m.cube(30, 30, 20).translate(-15, -15, h-20))
    theta = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _ = p.forward(theta, circle_segments=64, mesh_dtype=torch.float64)
    a, b, c = v[f.long()].unbind(1)
    volume = (a * torch.cross(b, c, dim=1)).sum() / 6
    grad, = torch.autograd.grad(volume, theta)
    alpha = math.acos(height / 2)
    expected = 40 * math.pi * (alpha - math.sin(2*alpha)/2)
    assert volume.item() == pytest.approx(expected, rel=0.01, abs=0)
    assert grad.item() == pytest.approx(-20*math.pi*math.sqrt(4-height**2), rel=0.01)


@pytest.mark.parametrize("op", ["intersection", "reverse", "difference"])
@pytest.mark.parametrize("radius, length, shift, tilt, z", [
    (5., 2., 0., 0., 0.), (5., 6., 0.01, 0., 0.), (5., 6., 0., 1e-5, 0.),
    (3., 6., 0., 0., 0.), (7., 6., 0., 0., 0.), (5., 6., 0., 0., 2.),
    (5., 6., 0., 0., -2.), (5., 6., 0., 0., 1.),
])
def test_uncertified_cylinder_torus_cuts(radius, length, shift, tilt, z, op):
    m = dc.Model()
    tool = m.cylinder(radius, length).translate(shift, 0, z-length/2).rotate(tilt, 0, 0)
    ring = m.torus(5, 2)
    if op == "difference":
        result = ring - tool
    else:
        result = tool.intersection(ring) if op == "reverse" else ring.intersection(tool)
    p = m.compile(result)
    with pytest.raises(dc.CadBuildError, match="uncertified"):
        p.forward(p.initial_theta())


@pytest.mark.parametrize("op", ["reverse_difference", "union"])
def test_out_of_scope_coaxial_topology(op):
    m = dc.Model()
    tool = m.cylinder(5., 12.).translate(0, 0, -6.)
    ring = m.torus(5., 2.)
    p = m.compile(tool - ring if op == "reverse_difference" else ring.union(tool))
    with pytest.raises(dc.CadBuildError, match="uncertified"):
        p.forward(p.initial_theta())


@pytest.mark.parametrize("subtract", [False, True])
@pytest.mark.parametrize("tilt", [False, True])
def test_coaxial_trim_rejects_axis_breaking_derivatives(tilt, subtract):
    m = dc.Model()
    t = m.param("motion", 0.)
    tool = m.cylinder(4., 12.).translate(0, 0, -6.)
    tool = tool.rotate(t, 0, 0) if tilt else tool.translate(t, 0, 0)
    ring = m.torus(5., 2.)
    p = m.compile(ring - tool if subtract else ring.intersection(tool))
    v, _, meta = p.forward(p.initial_theta(requires_grad=True), retain_handle=True)
    error = "tilts the cylinder" if tilt else "moves the cylinder off"
    with pytest.raises(dc.DiffError, match=error):
        meta.handle.forward_velocities_bytes(0, 1e-6)
    with pytest.raises(dc.DiffError, match=error):
        v.sum().backward()


@pytest.mark.parametrize("subtract", [False, True])
@pytest.mark.parametrize("flip", [0., 180.])
def test_coaxial_strip_follows_ring_under_edits(flip, subtract, tmp_path):
    cq = pytest.importorskip("cadquery")
    m = dc.Model()
    C = m.param("C", 4.)
    shift = m.param("shift", 1.)
    spin = m.param("spin", 17.)
    torus = m.torus(5., 2.).rotate(0, 0, 32.)
    tool = m.cylinder(C, 12.).translate(0, 0, shift-6).rotate(flip, 0, 0).rotate(0, 0, spin)
    p = m.compile(torus - tool if subtract else tool.intersection(torus))
    theta = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, n, nf, ids, meta = p.forward_with_normals(
        theta, mesh_dtype=torch.float64, retain_handle=True)
    # Two triangles per column of the closing strip, each with radial corner normals.
    side = ids == ids[-1]
    assert side.sum().item() == 48
    radial = v[f[side].long(), :2]/4
    torch.testing.assert_close(n[nf[side].long(), :2], -radial if subtract else radial)
    loss = v[::3].sum() + n[1::4].sum()
    grad, = torch.autograd.grad(loss, theta)
    assert grad[1:].abs().max().item() < 1e-9
    # Cross the center of the tube then check the exported wall.
    edit = theta.detach().new_tensor([6.5, -1., 121.])
    with pytest.raises(dc.SolidGradError, match="theta differs"):
        p.forward_with_normals(edit, pre_captured=meta.handle)
    p.forward(edit, expected_signature=meta.signature)
    path = p.export_step(edit, tmp_path / "long.step")
    shape = cq.importers.importStep(str(path)).val()
    assert shape.isValid() and len(shape.Solids()) == 1
    side, = (face for face in shape.Faces() if face.geomType() == "CYLINDER")
    assert side.Area() == pytest.approx(4*math.pi*6.5*math.sqrt(4-1.5**2), rel=1e-6)
    normal, point = side.normalAt(.5, .5)
    assert normal.dot(point) == pytest.approx(-6.5 if subtract else 6.5)
    rings = [edge for edge in side.Edges() if edge.IsClosed()]
    assert len(rings) == 2 and all(e.radius() == pytest.approx(6.5) for e in rings)
