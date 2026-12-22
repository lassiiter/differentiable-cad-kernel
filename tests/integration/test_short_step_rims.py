"""Transverse cuts retain circular edges down to a single chord."""
import math

import pytest
import torch

from tests.geometry.test_half_disc_cuts import cut


def rim_intervals(shape, spec):
    """Measure horizontal wall edges after undoing the part placement."""
    tilt = math.radians(spec.get("tilt", 0.))
    shift = 2. if "tilt" in spec else 0.
    scale = spec["scale"]
    cx = 10.3*scale - spec["gap"]
    cy = 5.*scale + spec["shift"]

    def local(point):
        x, y, z = point.toTuple()
        return (x-shift-cx, y*math.cos(tilt)+z*math.sin(tilt)-cy,
                z*math.cos(tilt)-y*math.sin(tilt))

    for face in shape.Faces():
        if face.geomType() != "CYLINDER":
            continue
        for edge in face.Edges():
            a, b = local(edge.startPoint()), local(edge.endPoint())
            if abs(a[2]-b[2]) > 1e-8:
                continue
            result = dict(kind=edge.geomType(), ends=[a, b], length=edge.Length())
            if result["kind"] == "CIRCLE":
                result.update(center=local(edge.arcCenter()), radius=edge.radius())
            yield result


def check_rim(intervals, spec):
    k = spec["scale"]
    radius = 1.7*k
    beta = math.acos(1.+spec["gap"]/radius)
    angle = math.radians(-spec["angle"])
    assert beta > angle
    assert all(min(abs(p[2]), abs(p[2]-10.*k)) < 1e-8
               for edge in intervals for p in edge["ends"])
    for z in (0., 10.*k):
        spans = []
        for edge in intervals:
            a, b = edge["ends"]
            if abs(a[2]-z) > 1e-8:
                continue
            assert edge["kind"] == "CIRCLE"
            assert abs(edge["radius"]-radius) < 1e-8
            assert math.dist(edge["center"], [0., 0., z]) < 1e-8
            for p in (a, b):
                assert abs(p[2]-z) < 1e-8 and abs(math.hypot(*p[:2])-radius) < 1e-8
            lo, hi = sorted(math.atan2(p[1], p[0]) for p in (a, b))
            assert abs(edge["length"]-radius*(hi-lo)) < 1e-8
            spans.append((lo, hi))
        cursor = beta
        for lo, hi in sorted(spans):
            assert abs(lo-cursor)*radius < 1e-8
            cursor = hi
        assert spans and abs(cursor-(math.pi-angle))*radius < 1e-8


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("angle,shift,gap", [
    (-30.86, -.037174823455967634, -.09631997724488746),
    (-31.1, -.29792866514534866, -.09778602663741384),
    (-36., .25939136540104735, -.12991345891480896),
])
def test_short_step_rims(tmp_path, reverse, angle, shift, gap):
    cq = pytest.importorskip("cadquery")
    spec = dict(scale=.4, reverse=reverse, angle=angle, shift=shift, gap=gap)
    p = cut(**spec)
    t = p.initial_theta(dtype=torch.float64)
    path = tmp_path/"part.step"
    p.export_step(t, path)
    for retained in (False, True):
        if retained:
            path.write_bytes(p.capture(t, circle_segments=48).export_step_bytes())
        part = cq.importers.importStep(str(path)).val()
        assert part.isValid() and len(part.Solids()) == 1
        check_rim(list(rim_intervals(part, spec)), spec)


@pytest.mark.parametrize("spin", [-1e-7, 1e-7, -5.5e-7, 5.5e-7, -1e-5, 1e-5, -7e-4, 7e-4])
def test_full_bore_seam_near_grid(tmp_path, spin):
    """A short seam interval must preserve the cylinder in both STEP paths."""
    import solidgrad as sg

    cq = pytest.importorskip("cadquery")
    model = sg.Model()
    radius = model.param("r", 2.)
    tool = model.cylinder(radius, 8.).rotate(0., 0., math.degrees(spin))
    program = model.compile(model.cube(10., 10., 6.) - tool.translate(5., 5., -1.))
    cap = program.capture([2.], circle_segments=24)
    expected = 600. - 24. * math.pi
    assert cap.plate_moments()[0] == pytest.approx(expected, abs=1e-8)
    rate = cap.plate_moments_jacobian()[0][0]
    assert rate == pytest.approx(-24. * math.pi, abs=1e-8)
    h = 1e-5
    plus, minus = (program.capture([r], circle_segments=24).plate_moments()[0]
                   for r in (2. + h, 2. - h))
    assert (plus - minus) / (2. * h) == pytest.approx(rate, abs=1e-6)
    path = tmp_path / "bore.step"
    program.export_step([2.], path)
    for retained in (False, True):
        if retained:
            path.write_bytes(cap.export_step_bytes())
        body = cq.importers.importStep(str(path)).val()
        assert body.isValid() and len(body.Solids()) == 1
        assert len(body.Faces()) == 7
        assert sum(f.geomType() == "CYLINDER" for f in body.Faces()) == 1
        assert body.Volume() == pytest.approx(expected, rel=1e-8)
        assert math.dist(body.Center().toTuple(), (5., 5., 3.)) < 1e-8


def test_distant_slot_preserves_inertia_symmetry(tmp_path):
    """Decimal rounding on opposing caps can break mid-plane symmetry."""
    import solidgrad as sg

    cq = pytest.importorskip("cadquery")
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps

    model = sg.Model()
    r = model.param("radius", 1.)
    angle = math.radians(15.)
    shift = 10. - math.sin(angle) - 3. * math.cos(angle) - 2e-5
    slot = (model.sketch().move_to(-3., -r).line_to(3., -r)
            .arc_to(3., r, center=(3., 0.)).line_to(-3., r)
            .arc_to(-3., -r, center=(-3., 0.)))
    tool = slot.extrude(12.).rotate(0., 0., 15.).translate(100010. + shift, 7.5, -1.)
    stock = model.cube(20., 15., 10.).translate(100000., 0., 0.)
    program = model.compile(stock - tool)
    path = tmp_path / "distant.step"
    program.export_step([1.], path)
    assert program.capture([1.], circle_segments=48).export_step_bytes() == path.read_bytes()
    part = cq.importers.importStep(str(path)).val()
    assert part.isValid() and len(part.Solids()) == 1
    assert part.BoundingBox().xmin == pytest.approx(100000., abs=1e-7)
    local = part.translate((-100000., 0., 0.))
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(local.wrapped, props, 1e-14)
    inertia = props.MatrixOfInertia()
    assert abs(inertia.Value(1, 3)) <= 1e-8
    assert abs(inertia.Value(2, 3)) <= 1e-8


@pytest.mark.parametrize(
    "offset, angle, move_first",
    [(1e8, 31., True), (1e9, 31., True), (1e8, 73., True), (1e8, -73., False)],
)
def test_distant_tilted_cylinder_has_positive_volume(tmp_path, offset, angle, move_first):
    """A reader can accept an inverted shell at a periodic seam."""
    import solidgrad as sg

    cq = pytest.importorskip("cadquery")
    model = sg.Model()
    delta = (offset, -2 * offset, 3 * offset)
    cylinder = model.cylinder(model.param("r", 3.), 8.)
    if move_first:
        cylinder = cylinder.translate(*delta)
    cylinder = cylinder.rotate(angle, 0., 0.)
    if not move_first:
        cylinder = cylinder.translate(*delta)
    program = model.compile(cylinder)
    path = tmp_path / "tilted.step"
    program.export_step([3.], path)
    assert program.capture([3.], circle_segments=32).export_step_bytes() == path.read_bytes()
    part = cq.importers.importStep(str(path)).val()
    assert part.isValid() and len(part.Solids()) == 1
    assert part.Volume() == pytest.approx(72 * math.pi, rel=1e-6)
    undo = tuple(-v for v in delta)
    local = part if move_first else part.translate(undo)
    local = local.rotate((0., 0., 0.), (1., 0., 0.), -angle)
    if move_first:
        local = local.translate(undo)
    assert local.Volume() == pytest.approx(72 * math.pi, rel=1e-6)
    assert math.dist(local.Center().toTuple(), (0., 0., 4.)) < 1e-5


@pytest.mark.parametrize("offset, tilt", [(1e5, 0.), (0., 0.), (1e5, 31.)])
def test_translated_slot_caps_share_wall_radius(tmp_path, offset, tilt):
    """An independently fitted cap arc can miss the original wall at large offsets."""
    import solidgrad as sg

    cq = pytest.importorskip("cadquery")
    model = sg.Model()
    r = model.param("radius", .001)
    angle = math.radians(15.)
    shift = .010 - .001 * math.sin(angle) - .003 * math.cos(angle) - 5e-7
    slot = (model.sketch().move_to(-.003, -r).line_to(.003, -r)
            .arc_to(.003, r, center=(.003, 0.)).line_to(-.003, r)
            .arc_to(-.003, -r, center=(-.003, 0.)))
    tool = slot.extrude(.012).rotate(0., 0., 15.).translate(.010 + shift, .0075, -.001)
    stock = model.cube(.020, .015, .010)
    part = stock - tool
    if tilt:
        part = part.rotate(tilt, 0., 0.)
    program = model.compile(part.translate(offset, 0., 0.))
    path = tmp_path / "slot.step"
    program.export_step([.001], path)
    assert program.capture([.001], circle_segments=48).export_step_bytes() == path.read_bytes()
    part = cq.importers.importStep(str(path)).val()
    assert part.isValid() and len(part.Solids()) == 1
    rims = [e for e in part.Edges() if e.geomType() == "CIRCLE"]
    assert len(rims) == 6
    # Each cap includes a one-step arc between the tangent and the exit.
    # Its subtended angle follows from the x coordinate of the exit.
    width = .001 * (math.asin(math.sin(angle) + 5e-4) - angle)
    short = [e for e in rims if e.Length() < 1e-6]
    assert len(short) == 2
    assert [e.Length() for e in short] == pytest.approx([width, width], abs=3e-11)
    assert all(abs(edge.radius() - .001) < 1e-14 for edge in rims)

    # The part is a straight extrusion, so both products involving Z
    # vanish about its centroid. Undo the world translation physically.
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps

    local = part.translate((-offset, 0., 0.))
    if tilt:
        local = local.rotate((0., 0., 0.), (1., 0., 0.), -tilt)
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(local.wrapped, props, 1e-14)
    inertia = props.MatrixOfInertia()
    for axis in (1, 2):
        # Coordinates near 1e5 round to 1.5e-11, which is 1.5e-8 of the radius.
        assert abs(inertia.Value(axis, 3)) / .001**5 <= (1e-6 if offset else 1e-8)
