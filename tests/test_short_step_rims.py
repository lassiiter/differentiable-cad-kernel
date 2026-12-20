"""Transverse cuts retain circular edges down to a single chord."""
import math

import pytest
import torch

from test_rim_clearance import cut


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
