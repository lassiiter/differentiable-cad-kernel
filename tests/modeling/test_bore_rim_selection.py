"""Bounded selection, bore finish geometry and gradients on drilled plates."""

import math

import cadquery as cq
import pytest
import torch

import solidgrad as dc


def plate(rounded, method, near, second=False):
    m = dc.Model()
    r = m.param("radius", 2.)
    size = m.param("finish", .25)
    stock = m.cube(20., 15., 10.)
    if rounded:
        stock = stock.fillet_edges(1.5, direction=(0., 0., 1.))
    drilled = stock - m.cylinder(r, 12.).translate(8., 7., -1.)
    if second:
        drilled = drilled - m.cylinder(2., 12.).translate(12.5, 7., -1.)
    return m.compile(getattr(drilled, method)(size, near=near))


@pytest.mark.parametrize("rounded", [False, True])
@pytest.mark.parametrize("method", ["chamfer_edges", "fillet_edges"])
@pytest.mark.parametrize("near", [(10., 7., 10.), (6.25, 6., -.1)])
def test_finish_drilled_rim(tmp_path, rounded, method, near):
    part = plate(rounded, method, near)
    r, c = 2., .25
    t = part.initial_theta(dtype=torch.float64)
    v, f, _, _, _, meta = part.forward_with_normals(
        t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    stats = meta.handle.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    volume = part.plate_moments(t, circle_segments=48, pre_captured=meta.handle)[0]
    rates, = torch.autograd.grad(volume, t)
    chamfer = method == "chamfer_edges"
    alpha, beta = (1., 1./3.) if chamfer else (2.-math.pi/2., 5./3.-math.pi/2.)
    loss = math.pi*(alpha*r*c*c + beta*c**3)
    base = 3000. - math.pi*r*r*10. - (4.-math.pi)*1.5**2*10.*rounded
    assert rates.tolist() == pytest.approx(
        [-math.pi*(20*r+alpha*c*c), -math.pi*(2*alpha*r*c+3*beta*c*c)], rel=1e-8)
    path = tmp_path/"finish.step"
    for retained in (False, True):
        if retained:
            path.write_bytes(meta.handle.export_step_bytes())
        else:
            part.export_step(t, path)
        solid = cq.importers.importStep(str(path)).val()
        assert solid.isValid() and len(solid.Solids()) == 1
        assert solid.Volume(1e-10) == pytest.approx(base-loss, rel=1e-6)
        # A reader may cut the ring in two.
        bands = [face for face in solid.Faces()
                 if face.geomType() == ("CONE" if chamfer else "TORUS")]
        height = 10.-c if near[2] > 5. else c
        lower = {round(e.Center().x, 6): e for band in bands for e in band.Edges()
                 if e.geomType() == "CIRCLE" and abs(e.radius()-r) < 1e-8
                 and abs(e.BoundingBox().zmin-height) < 1e-6 and abs(e.BoundingBox().zmax-height) < 1e-6}
        assert sum(e.Length() for e in lower.values()) == pytest.approx(math.tau*r, abs=1e-7)


@pytest.mark.parametrize("rounded", [False, True])
@pytest.mark.parametrize("method", ["chamfer_edges", "fillet_edges"])
@pytest.mark.parametrize("near,size,second", [
    ((8., 2.5, 10.), .25, False),   # tied with outside
    ((10., 7., 5.), .25, False),    # tied between caps
    ((10., 7., 10.), 10., False),   # reaches other cap
])
def test_unsupported_bore_rim_or_tie_refuses_capture_and_step(
        tmp_path, rounded, method, near, size, second):
    part = plate(rounded, method, near, second)
    path = tmp_path/"wrong.step"
    with pytest.raises(dc.CadBuildError):
        part.capture([2., size])
    with pytest.raises(dc.CadBuildError):
        part.export_step([2., size], path)
    assert not path.exists()


@pytest.mark.parametrize("rounded", [False, True])
@pytest.mark.parametrize("method", ["chamfer_edges", "fillet_edges"])
def test_rim_can_reach_other_edges(rounded, method):
    def volume(part):
        return part.plate_moments(part.initial_theta())[0].item()

    # The finish just reaches a side of the stock.
    r, c = 2., 5.
    alpha, beta = (1., 1./3.) if method == "chamfer_edges" else (2.-math.pi/2., 5./3.-math.pi/2.)
    base = 3000. - math.pi*r*r*10. - (4.-math.pi)*1.5**2*10.*rounded
    m = dc.Model()
    stock = m.cube(20., 15., 10.)
    if rounded:
        stock = stock.fillet_edges(1.5, direction=(0., 0., 1.))
    first = stock - m.cylinder(r, 12.).translate(8., 7., -1.)
    second = m.cylinder(r, 12.).translate(12.5, 7., -1.)
    near = (6., 7., 10.)
    reach = m.compile(getattr(first, method)(c, near=near))
    assert volume(reach) == pytest.approx(
        base - math.pi*(alpha*r*c*c + beta*c**3), rel=1e-10)
    # It runs into the second opening, as if that had been drilled last.
    last = m.compile(getattr(first, method)(.5, near=near) - second)
    both = m.compile(getattr(first - second, method)(.5, near=near))
    assert volume(both) == pytest.approx(volume(last), rel=1e-12)


@pytest.mark.parametrize("method", ["chamfer_edges", "fillet_edges"])
def test_moving_stock_can_change_the_selected_cap(method):
    m = dc.Model()
    height = m.param("height", 4.)
    plate = m.cube(20., 15., height) - m.cylinder(2., 12.).translate(8., 7., -1.)
    part = m.compile(getattr(plate, method)(.25, near=(10., 7., 2.5)))
    upper = part.capture([4.])
    lower = part.capture([6.])
    assert lower.signature != upper.signature
    with pytest.raises(dc.SolidGradError):
        upper.evaluate_frozen_f64_bytes([6.])


@pytest.mark.parametrize("segments", [128, 256])
def test_dense_fillet_has_matching_rails(segments):
    part = plate(True, "fillet_edges", (10., 7., 10.))
    t = part.initial_theta(dtype=torch.float64)
    _, f, _, _, _, _ = part.forward_with_normals(
        t, circle_segments=segments, mesh_dtype=t.dtype, retain_handle=True)
    edges = torch.cat((f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]))
    assert torch.equal(torch.sort(edges[:, 0]*len(edges) + edges[:, 1]).values,
                       torch.sort(edges[:, 1]*len(edges) + edges[:, 0]).values)
