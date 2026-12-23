"""Selective roundovers preserve box wall tangency under rigid motion."""

import numpy as np
import pytest
import torch

import solidgrad as dc


@pytest.mark.parametrize("axis", range(3))
@pytest.mark.parametrize("count", [1, 4])
def test_selected_roundover_motion(axis, count):
    m = dc.Model()
    size = [12., 10., 8.]
    yaw = m.param("yaw", 0.)
    radius = m.param("radius", 1.25)
    stock = m.cube(*size).rotate(0., 0., yaw)
    direction = np.eye(3)[axis]
    query = dict(direction=direction.tolist()) if count == 4 else dict(near=(direction*size[axis]/2).tolist())
    p = m.compile(stock.fillet_edges(radius, **query))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _, _, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    stats = h.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    velocity = np.frombuffer(h.forward_velocities_bytes(0)).reshape(-1, 3)
    np.testing.assert_allclose(velocity, np.cross([0., 0., np.pi/180.], v.detach().numpy()), atol=1e-9, rtol=0)
    g, = torch.autograd.grad(p.plate_moments(t, circle_segments=48, pre_captured=h)[0], t)
    expected = -2*count*size[axis]*(1-np.pi/4)*1.25
    assert abs(g[0].item()) < 1e-8
    assert g[1].item() == pytest.approx(expected, rel=1e-8)


@pytest.mark.parametrize("parallel, bound", [(False, 8.), (True, 4.)])
@pytest.mark.parametrize("extra", [0., .001])
def test_selected_fillet_limit(tmp_path, parallel, bound, extra):
    m = dc.Model()
    r = m.param("r", bound+extra)
    box = m.cube(12., 10., 8.).rotate(23., 0., 0.).translate(4., -7., 1.)
    query = dict(direction=[1., 0., 0.]) if parallel else dict(near=[10., -7., 1.])
    p = m.compile(box.fillet_edges(r, **query))
    if extra == 0.:
        # Rounds of exactly the full width just fit.
        count = 4 if parallel else 1
        volume = p.plate_moments(p.initial_theta(), circle_segments=48)[0].item()
        assert volume == pytest.approx(960.-12.*count*(1.-np.pi/4.)*bound**2, rel=1e-12)
        return
    with pytest.raises(dc.CadBuildError):
        p.capture([bound+extra])
    with pytest.raises(dc.CadBuildError):
        p.export_step([bound+extra], tmp_path/"bad.step")


@pytest.mark.parametrize("count", [1, 4])
def test_drilling_preserves_selected_arcs(tmp_path, count):
    cq = pytest.importorskip("cadquery")
    m = dc.Model()
    r = m.param("r", 1.25)
    query = dict(near=(0., 0., 4.)) if count == 1 else dict(direction=(0., 0., 1.))
    part = m.cube(12., 10., 8.).fillet_edges(r, **query)
    tool = m.cylinder(1.5, 10., segments=48).translate(6.2, 5., -1.)
    p = m.compile(part.difference(tool))
    step = p.export_step([1.25], tmp_path/"cut.step")
    shape = cq.importers.importStep(str(step)).val()
    assert shape.isValid() and len(shape.Solids()) == 1
    assert sum(e.geomType() == "CIRCLE" for e in shape.Edges()) == 2*count+2
    expected = 960 - 8*(np.pi*1.5**2 + count*(1-np.pi/4)*1.25**2)
    assert abs(shape.Volume(1e-9)/expected-1) < 1e-8


@pytest.mark.parametrize("axis", range(3))
@pytest.mark.parametrize("count", [1, 4])
def test_selected_fillet_just_inside_limit(tmp_path, axis, count):
    cq = pytest.importorskip("cadquery")
    size = [12., 10., 8.]
    width = min(s for i, s in enumerate(size) if i != axis)
    radius = width/(2 if count == 4 else 1)-.001
    m = dc.Model()
    r = m.param("r", radius)
    direction = np.eye(3)[axis]
    query = dict(direction=direction.tolist()) if count == 4 else dict(near=(direction*size[axis]/2).tolist())
    p = m.compile(m.cube(*size).fillet_edges(r, **query))
    h = p.capture([radius], circle_segments=48)
    assert h.signature.vertices == 8+2*count
    assert h.signature.edges == 12+3*count
    step = p.export_step([radius], tmp_path/"inside.step")
    solid = cq.importers.importStep(str(step)).val()
    assert solid.isValid() and len(solid.Solids()) == 1
    expected = 960 - count*size[axis]*(1-np.pi/4)*radius**2
    assert abs(solid.Volume(1e-9)/expected-1) < 1e-8
