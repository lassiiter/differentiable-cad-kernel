"""A constant bevel on parallel box edges has one plane per selected edge."""

import numpy as np
import pytest
import torch

import solidgrad as dc


@pytest.mark.parametrize("count", [1, 4])
@pytest.mark.parametrize("axis", range(3))
def test_box_chamfer_plane_motion(tmp_path, count, axis):
    cq = pytest.importorskip("cadquery")
    m = dc.Model()
    size = [12., 10., 8.]
    dims = [m.param(f"d{i}", v) for i, v in enumerate(size)]
    r = m.param("setback", 1.25)
    a = m.param("angle", 23.)
    stock = m.cube(*dims).rotate(0., 0., a).translate(4., -7., 0.)
    angle = np.deg2rad(23.)
    c, s = np.cos(angle), np.sin(angle)
    direction = np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])[:, axis]
    center = [4., -7., 0.] + direction*size[axis]/2
    query = dict(near=center.tolist()) if count == 1 else dict(direction=direction.tolist())
    p = m.compile(stock.chamfer_edges(r, **query))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, _, _, _, meta = p.forward_with_normals(t, mesh_dtype=t.dtype, retain_handle=True)
    assert len(v) == 8+2*count
    stats = meta.handle.analytical_seeding_stats()
    assert stats["local_probe_steps"] == stats["full_fallback_params"] == 0
    x, y, z = v[f.long()].unbind(1)
    volume = (x*torch.cross(y, z, dim=1)).sum()/6
    g, = torch.autograd.grad(volume, t)
    expected = [80., 96., 120., -count*size[axis]*1.25, 0.]
    expected[axis] -= count*1.25**2/2
    np.testing.assert_allclose(g.numpy(), expected, rtol=0, atol=1e-7)
    step = p.export_step(t.detach(), tmp_path/"box.step")
    solid = cq.importers.importStep(str(step)).val()
    assert solid.isValid() and len(solid.Faces()) == 6+count
    assert all(face.geomType() == "PLANE" for face in solid.Faces())


@pytest.mark.parametrize("direction, limit", [(False, 8.), (True, 4.)])
def test_chamfer_stops_at_transverse_edge_collapse(tmp_path, direction, limit):
    cq = pytest.importorskip("cadquery")
    m = dc.Model()
    d = m.param("setback", limit)
    query = dict(direction=(1., 0., 0.)) if direction else dict(near=(6., 0., 0.))
    p = m.compile(m.cube(12., 10., 8.).chamfer_edges(d, **query))
    # At the limit the wall is just used up, and the solid is still sound.
    t = p.initial_theta(dtype=torch.float64)
    volume = p.plate_moments(t)[0]
    assert volume.item() == pytest.approx(576., rel=1e-12)
    assert torch.autograd.grad(volume, t)[0].item() == pytest.approx(-192. if direction else -96., rel=1e-9)
    assert cq.importers.importStep(str(p.export_step([limit], tmp_path/"full.step"))).val().isValid()
    for action in (lambda: p.capture([limit+.001]), lambda: p.export_step([limit+.001], tmp_path/"bad.step")):
        with pytest.raises(dc.CadBuildError):
            action()


@pytest.mark.parametrize("dims", [(10., 10., 10.), (12., 10., 8.)])
def test_parallel_chamfers_preserve_caps_under_small_edits(dims):
    m = dc.Model()
    lengths = [m.param(f"d{i}", d) for i, d in enumerate(dims)]
    d = m.param("setback", 1.25)
    angle = m.param("roll", 0.)
    box = m.cube(*lengths).rotate(angle, 0., 0.)
    p = m.compile(box.chamfer_edges(d, direction=(0., 0., 1.)))
    x = [*dims, 1.25, 0.]
    h = p.capture(x)
    for i in range(len(x)):
        for delta in (-5e-6, 5e-6):
            y = x.copy()
            y[i] += delta
            fresh = p.capture(y)
            assert h.same_mesh_layout(fresh)
            np.testing.assert_allclose(np.frombuffer(h.evaluate_frozen_f64_bytes(y)),
                                       np.frombuffer(fresh.vertices_f64_bytes()), rtol=0, atol=1e-7)
