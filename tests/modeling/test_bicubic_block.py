"""Public bicubic graph construction, differentiation and edit safety."""

import numpy as np
import pytest
import torch

import solidgrad as dc


def test_flat_roof_keeps_its_spline_through_edits():
    m = dc.Model()
    d = m.param("lift", 0.)
    p = m.compile(m.bicubic_block(12., 10., 8., [d, 2*d, -d, d*d]))
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, meta = p.forward(t, mesh_dtype=t.dtype, retain_handle=True)
    assert meta.census["bspline"] == 1 and meta.census["plane"] == 5
    a, b, c = v[f.long()].unbind(1)
    volume = (a*torch.cross(b, c, dim=1)).sum()/6
    grad, = torch.autograd.grad(volume, t)
    assert volume.item() == pytest.approx(960.)
    assert grad.item() == pytest.approx(120*(1+2-1)/16, rel=.01)

    edit = [1.5]
    rebuilt, faces, _ = p.forward(t.new_tensor(edit), mesh_dtype=t.dtype,
                                  expected_signature=meta.signature)
    assert torch.equal(f, faces) and rebuilt[:, 2].max() > 8.
    # Same topology permits a new capture. Frozen correspondence is local.
    with pytest.raises(dc.DiffError, match="matching tolerance"):
        meta.handle.evaluate_frozen_f64_bytes(edit)
    small = [1e-5]
    nearby, _, _ = p.forward(t.new_tensor(small), mesh_dtype=t.dtype)
    replay = np.frombuffer(meta.handle.evaluate_frozen_f64_bytes(small), np.float64)
    np.testing.assert_allclose(replay.reshape(-1, 3), nearby.numpy(), atol=1e-10, rtol=0.)


def test_block_rejects_invalid_control_heights_during_replay_and_export(tmp_path):
    m = dc.Model()
    d = m.param("lift", 0.)
    p = m.compile(m.bicubic_block(5., 4., 3., [0., 0., d, 0.]))
    handle = p.capture([0.])
    for invalid in ([-3.], [-4.]):
        with pytest.raises(dc.CadBuildError, match="positive control height"):
            p.capture(invalid)
        with pytest.raises(dc.CadBuildError, match="positive control height"):
            p.export_step(invalid, tmp_path / "invalid.step")
        with pytest.raises(dc.SolidGradError, match="positive control height"):
            handle.evaluate_frozen_f64_bytes(invalid)
    assert not (tmp_path / "invalid.step").exists()


@pytest.mark.parametrize("axis", range(3))
def test_dimensions_must_be_positive(axis):
    m = dc.Model()
    dims = [2., 3., 4.]
    dims[axis] = m.param("invalid", 0.)
    p = m.compile(m.bicubic_block(*dims, offsets=[1.]*4))
    with pytest.raises(dc.CadBuildError, match="positive dimensions"):
        p.capture([0.])


def test_offset_count_and_ownership():
    m = dc.Model()
    with pytest.raises(ValueError, match="four interior offsets"):
        m.bicubic_block(2, 3, 4, [0., 0., 0.])
    foreign = dc.Model().param("lift", 1.)
    with pytest.raises(ValueError, match="different solidgrad.Model"):
        m.bicubic_block(2, 3, 4, [foreign, 0., 0., 0.])


@pytest.mark.parametrize("offset", [True, False])
def test_nonsmooth_block_parameter_has_no_silent_gradient(offset):
    m = dc.Model()
    k = abs(m.param("k", 0.))
    block = m.bicubic_block(12., 10., 8. if offset else 8.+k,
                            [k if offset else 0., 0., 0., 0.])
    p = m.compile(block)
    t = p.initial_theta(dtype=torch.float64, requires_grad=True)
    v, _, _ = p.forward(t, mesh_dtype=t.dtype)
    with pytest.raises(dc.DiffError, match="not differentiable"):
        torch.autograd.grad(v.sum(), t)


@pytest.mark.parametrize("segments", [24, 48])
def test_steep_roof_boundary_shares_samples_with_sides(segments):
    m = dc.Model()
    lift = m.param("lift", -12.)
    p = m.compile(m.bicubic_block(5., 11., 29., [lift, 19., 18., -11.]))
    t = p.initial_theta(dtype=torch.float64)
    v, f, n, attr, _, _ = p.forward_with_normals(t, circle_segments=segments, mesh_dtype=t.dtype)
    a, b, c = v[f.long()].unbind(1)
    normals = torch.cross(b-a, c-a, dim=1)
    assert ((normals[:, None]*n[attr.long()]).sum(-1) > 0).all()
    # Material UVs on the four roof edges are shared with the planar sides.
    edges = torch.cat([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).long()
    directed = edges[:, 0]*len(v)+edges[:, 1]
    reverse = edges[:, 1]*len(v)+edges[:, 0]
    assert torch.equal(directed.sort().values, reverse.sort().values)
    assert len(torch.unique(directed)) == len(directed)


def test_side_triangles_keep_correspondence_under_small_pose_changes():
    m = dc.Model()
    angle = m.param("angle", 32.)
    p = m.compile(m.bicubic_block(3., 2.5, 2., [.5, -.25, 1., -.75]).rotate(0., angle, 0.))
    t = p.initial_theta(dtype=torch.float64)
    v, f, n, a, ids, meta = p.forward_with_normals(t, mesh_dtype=t.dtype)
    for delta in [-1e-5, -5e-6, 5e-6, 1e-5]:
        u, g, normals, b, other, _ = p.forward_with_normals(
            t+delta, mesh_dtype=t.dtype, expected_signature=meta.signature)
        assert torch.equal(f, g) and torch.equal(a, b) and torch.equal(ids, other)
        assert (v-u).abs().max() < 1e-6
        assert (n-normals).abs().max() < 1e-6
