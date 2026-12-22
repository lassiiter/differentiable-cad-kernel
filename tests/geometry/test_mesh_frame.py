"""Fixed local coordinates preserve the world capture and native adjoint."""
from dataclasses import FrozenInstanceError
import math

import pytest
import torch

import solidgrad as dc
from tests.geometry.test_trimmed_moments import program


def plate(gap=1e-5):
    # A corner of the arc lies nearest the wall, and the wall is at 1012, where
    # neighbouring float32 numbers are 6e-5 apart.
    p = program(gap=gap, reverse=False, tilt=0., angle=0.)
    t = p.initial_theta(dtype=torch.float64).detach()
    t[7] = 1000.
    return p, t.requires_grad_()


@pytest.mark.parametrize("normals", [True, False])
@pytest.mark.parametrize("retained", [True, False])
def test_local_outputs_keep_world_capture(normals, retained):
    p, t = plate()
    frame = dc.MeshFrame(origin=(1012., 5., 5.))
    h = p.capture(t, circle_segments=48) if retained else None
    fn = p.forward_with_normals if normals else p
    kw = dict(circle_segments=48, pre_captured=h, retain_handle=True)
    with pytest.raises(dc.CadBuildError, match="float32"):
        fn(t, mesh_dtype=torch.float32, **kw)
    v, f, *other, meta = fn(t, mesh_frame=frame, mesh_dtype=torch.float32, **kw)
    w, g, *original, world = fn(t, **kw)
    assert world.mesh_frame is None and meta.mesh_frame is frame
    assert meta.signature == world.signature and meta.volume == world.volume
    assert torch.equal(f, g)
    assert h is None or h is meta.handle
    assert meta.handle.vertices_f64_bytes() == w.detach().numpy().tobytes()
    assert meta.handle.export_step_bytes().startswith(b"ISO-10303")
    assert torch.equal(v, (w-w.new_tensor(frame.origin)).float())
    assert v[:, 0].topk(5).values[-1].item() == pytest.approx(-1e-5, abs=1e-12)
    torch.testing.assert_close(frame.points_to_world(v), w, rtol=0, atol=6.1e-5)
    if normals:
        n, attr, ids = other
        assert torch.equal(n, original[0].float())
        assert torch.equal(attr, original[1]) and torch.equal(ids, original[2])
    tip = v[:, 0].topk(5).indices[-1]
    rate, = torch.autograd.grad(v[tip, 0], t)
    torch.testing.assert_close(rate, t.new_tensor([1., 1., 0., 0., 0., 0., 0., 1.]), rtol=0, atol=1e-8)


@pytest.mark.parametrize("dtype", [torch.float32, torch.float64])
def test_rotation_and_cotangents(dtype):
    p, t = plate(5.e-4)
    a = math.radians(32.)
    c, s = math.cos(a), math.sin(a)
    axes = t.new_tensor([[0., 0., 1.], [c, s, 0.], [-s, c, 0.]])
    origin = t.new_tensor([10., 5., 2.])
    frame = dc.MeshFrame(origin, axes)
    kw = dict(circle_segments=48, retain_handle=True)
    v, f, n, *_ = p.forward_with_normals(t, mesh_frame=frame, mesh_dtype=dtype, **kw)
    w, g, d, *_ = p.forward_with_normals(t, **kw)
    assert torch.equal(v, ((w-origin) @ axes.T).to(dtype))
    assert torch.equal(n, (d @ axes.T).to(dtype))
    assert torch.equal(f, g)
    torch.testing.assert_close(frame.vectors_to_world(n), d, atol=1e-7, rtol=0)
    for x, y in ((v,w), (n,d)):
        weights = torch.arange(x.numel(), dtype=dtype).reshape_as(x).sin()
        got, = torch.autograd.grad((x*weights).sum(), t, retain_graph=True)
        want, = torch.autograd.grad((y*(weights.double() @ axes)).sum(), t, retain_graph=True)
        torch.testing.assert_close(got, want, rtol=1e-10, atol=1e-10)


def test_replay_checks_the_edit_in_the_selected_frame():
    p, t = plate(2.e-4)
    h = p.capture(t, circle_segments=48)
    u = t.detach().clone()
    u[1] += 1.9e-4
    world = dc.MeshFrame((0., 0., 0.))
    world.evaluate_frozen(h, t.detach(), mesh_dtype=torch.float32)
    with pytest.raises(dc.CadBuildError, match="float32"):
        world.evaluate_frozen(h, u, mesh_dtype=torch.float32)
    frame = dc.MeshFrame((1012., 5., 5.))
    v, n = frame.evaluate_frozen(h, u, mesh_dtype=torch.float32)
    q, _, m, *_ = p.forward_with_normals(u, circle_segments=48, mesh_frame=frame)
    torch.testing.assert_close(v, q.float(), atol=1e-7, rtol=0)
    torch.testing.assert_close(n, m.float(), atol=1e-7, rtol=0)
    u[1] += 2.e-5
    with pytest.raises(dc.TopologyChangedError):
        frame.evaluate_frozen(h, u)


def test_reuse_is_validated_and_a_bad_frame_cannot_hide_collapsed_geometry():
    p, t = plate()
    h = p.capture(t, circle_segments=48)
    with pytest.raises(dc.SolidGradError):
        p(t+0.01, mesh_frame=dc.MeshFrame((1012.,5.,5.)), circle_segments=48, pre_captured=h)
    with pytest.raises(dc.CadBuildError, match="triangle"):
        p(t, mesh_frame=dc.MeshFrame((1.e30, 0., 0.)))
    with pytest.raises(TypeError):
        p(t, mesh_frame=(12., 5., 5.))
    with pytest.raises(TypeError):
        p(t, mesh_frame=dc.MeshFrame((1012., 5., 5.)), mesh_dtype=torch.float16)


def test_frame_is_fixed():
    origin = torch.ones(3, dtype=torch.float64)
    axes = torch.eye(3, dtype=torch.float64)
    frame = dc.MeshFrame(origin, axes)
    origin.zero_()
    axes.zero_()
    assert frame.origin == (1., 1., 1.)
    assert frame.axes[0] == (1., 0., 0.)
    with pytest.raises(FrozenInstanceError):
        frame.origin = (0., 0., 0.)


@pytest.mark.parametrize("origin,axes", [
    ([0., 1.], torch.eye(3, dtype=torch.float64)),
    ([0., math.inf, 0.], torch.eye(3, dtype=torch.float64)),
    ([0., 0., 0.], [[1.,0.,0.], [0.,1.,0.]]),
    ([0., 0., 0.], [[1.,0.,0.], [1.,0.,0.], [0.,0.,1.]]),
    ([0., 0., 0.], [[1.,0.,0.], [0.,1.,0.], [0.,0.,-1.]]),
    ([0., 0., 0.], [[1.,0.,0.], [0.,1.,0.], [0.,math.nan,1.]]),
    ([0., 0., 0.], torch.eye(3, dtype=torch.float32)),
    (torch.ones(3, dtype=torch.float64, requires_grad=True), torch.eye(3, dtype=torch.float64)),
])
def test_invalid_frame(origin, axes):
    with pytest.raises((TypeError, ValueError)):
        dc.MeshFrame(origin, axes)


def test_invalid_native_frame_buffers():
    from solidgrad import _solidgrad

    axes = dc.MeshFrame((0.,0.,0.)).axes
    for bad in ((b"x", b"x", b""), (bytes(24), b"", b""), (bytes(24), bytes(24), b"i"),
                (bytes(24), bytes(24), bytes(8)+bytes([1,0,0,0]))):
        with pytest.raises(dc.CadBuildError):
            _solidgrad._check_mesh_frame(*bad, axes)


def test_backward_uses_original_frame_even_when_metadata_is_reused():
    p, t = plate()
    frame = dc.MeshFrame((5.,12.,5.), ((0.,1.,0.), (0.,0.,1.), (1.,0.,0.)))
    v, _, meta = p(t, mesh_frame=frame)
    meta.mesh_frame = None
    grad, = torch.autograd.grad(v[:, 2].sum(), t)
    assert float(grad[7]) == pytest.approx(len(v))
