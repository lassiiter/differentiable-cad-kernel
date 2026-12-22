"""Distinguish an unchanged B-rep from a stable ordered mesh."""

import numpy as np
import pytest
import torch

import solidgrad as dc


def box():
    m = dc.Model()
    return m.compile(m.cube(m.param("width", 4.), 5., 6.))


def thin_web(reverse=False):
    # A cross hole that leaves a web of 1e-4, where the best way to divide the
    # bar into triangles is nearly tied.
    m = dc.Model()
    r = m.param("r", 1.5)
    drill = m.cylinder(r, 14.).rotate(0., -90. if reverse else 90., 0.)
    return m.compile(m.cylinder(5., 16.)-drill.translate(7. if reverse else -7., 3.4999, 8.))


def test_layout_check_does_not_allow_stale_reuse():
    p = box()
    base = p.capture([4.])
    other = p.capture([4.1], retain_for_grad=False)
    assert base.vertices_f64_bytes() != other.vertices_f64_bytes()
    assert base.same_mesh_layout(other) and other.same_mesh_layout(base)
    assert not base.same_mesh_layout(box().capture([4.]))
    for settings in (dict(circle_segments=48), dict(height_segments=4)):
        assert not base.same_mesh_layout(p.capture([4.], **settings))
    with pytest.raises(dc.SolidGradError, match="theta differs"):
        p.forward(torch.tensor([4.1], dtype=torch.float64), pre_captured=base)


@pytest.mark.parametrize("reverse", [False, True])
def test_triangles_can_change_without_a_topology_change(reverse):
    p = thin_web(reverse)
    t = p.initial_theta(dtype=torch.float64)
    a = p.capture(t, circle_segments=48)
    b = p.capture(t+5e-6, circle_segments=48, expected_signature=a.signature)
    assert a.signature == b.signature
    assert a.triangles_u32_bytes() != b.triangles_u32_bytes()
    assert not a.same_mesh_layout(b)
    # The original triangles can still follow the part. Points at the web move
    # fast and on a sharp curve, so compare steps to both sides.
    step = 1e-6
    ends = [np.frombuffer(a.evaluate_frozen_f64_bytes((t+h).tolist()), np.float64) for h in (step, -step)]
    speed = np.frombuffer(a.forward_velocities_bytes(0), np.float64)
    assert abs(speed).max() > 100.
    np.testing.assert_allclose((ends[0]-ends[1])/2, step*speed, atol=1e-8, rtol=0.)


@pytest.mark.parametrize("ratio", [None, 2.5])
def test_guard_rejects_before_loss_and_restores_extra_parameters(ratio):
    p = thin_web()
    t = p.initial_theta(dtype=torch.float64)
    a = p.capture(t, circle_segments=48)
    velocity = np.frombuffer(a.forward_velocities_bytes(0), np.float64)
    k = int(velocity.argmax())
    assert velocity[k] > .9
    target = np.frombuffer(a.vertices_f64_bytes(), np.float64)[k] + .1
    extra = torch.tensor([1.], dtype=torch.float64, requires_grad=True)
    calls = []

    def loss(v, f, meta):
        calls.append(f.numpy().tobytes())
        return (v.flatten()[k]-target).square() + extra.square().sum()

    opt = dc.TrustRegionAdam(p, circle_segments=48, lr=1e-5, max_backtracks=1, max_loss_ratio=ratio,
                             require_same_mesh_layout=True, extra_param_groups=[{"params": [extra]}])
    result = opt.optimize(t, loss, steps=1)
    assert result.total_backtracks == result.history[0].layout_rejections == 1
    assert calls == [a.triangles_u32_bytes()]
    assert torch.equal(t, result.theta) and torch.equal(t, result.best_theta)
    assert extra.item() == 1.


def test_guard_allows_stable_steps_and_cached_backward():
    p = box()
    t = p.initial_theta(dtype=torch.float64)
    opt = dc.TrustRegionAdam(p, lr=.1, require_same_mesh_layout=True)
    result = opt.optimize(t, lambda v, f, meta: (v[:, 0].max()-5.).square(), steps=3)
    assert result.total_backtracks == 0 and result.theta[0] > 4.2
    assert len(result.history) == 3
    assert all(s.grad_norm > 0 and s.layout_rejections == 0 for s in result.history)
