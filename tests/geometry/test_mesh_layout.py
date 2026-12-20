"""Distinguish an unchanged B-rep from a stable ordered mesh."""

import numpy as np
import pytest
import torch

import solidgrad as dc


def box():
    m = dc.Model()
    return m.compile(m.cube(m.param("width", 4.), 5., 6.))


def narrow_pair(reverse=False):
    # Two positive, nearly tied choices of diagonal between the rims.
    m = dc.Model()
    d = .939516803951933
    first = m.param("x", 6.-d)
    stock = m.bicubic_block(12., 10., 8., [2.]*4)
    bores = [(2.0496826943815183, first, 5.+d), (.6072318674522408, 6.+d, 5.-d)]
    for r, x, y in reversed(bores) if reverse else bores:
        stock = stock.difference(m.cylinder(r, 30.).translate(x, y, -5.))
    return m.compile(stock)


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
def test_fresh_diagonal_changes_without_a_topology_change(reverse):
    p = narrow_pair(reverse)
    t = p.initial_theta(dtype=torch.float64)
    a = p.capture(t)
    b = p.capture(t+1e-5, expected_signature=a.signature)
    assert a.signature == b.signature
    assert a.num_vertices == b.num_vertices and a.num_triangles == b.num_triangles
    assert a.triangles_u32_bytes() != b.triangles_u32_bytes()
    assert not a.same_mesh_layout(b)
    # Local frozen evaluation is still possible under the original indices.
    frozen = np.frombuffer(a.evaluate_frozen_f64_bytes((t+1e-5).tolist()), np.float64)
    np.testing.assert_allclose(frozen, np.frombuffer(b.vertices_f64_bytes(), np.float64), atol=1e-7, rtol=0.)


@pytest.mark.parametrize("ratio", [None, 2.5])
def test_guard_rejects_before_loss_and_restores_extra_parameters(ratio):
    p = narrow_pair()
    t = p.initial_theta(dtype=torch.float64)
    a = p.capture(t)
    velocity = np.frombuffer(a.forward_velocities_bytes(0), np.float64)
    k = int(velocity.argmax())
    assert velocity[k] > .9
    target = np.frombuffer(a.vertices_f64_bytes(), np.float64)[k] + .1
    extra = torch.tensor([1.], dtype=torch.float64, requires_grad=True)
    calls = []

    def loss(v, f, meta):
        calls.append(f.numpy().tobytes())
        return (v.flatten()[k]-target).square() + extra.square().sum()

    opt = dc.TrustRegionAdam(p, lr=1e-5, max_backtracks=1, max_loss_ratio=ratio,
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
