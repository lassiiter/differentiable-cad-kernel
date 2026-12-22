"""Adam must keep the accepted state when a roundover trial fails."""

import pytest
import torch

import solidgrad as sg


def box(radius):
    model = sg.Model()
    return model.compile(model.cube(10., 10., 10.).fillet(model.param("radius", radius)))


def test_nonfinite_auxiliary_gradient_never_reaches_adam(monkeypatch):
    p = box(1.5)
    t = p.initial_theta(dtype=torch.float64)
    extra = torch.zeros(1, dtype=t.dtype, requires_grad=True)
    solver = sg.TrustRegionAdam(p, max_loss_ratio=None, extra_param_groups=[{"params": [extra]}])

    def loss(v, faces, meta):
        # Finite loss at the initial point, singular derivative in the extra variable.
        return (v[0, 0] - 6.).square() + extra.sqrt().sum()

    def unexpected_step(*args, **kwargs):
        pytest.fail("invalid gradient reached Adam")

    monkeypatch.setattr(torch.optim.Adam, "step", unexpected_step)
    with pytest.raises(FloatingPointError, match="nonfinite gradient"):
        solver.optimize(t, loss, steps=1)
    assert t.item() == 1.5 and extra.item() == 0.
    assert extra.grad is None


@pytest.mark.parametrize("ratio", [None, 2.5])
def test_contact_restores_state_then_accepts_a_shorter_step(ratio):
    p = box(4.9999)
    t = p.initial_theta(dtype=torch.float64)
    base = p.capture(t)
    extra = torch.ones(1, dtype=t.dtype, requires_grad=True)
    calls = []
    x = torch.frombuffer(bytearray(base.vertices_f64_bytes()), dtype=t.dtype).reshape(-1, 3)[:, 0]
    rim = int((x - 4.9999).abs().argmin())

    def loss(v, faces, meta):
        calls.append(v[rim, 0].item())
        return (v[rim, 0] - 6.).square() + extra.square().sum()

    solver = sg.TrustRegionAdam(
        p, lr=0.001, max_backtracks=2, max_loss_ratio=ratio,
        require_same_mesh_layout=True, extra_param_groups=[{"params": [extra]}],
    )
    rejected = solver.optimize(t, loss, steps=1)
    assert not rejected.history[0].trial_accepted
    assert rejected.total_backtracks == 2
    assert torch.equal(t, rejected.theta) and torch.equal(t, rejected.best_theta)
    assert calls == pytest.approx([4.9999]) and extra.item() == 1.
    # Both rejected candidates are past contact. The shorter admissible
    # trial must still fit the same indexed loss and retain the parent.
    solver.lr = 0.00012
    result = solver.optimize(t, loss, steps=1)
    assert result.history[0].trial_accepted and result.total_backtracks == 1
    assert result.theta.item() == pytest.approx(4.99996, abs=1e-10)
    assert extra.item() == pytest.approx(0.99994, abs=1e-10)
    assert base.same_mesh_layout(p.capture(result.theta))
    assert t.item() == 4.9999
