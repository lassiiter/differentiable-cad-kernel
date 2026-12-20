"""State and identity regressions for the opt-in material-plan optimizer."""

import pytest
import torch

import solidgrad as dc
from solidgrad import _solidgrad


if not hasattr(_solidgrad, "capture_joined"):
    pytest.skip("requires solidgrad-py/joined-bore-study", allow_module_level=True)


def setup():
    m = dc.Model()
    h = m.param("height", 8.)
    r = m.param("fillet", 1.25)
    solid = m.cube(12., 10., h).fillet_edges(r, near=(0., 0., 4.))
    for x in (5., 6.9):
        solid = solid.difference(m.cylinder(1., h+2., segments=48).translate(x, 5., -1.))
    p = m.compile(solid.rotate(0., 0., 0.).rotate(0., 0., 0.).translate(0., 0., 0.))
    t = p.initial_theta()
    return p, t, _solidgrad.capture_joined(p.rust_program, t.tolist())


def validate(result, p):
    for q, t in [(result.best_capture, result.best_theta), (result.final_capture, result.theta)]:
        q.validate_reuse(p.rust_program, t.tolist(), 24, 1, True)
        v, _, _ = p.forward(t, height_segments=1, pre_captured=q)
        assert v[:, 2].max().item() == pytest.approx(t[0].item(), abs=1e-10)


def record_adam(monkeypatch):
    snapshots = []
    original = torch.optim.Adam.step

    def wrapped(opt, *args, **kwargs):
        snapshots.append([(group["lr"], v.detach().clone(),
                           {k: value.clone() for k, value in opt.state.get(v, {}).items()})
                          for group in opt.param_groups for v in group["params"]])
        return original(opt, *args, **kwargs)

    monkeypatch.setattr(torch.optim.Adam, "step", wrapped)
    return snapshots


def test_shortened_step_and_moment_reset(monkeypatch):
    p, t, q = setup()
    states = record_adam(monkeypatch)
    calls = []

    def loss(v, f, meta):
        calls.append(meta.handle)
        return (v[:, 2].max()-8.18).square()

    opt = dc.TrustRegionAdam(p, height_segments=1, lr=.6, max_loss_ratio=1.)
    result = opt.optimize(t, loss, steps=2, initial_capture=q)
    step = result.history[0]
    assert step.trial_accepted and step.backtracks == step.loss_rejections == 1
    assert states[1][0][1][0].item() == pytest.approx(8.3)
    assert states[1][0][2] == {} and calls[2] is calls[3]
    assert calls[0] is q and calls[1] is not result.best_capture
    validate(result, p)


def test_exhausted_trials_preserve_parent_extras_and_moments(monkeypatch):
    p, t, q = setup()
    states = record_adam(monkeypatch)
    extra = torch.tensor([1.], dtype=t.dtype, requires_grad=True)
    calls = []

    def loss(v, f, meta):
        calls.append(meta.handle)
        if not torch.is_grad_enabled() and len(states) >= 2:
            return v.new_tensor(float("nan"))
        return (v[:, 2].max()-9.).square()+extra.square().sum()

    opt = dc.TrustRegionAdam(p, height_segments=1, lr=.1, max_backtracks=2, max_loss_ratio=None,
                             extra_param_groups=[dict(params=[extra], lr=.05)])
    result = opt.optimize(t, loss, steps=3, initial_capture=q)
    assert calls[1] is calls[2] is calls[5] is result.final_capture is result.best_capture
    assert result.history[0].trial_accepted
    for step in result.history[1:]:
        assert not step.trial_accepted and step.loss_rejections == step.backtracks == 2
    assert result.total_backtracks == 4
    assert opt.extra_param_groups[0]["lr"] == .05
    for (lr, x, before), (new_lr, y, after) in zip(states[1], states[2], strict=True):
        assert new_lr == lr/2 and torch.equal(x, y)
        assert set(before) == set(after) == {"step", "exp_avg", "exp_avg_sq"}
        assert all(torch.equal(value, after[k]) for k, value in before.items())
    assert torch.equal(extra, states[1][1][1]) and torch.equal(extra, result.best_extras[0])
    assert torch.equal(result.theta, states[1][0][1])
    validate(result, p)


def test_layout_rejection_precedes_indexed_loss():
    p, t, q = setup()
    calls = []

    def loss(v, f, meta):
        calls.append(meta.handle)
        # Radius of the vertical quarter round is its X intercept on Y=0.
        return (v[v[:, 1].abs() < 1e-9, 0].min()-1.6).square()

    opt = dc.TrustRegionAdam(p, height_segments=1, lr=.2, max_backtracks=1)
    result = opt.optimize(t, loss, steps=1, initial_capture=q)
    assert calls == [q] and result.history[0].layout_rejections == 1
    assert result.final_capture is q and torch.equal(result.theta, t)


def test_last_and_best_can_differ():
    p, t, q = setup()
    opt = dc.TrustRegionAdam(p, height_segments=1, lr=.5, max_loss_ratio=None)
    result = opt.optimize(t, lambda v, f, meta: (v[:, 2].max()-8.1).square(),
                          steps=1, initial_capture=q)
    assert result.best_capture is q and result.final_capture is not q
    assert result.best_loss == pytest.approx(.01)
    assert result.theta[0] > 8.4 and torch.equal(result.best_theta, t)
    validate(result, p)


def test_no_fallback_on_stale_capture_or_nonfinite_loss():
    p, t, q = setup()
    opt = dc.TrustRegionAdam(p, height_segments=1)
    with pytest.raises(dc.SolidGradError):
        opt.optimize(t+.001, lambda v, f, meta: v.sum(), initial_capture=q)
    with pytest.raises(FloatingPointError):
        opt.optimize(t, lambda v, f, meta: v.sum()*float("inf"), initial_capture=q)
