"""Ordinary capture must honor through-cut seam constraints before Adam."""
import math

import pytest
import torch

import solidgrad as sg


def bore(angle, *, cancel=False, second=False):
    m = sg.Model()
    r = m.param("radius", 1.5)
    a = m.param("spin", angle)
    tool = m.cylinder(r, 8.).rotate(0., 0., a-a if cancel else a).translate(4., 5., -1.)
    part = m.cube(20., 10., 6.) - tool
    if second:
        part = part - m.cylinder(r, 8.).translate(16., 5., -1.)
        part = part.rotate(13., 20., 31.)
    return m.compile(part)


@pytest.mark.parametrize("angle", [0., 360., -360., 1e-6, -1e-6])
def test_bore_mesh_refusal_preserves_independent_rates(angle):
    p = bore(angle)
    t = p.initial_theta(dtype=torch.float64)
    cap = p.capture(t)
    radius, spin = cap.plate_moments_jacobian()
    assert radius[0] == pytest.approx(-2.*math.pi*1.5*6.)
    assert spin == pytest.approx([0.]*4, abs=1e-10)
    speed = torch.frombuffer(bytearray(cap.forward_velocities_bytes(0)), dtype=t.dtype)
    assert speed.view(-1, 3).norm(dim=1).max().item() == pytest.approx(1.)
    with pytest.raises(sg.DiffError, match="bore seam"):
        cap.forward_velocities_bytes(1)
    with pytest.raises(sg.DiffError, match="bore seam"):
        cap.backward_bytes(bytes(24 * cap.num_vertices))
    v, _, n, _, _, _ = p.forward_with_normals(t)
    with pytest.raises(sg.DiffError, match="bore seam"):
        torch.autograd.grad(n.sum() + v.sum()*0., t)


@pytest.mark.parametrize("angle", [0., 0.02])
def test_spin_requires_retained_history(angle):
    cap = bore(angle).capture([1.5, angle], retain_for_grad=False)
    with pytest.raises(sg.DiffError, match="bore seam"):
        cap.forward_velocities_bytes(1)
    with pytest.raises(sg.DiffError, match="bore seam"):
        cap.backward_bytes(bytes(24 * cap.num_vertices))


def test_first_cut_survives_another_cut_and_rigid_placement():
    p = bore(0., second=True)
    t = p.initial_theta(dtype=torch.float64)
    v, _, _ = p.forward(t)
    with pytest.raises(sg.DiffError, match="bore seam"):
        torch.autograd.grad(v.square().sum(), t)


def test_shared_expression_cancellation_does_not_move_the_seam():
    p = bore(0., cancel=True)
    t = p.initial_theta(dtype=torch.float64)
    v, _, _ = p.forward(t)
    g, = torch.autograd.grad(v.square().sum(), t)
    assert g[1] == 0. and g[0].abs() > 0.


def test_initial_seam_refusal_precedes_loss_and_adam(monkeypatch):
    p = bore(0.)
    t = p.initial_theta(dtype=torch.float64)
    extra = torch.ones(1, dtype=t.dtype, requires_grad=True)
    solver = sg.TrustRegionAdam(p, max_loss_ratio=None, extra_param_groups=[{"params": [extra]}])

    def unexpected(*args, **kwargs):
        pytest.fail("invalid bore motion reached loss or Adam")

    monkeypatch.setattr(torch.optim.Adam, "step", unexpected)
    with pytest.raises(sg.DiffError, match="bore seam"):
        solver.optimize(t, unexpected, steps=1)
    assert t.tolist() == [1.5, 0.] and extra.item() == 1. and extra.grad is None


@pytest.mark.parametrize("budget", [1, 2])
def test_welded_trial_rejected_before_acceptance_even_without_loss_guard(budget):
    p = bore(0.02)
    t = p.initial_theta(dtype=torch.float64)
    extra = torch.ones(1, dtype=t.dtype, requires_grad=True)
    cap = p.capture(t)
    speed = torch.frombuffer(bytearray(cap.forward_velocities_bytes(1)), dtype=t.dtype)
    assert speed.norm() > 0.
    solver = sg.TrustRegionAdam(
        p, lr=0.05, max_backtracks=budget, bounds=[(1.5, 1.5), (0., 1.)],
        max_loss_ratio=None, extra_param_groups=[{"params": [extra]}],
    )

    def loss(v, faces, meta):
        # Positive spin gradient. The full step clamps to zero at the weld.
        return (v.flatten() @ speed) + extra.square().sum() + 1.

    result = solver.optimize(t, loss, steps=1)
    assert result.total_backtracks == 1
    assert result.history[0].trial_accepted == (budget == 2)
    assert result.theta.tolist() == pytest.approx([1.5, 0.02 if budget == 1 else 0.01])
    assert extra.item() == pytest.approx(1. if budget == 1 else 0.975)
    assert t.tolist() == [1.5, 0.02]
