"""Trust-region optimization loop with topology-change handling over PyTorch Adam."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Optional, Sequence

import torch

from . import _vcad_torch
from .autograd import CaptureMeta
from .cad import CompiledProgram


@dataclass
class StepRecord:
    step: int
    loss: float
    theta: list[float]
    grad_norm: float
    topology_changed: bool = False
    backtracks: int = 0
    forward_ms: float = 0.0
    backward_ms: float = 0.0


@dataclass
class OptimizeResult:
    theta: torch.Tensor
    best_theta: torch.Tensor
    best_loss: float
    history: list[StepRecord] = field(default_factory=list)
    topology_transitions: int = 0
    total_backtracks: int = 0


def clamp_bounds(
    theta: torch.Tensor,
    bounds: Optional[Sequence[Optional[tuple[float, float]]]],
) -> None:
    if not bounds:
        return
    with torch.no_grad():
        for i, b in enumerate(bounds):
            if b is not None:
                lo, hi = b
                theta[i].clamp_(min=lo, max=hi)


class TrustRegionAdam:
    """Adam optimizer with topology-change / invalid-CAD backtracking and recapture.

    At each step:
    1. Evaluates `loss_fn(theta, expected_signature)` and calls `loss.backward()`.
    2. Takes an Adam step + box-bound projection.
    3. Probes whether the new `theta` builds a valid B-rep (and matches the active
       topology signature if `allow_topology_change=False`).
    4. On `TopologyChangedError` / `CadBuildError`, bisects back toward `theta_prev`
       up to `max_backtracks` times, or cleanly recaptures the new topology when
       `allow_topology_change=True`.
    """

    def __init__(
        self,
        program: CompiledProgram,
        lr: float = 0.1,
        *,
        betas: tuple[float, float] = (0.9, 0.999),
        bounds: Optional[Sequence[Optional[tuple[float, float]]]] = None,
        allow_topology_change: bool = True,
        max_backtracks: int = 8,
        circle_segments: int = 24,
        height_segments: int = 2,
        probe_h: float = 1e-6,
        grad_clip: Optional[float] = None,
    ) -> None:
        self.program = program
        self.lr = lr
        self.betas = betas
        self.bounds = bounds if bounds is not None else program.bounds
        self.allow_topology_change = allow_topology_change
        self.max_backtracks = max_backtracks
        self.circle_segments = circle_segments
        self.height_segments = height_segments
        self.probe_h = probe_h
        self.grad_clip = grad_clip

    def optimize(
        self,
        theta0: torch.Tensor,
        loss_fn: Callable[[torch.Tensor, torch.Tensor, CaptureMeta], torch.Tensor],
        *,
        steps: int = 80,
        tol: float = 1e-7,
    ) -> OptimizeResult:
        theta = theta0.detach().clone().requires_grad_(True)
        clamp_bounds(theta, self.bounds)
        opt = torch.optim.Adam([theta], lr=self.lr, betas=self.betas)

        active_sig = None
        best_loss = float("inf")
        best_theta = theta.detach().clone()
        history: list[StepRecord] = []
        topo_transitions = 0
        total_backtracks = 0

        for step in range(steps):
            opt.zero_grad(set_to_none=True)

            # Evaluate forward + loss + backward. If a probe ±h crosses a topology
            # boundary right on the current iterate, nudge slightly inward or retry
            # with halved probe_h before surfacing the error.
            meta: Optional[CaptureMeta] = None
            loss_val: Optional[float] = None
            probe_h = self.probe_h
            for attempt in range(4):
                try:
                    opt.zero_grad(set_to_none=True)
                    expected = None if self.allow_topology_change else active_sig
                    verts, faces, meta = self.program.forward(
                        theta,
                        circle_segments=self.circle_segments,
                        height_segments=self.height_segments,
                        probe_h=probe_h,
                        expected_signature=expected,
                    )
                    loss = loss_fn(verts, faces, meta)
                    loss.backward()
                    loss_val = float(loss.detach().cpu().item())
                    break
                except (_vcad_torch.TopologyChangedError, _vcad_torch.CadBuildError):
                    if attempt == 3:
                        raise
                    probe_h *= 0.25

            assert meta is not None and loss_val is not None
            topo_changed = active_sig is not None and meta.signature != active_sig
            if topo_changed:
                topo_transitions += 1
            active_sig = meta.signature

            grad = theta.grad
            grad_norm = float(grad.norm().item()) if grad is not None else 0.0
            if self.grad_clip is not None and grad is not None:
                torch.nn.utils.clip_grad_norm_([theta], self.grad_clip)

            if loss_val < best_loss:
                best_loss = loss_val
                best_theta = theta.detach().clone()

            # Take trial step and validate geometry / topology under trust-region backtracking.
            prev_theta = theta.detach().clone()
            opt.step()
            clamp_bounds(theta, self.bounds)

            backtracks = 0
            for _ in range(self.max_backtracks):
                try:
                    expected = None if self.allow_topology_change else active_sig
                    self.program.capture(
                        theta,
                        circle_segments=self.circle_segments,
                        height_segments=self.height_segments,
                        expected_signature=expected,
                    )
                    break
                except (_vcad_torch.TopologyChangedError, _vcad_torch.CadBuildError):
                    backtracks += 1
                    total_backtracks += 1
                    with torch.no_grad():
                        theta.copy_(0.5 * (prev_theta + theta))
                    clamp_bounds(theta, self.bounds)
            else:
                # Could not validate any bisected step — stay at prev_theta and decay LR.
                with torch.no_grad():
                    theta.copy_(prev_theta)
                for pg in opt.param_groups:
                    pg["lr"] *= 0.5

            history.append(
                StepRecord(
                    step=step,
                    loss=loss_val,
                    theta=prev_theta.cpu().tolist(),
                    grad_norm=grad_norm,
                    topology_changed=topo_changed,
                    backtracks=backtracks,
                    forward_ms=meta.build_ms + meta.capture_ms,
                    backward_ms=meta.backward_timing_ms.get("total_ms", 0.0),
                )
            )
            if loss_val < tol:
                break

        return OptimizeResult(
            theta=theta.detach().clone(),
            best_theta=best_theta,
            best_loss=best_loss,
            history=history,
            topology_transitions=topo_transitions,
            total_backtracks=total_backtracks,
        )
