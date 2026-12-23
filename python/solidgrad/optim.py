"""Trust-region optimization loop with topology-change handling over PyTorch Adam."""

from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field
from typing import Any, Callable, Optional, Sequence

import torch

from . import _solidgrad
from .autograd import CaptureMeta
from .cad import CompiledProgram

_RECOVERABLE_CAD_ERRORS = (
    _solidgrad.TopologyChangedError,
    _solidgrad.CadBuildError,
    _solidgrad.DiffError,
)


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
    layout_rejections: int = 0
    loss_rejections: int = 0
    trial_accepted: Optional[bool] = None


@dataclass
class OptimizeResult:
    theta: torch.Tensor
    best_theta: torch.Tensor
    best_loss: float
    history: list[StepRecord] = field(default_factory=list)
    topology_transitions: int = 0
    total_backtracks: int = 0
    final_capture: Any = field(default=None, repr=False)
    best_capture: Any = field(default=None, repr=False)
    best_extras: tuple[torch.Tensor, ...] = field(default=(), repr=False)


def clamp_bounds(
    theta: torch.Tensor,
    bounds: Optional[Sequence[Optional[tuple[float, float]]]],
) -> None:
    """Vectorized in-place box-bound projection on `theta`."""
    if not bounds:
        return
    lo = [float("-inf") if b is None else float(b[0]) for b in bounds]
    hi = [float("inf") if b is None else float(b[1]) for b in bounds]
    with torch.no_grad():
        lo_t = torch.tensor(lo, device=theta.device, dtype=theta.dtype)
        hi_t = torch.tensor(hi, device=theta.device, dtype=theta.dtype)
        theta.clamp_(min=lo_t, max=hi_t)


def _snapshot_adam_state(opt: torch.optim.Optimizer) -> dict[int, dict[str, Any]]:
    snap: dict[int, dict[str, Any]] = {}
    for p, st in opt.state.items():
        snap[id(p)] = {
            k: (v.clone() if isinstance(v, torch.Tensor) else copy.deepcopy(v))
            for k, v in st.items()
        }
    return snap


def _restore_adam_state(opt: torch.optim.Optimizer, snap: dict[int, dict[str, Any]]) -> None:
    for group in opt.param_groups:
        for p in group["params"]:
            pid = id(p)
            if pid in snap:
                opt.state[p] = {
                    k: (v.clone() if isinstance(v, torch.Tensor) else copy.deepcopy(v))
                    for k, v in snap[pid].items()
                }
            else:
                opt.state.pop(p, None)


def _dampen_adam_momentum(opt: torch.optim.Optimizer, factor: float = 0.5) -> None:
    """Dampen first-moment momentum across a topology transition without wiping
    second-moment adaptive scale (`exp_avg_sq`)."""
    for st in opt.state.values():
        if "exp_avg" in st and isinstance(st["exp_avg"], torch.Tensor):
            st["exp_avg"].mul_(factor)


class _MeshLayoutChanged(Exception):
    """Reject a trial before a loss can use stale mesh indices."""


class _TrialLossRejected(Exception):
    """The evaluated trial has a nonfinite or excessive loss."""


class TrustRegionAdam:
    """State-safe Adam optimizer with B-rep validity/topology backtracking and handle reuse.

    Set `require_same_mesh_layout=True` for losses tied to vertex, triangle
    or split-normal indices. Each proposed step must preserve the current
    capture's layout, including its B-rep signature, even when
    `allow_topology_change` is true. This check also runs with
    `max_loss_ratio=None`. Equal connectivity cannot guarantee that a
    moving vertex samples the same material point.

    Fixes over naive Adam loops:
    1. Reuses the validated trial `CaptureHandle` on step `t+1` (1x forward cost, not 2x).
    2. Snapshots and restores Adam moment buffers (`exp_avg`, `exp_avg_sq`, `step`) on
       rejected/backtracked steps, and resets moments when crossing a topology boundary.
    3. Optionally gates trial steps on loss blowup (`max_loss_ratio`, default `2.5`) so
       overshooting steps bisect instead of diverging.
    4. Supports optional `extra_param_groups` (e.g. pose/joint/material tensors with
       independent LRs) and `mesh_dtype` (e.g. `float64` `theta` + `float32` `nvdiffrast` mesh).
    5. Starts from shapes whose faces line up. The mesh has no gradient there, so it first
       steps to the side with the lower loss, by a tenth of `lr` in one dimension. With
       `leave_corners=False` it raises `DiffError` instead, and always with `initial_capture`.
    """

    def __init__(
        self,
        program: CompiledProgram,
        lr: float = 0.1,
        *,
        betas: tuple[float, float] = (0.9, 0.999),
        bounds: Optional[Sequence[Optional[tuple[float, float]]]] = None,
        allow_topology_change: bool = True,
        require_same_mesh_layout: bool = False,
        max_backtracks: int = 8,
        circle_segments: int = 24,
        height_segments: int = 2,
        probe_h: float = 1e-6,
        grad_clip: Optional[float] = None,
        mesh_dtype: Optional[torch.dtype] = None,
        max_loss_ratio: Optional[float] = 2.5,
        extra_param_groups: Optional[Sequence[dict[str, Any]]] = None,
        leave_corners: bool = True,
    ) -> None:
        self.program = program
        self.lr = lr
        self.betas = betas
        self.bounds = bounds if bounds is not None else program.bounds
        self.allow_topology_change = allow_topology_change
        self.require_same_mesh_layout = require_same_mesh_layout
        self.max_backtracks = max_backtracks
        self.circle_segments = circle_segments
        self.height_segments = height_segments
        self.probe_h = probe_h
        self.grad_clip = grad_clip
        self.mesh_dtype = mesh_dtype
        self.max_loss_ratio = max_loss_ratio
        self.extra_param_groups = list(extra_param_groups) if extra_param_groups else []
        self.leave_corners = leave_corners

    def _leave_corner(self, theta: torch.Tensor, loss_fn: Any) -> None:
        """Move `theta` off a shape whose mesh has no gradient, in place."""
        def look(t: torch.Tensor) -> Any:
            return self.program.capture(
                t, circle_segments=self.circle_segments, height_segments=self.height_segments,
            )

        start = theta.detach().clone()
        corners = look(start).corners()
        if not corners:
            return
        ways = []
        for k in corners:
            for sign in (1., -1.):
                way = torch.zeros_like(start)
                way[k] = sign
                ways.append(way)
        # One dimension alone may leave others lined up.
        dice = torch.Generator().manual_seed(0)
        for _ in range(4):
            way = torch.zeros_like(start)
            way[corners] = (2. * torch.rand(len(corners), generator=dice) - 1.).to(start)
            ways += [way, -way]
        best = None
        for i, way in enumerate(ways):
            if i == 2 * len(corners) and best is not None:
                break
            there = start + 0.1 * self.lr * way
            clamp_bounds(there, self.bounds)
            try:
                cap = look(there)
                cap.check_mesh_motion()
                with torch.no_grad():
                    loss = float(loss_fn(*self.program.forward(
                        there, circle_segments=self.circle_segments,
                        height_segments=self.height_segments, mesh_dtype=self.mesh_dtype,
                        pre_captured=cap, retain_handle=True,
                    )))
            except _RECOVERABLE_CAD_ERRORS:
                continue
            if math.isfinite(loss) and (best is None or loss < best[0]):
                best = (loss, there)
        if best is not None:
            with torch.no_grad():
                theta.copy_(best[1])

    def optimize(
        self,
        theta0: torch.Tensor,
        loss_fn: Callable[[torch.Tensor, torch.Tensor, CaptureMeta], torch.Tensor],
        *,
        steps: int = 80,
        tol: float = 1e-7,
        initial_capture: Any = None,
    ) -> OptimizeResult:
        """Fit a program, optionally using one immutable material plan.

        With a capture at the exact parameters and settings, each trial keeps
        the triangles of the current accepted mesh. This mode
        fixes topology and layout, evaluates every valid candidate even when
        the loss-ratio limit is disabled, and returns both retained captures
        and a snapshot of the auxiliary tensors at the best loss.
        """
        persistent = initial_capture is not None
        if persistent:
            if not callable(getattr(initial_capture, "trial", None)):
                raise TypeError("initial_capture must support immutable trials")
            if steps < 1:
                raise ValueError("initial_capture requires at least one evaluation")
        check_layout = persistent or self.require_same_mesh_layout
        theta = theta0.detach().clone().requires_grad_(True)
        clamp_bounds(theta, self.bounds)
        if self.leave_corners and not persistent:
            self._leave_corner(theta, loss_fn)
        groups: list[dict[str, Any]] = [{"params": [theta], "lr": self.lr}]
        extra_tensors: list[torch.Tensor] = []
        for g in self.extra_param_groups:
            # Backtracking changes group learning rates only within this run.
            groups.append(dict(g))
            for p in g["params"]:
                extra_tensors.append(p)
        opt = torch.optim.Adam(groups, lr=self.lr, betas=self.betas)

        active_sig = None
        best_loss = float("inf")
        best_theta = theta.detach().clone()
        history: list[StepRecord] = []
        topo_transitions = 0
        total_backtracks = 0
        cached_cap = initial_capture
        best_cap = None
        best_extras = ()
        final_cap = None

        for step in range(steps):
            meta: Optional[CaptureMeta] = None
            loss_val: Optional[float] = None
            expected = active_sig if persistent or not self.allow_topology_change else None
            opt.zero_grad(set_to_none=True)
            verts, faces, meta = self.program.forward(
                theta,
                circle_segments=self.circle_segments,
                height_segments=self.height_segments,
                expected_signature=expected,
                mesh_dtype=self.mesh_dtype,
                pre_captured=cached_cap,
                retain_handle=True,
            )
            current_cap = meta.handle
            # Refuse a corner in the shape before evaluating a loss.
            current_cap.check_mesh_motion()
            if not persistent and not check_layout:
                meta.handle = None
            loss = loss_fn(verts, faces, meta)
            loss_val = float(loss.detach().cpu().item())
            if not math.isfinite(loss_val):
                raise FloatingPointError("nonfinite loss at the current parameters")
            loss.backward()

            cached_cap = None
            assert meta is not None and loss_val is not None
            topo_changed = active_sig is not None and meta.signature != active_sig
            if topo_changed:
                topo_transitions += 1
                _dampen_adam_momentum(opt, 0.5)
            active_sig = meta.signature

            if self.grad_clip is not None:
                torch.nn.utils.clip_grad_norm_([theta, *extra_tensors], self.grad_clip)
            grad = theta.grad
            grad_norm = float(grad.norm().item()) if grad is not None else 0.0

            # A finite objective can have a singular derivative. Check every
            # group before Adam updates parameters or accumulates moments,
            # including ordinary captures with the trial loss guard disabled.
            if any(p.grad is not None and not torch.isfinite(p.grad).all()
                   for p in (theta, *extra_tensors)):
                opt.zero_grad(set_to_none=True)
                raise FloatingPointError("nonfinite gradient at the current parameters")
            if persistent:
                final_cap = current_cap

            if loss_val < best_loss:
                best_loss = loss_val
                best_theta = theta.detach().clone()
                if persistent:
                    best_cap = current_cap
                    best_extras = tuple(p.detach().clone() for p in extra_tensors)

            if loss_val < tol:
                history.append(
                    StepRecord(
                        step=step,
                        loss=loss_val,
                        theta=theta.detach().cpu().tolist(),
                        grad_norm=grad_norm,
                        topology_changed=topo_changed,
                        backtracks=0,
                        forward_ms=meta.build_ms + meta.capture_ms,
                        backward_ms=meta.backward_timing_ms.get("total_ms", 0.0),
                    )
                )
                break

            # Snapshot theta, extras, and Adam state before the trial step.
            prev_theta = theta.detach().clone()
            prev_extras = [p.detach().clone() for p in extra_tensors]
            adam_snap = _snapshot_adam_state(opt)

            opt.step()
            clamp_bounds(theta, self.bounds)

            backtracks = 0
            layout_rejections = 0
            loss_rejections = 0
            accepted_cap = None
            for _ in range(self.max_backtracks):
                try:
                    trial_expected = active_sig if persistent or not self.allow_topology_change else None
                    if persistent:
                        trial_cap = current_cap.trial(theta.detach().cpu().tolist())
                    else:
                        trial_cap = self.program.capture(
                            theta,
                            circle_segments=self.circle_segments,
                            height_segments=self.height_segments,
                            expected_signature=trial_expected,
                            retain_for_grad=True,
                        )
                        trial_cap.check_mesh_motion()
                    if check_layout and not current_cap.same_mesh_layout(trial_cap):
                        raise _MeshLayoutChanged
                    guard_loss = self.max_loss_ratio is not None and loss_val > 0.0
                    if persistent or guard_loss:
                        with torch.no_grad():
                            tv, tf, tmeta = self.program.forward(
                                theta,
                                circle_segments=self.circle_segments,
                                height_segments=self.height_segments,
                                expected_signature=trial_expected,
                                mesh_dtype=self.mesh_dtype,
                                retain_handle=persistent,
                                pre_captured=trial_cap,
                            )
                            trial_loss = float(loss_fn(tv, tf, tmeta).detach().cpu().item())
                        if not math.isfinite(trial_loss) or (
                            guard_loss and not (trial_loss <= self.max_loss_ratio * loss_val + 1e-12)
                        ):
                            raise _TrialLossRejected
                        if trial_loss < best_loss:
                            best_loss = trial_loss
                            best_theta = theta.detach().clone()
                            if persistent:
                                best_cap = trial_cap
                                best_extras = tuple(p.detach().clone() for p in extra_tensors)
                    accepted_cap = trial_cap
                    break
                except (*_RECOVERABLE_CAD_ERRORS, _MeshLayoutChanged, _TrialLossRejected) as err:
                    if isinstance(err, (_MeshLayoutChanged, _solidgrad.TopologyChangedError)):
                        layout_rejections += 1
                    elif isinstance(err, _TrialLossRejected):
                        loss_rejections += 1
                    backtracks += 1
                    total_backtracks += 1
                    with torch.no_grad():
                        theta.copy_(0.5 * (prev_theta + theta))
                        for p, prev_p in zip(extra_tensors, prev_extras):
                            p.copy_(0.5 * (prev_p + p))
                    clamp_bounds(theta, self.bounds)
            else:
                # Could not validate any bisected step: restore state cleanly and shrink LR.
                with torch.no_grad():
                    theta.copy_(prev_theta)
                    for p, prev_p in zip(extra_tensors, prev_extras):
                        p.copy_(prev_p)
                _restore_adam_state(opt, adam_snap)
                for pg in opt.param_groups:
                    pg["lr"] *= 0.5

            if backtracks > 0 and accepted_cap is not None:
                # Step was shortened; restore Adam state so moments don't reflect the rejected full step.
                _restore_adam_state(opt, adam_snap)

            if persistent:
                # An exhausted search must reuse the unmodified parent next
                # time, even when a fresh mesh would have the same signature.
                final_cap = current_cap if accepted_cap is None else accepted_cap
                cached_cap = final_cap
            else:
                cached_cap = accepted_cap
            history.append(
                StepRecord(
                    step=step,
                    loss=loss_val,
                    theta=prev_theta.cpu().tolist(),
                    grad_norm=grad_norm,
                    topology_changed=topo_changed,
                    backtracks=backtracks,
                    layout_rejections=layout_rejections,
                    loss_rejections=loss_rejections,
                    trial_accepted=accepted_cap is not None,
                    forward_ms=meta.build_ms + meta.capture_ms,
                    backward_ms=meta.backward_timing_ms.get("total_ms", 0.0),
                )
            )

        return OptimizeResult(
            theta=theta.detach().clone(),
            best_theta=best_theta,
            best_loss=best_loss,
            history=history,
            topology_transitions=topo_transitions,
            total_backtracks=total_backtracks,
            final_capture=final_cap,
            best_capture=best_cap,
            best_extras=best_extras,
        )
