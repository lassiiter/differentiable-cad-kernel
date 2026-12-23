"""Descent on a part's exact integrals, also where faces line up.

Where faces of a part line up, growing and shrinking a dimension change volume
or area at different rates, so there is no gradient. There still is a rate in
every direction, and that is enough to tell which way is down.
"""

from __future__ import annotations

import functools
import math
from dataclasses import dataclass, field
from typing import Callable, Optional, Sequence

import torch

from . import _solidgrad
from .cad import CompiledProgram, ShapeChange, _name_changes

Loss = Callable[[torch.Tensor, torch.Tensor], torch.Tensor]
_CAD_ERRORS = (_solidgrad.CadBuildError, _solidgrad.DiffError)


@dataclass
class DescentStep:
    loss: float
    theta: list[float]
    # The rate of the loss along the unit direction that was followed.
    slope: float
    # Dimensions that part faces here, so that they have no derivative.
    corners: list[str]
    # Set if the step ends exactly where faces come to line up.
    landed: Optional[ShapeChange] = None


@dataclass
class DescentResult:
    theta: torch.Tensor
    loss: float
    # Whether no direction was found that lowers the loss.
    stationary: bool
    history: list[DescentStep] = field(default_factory=list)


class _Slopes:
    """Rates of a loss at one shape."""

    def __init__(self, handle, theta: torch.Tensor, loss_fn: Loss) -> None:
        self.handle = handle
        q = torch.tensor(handle.integrals(), dtype=torch.float64, requires_grad=True)
        t = theta.detach().clone().requires_grad_()
        loss = loss_fn(q, t)
        self.loss = float(loss.detach())
        if not math.isfinite(self.loss):
            raise FloatingPointError("nonfinite loss")
        w, e = torch.autograd.grad(loss, (q, t), allow_unused=True)
        self.weights = [0.] * q.numel() if w is None else w.tolist()
        self.direct = [0.] * t.numel() if e is None else e.tolist()

    def _sum(self, rates) -> Optional[float]:
        used = [(w, r) for w, r in zip(self.weights, rates) if w != 0.]
        if any(r is None for _, r in used):
            return None
        return sum(w * r for w, r in used)

    @functools.cached_property
    def _sides(self) -> list[list[Optional[float]]]:
        """Per parameter, the rate while it shrinks and while it grows."""
        out = []
        for two, e in zip(self.handle.integral_sides(), self.direct):
            rates = [self._sum(r) for r in two]
            out.append([None if r is None else r + e for r in rates])
        return out

    def sides(self) -> list[list[Optional[float]]]:
        return self._sides

    def gradient(self) -> Optional[torch.Tensor]:
        sides = self.sides()
        if any(a is None or a != b for a, b in sides):
            return None
        return torch.tensor([a for a, _ in sides], dtype=torch.float64)

    def along(self, way: Sequence[float]) -> Optional[float]:
        rate = self._sum(self.handle.integral_slope(list(way)))
        return None if rate is None else rate + sum(e * d for e, d in zip(self.direct, way))


def _shortest(points: torch.Tensor) -> torch.Tensor:
    """The point of the convex hull of some rows that is closest to zero."""
    share = torch.full((len(points),), 1. / len(points), dtype=points.dtype)
    for _ in range(2000):
        x = share @ points
        reach = points @ x
        low = int(reach.argmin())
        # Move weight from the worst row in use to the best one.
        high = int(torch.where(share > 0., reach, -math.inf).argmax())
        way = points[low] - points[high]
        gain = float(reach[high] - reach[low])
        if gain <= 1e-14 * float(1. + reach.abs().max()):
            break
        step = min(gain / float(way @ way), float(share[high]))
        share[low] += step
        share[high] -= step
    return share @ points


def _bent(bend, step, before, after) -> Optional[torch.Tensor]:
    """A BFGS update of an inverse Hessian, across changes of shape too."""
    if before is None or after is None:
        return bend
    turn = after - before
    curve = float(step @ turn)
    if curve <= 1e-12 * float(step.norm() * turn.norm()):
        return bend
    eye = torch.eye(len(step), dtype=torch.float64)
    if bend is None:
        bend = eye * curve / float(turn @ turn)
    left = eye - torch.outer(step, turn) / curve
    return left @ bend @ left.T + torch.outer(step, step) / curve


def steepest_descent(
    handle: _solidgrad.CaptureHandle,
    theta: torch.Tensor,
    loss_fn: Loss,
    *,
    held: Sequence[tuple[bool, bool]] = (),
    flat: float = 1e-9,
) -> tuple[Optional[torch.Tensor], float]:
    """A unit direction in which a loss of the part's integrals falls, and its rate.

    `loss_fn(integrals, theta)` gets the eleven values of
    `CompiledProgram.integrals`. Where the loss has a gradient, this is its
    direction. Elsewhere rates in several directions are combined, and the
    returned direction is checked: the loss falls along it at the returned rate.
    Returns `(None, 0.0)` if no such direction was found. `held` tells for each
    parameter whether it may not shrink and may not grow.
    """
    return _descent(_Slopes(handle, theta.detach().double().cpu(), loss_fn), held, flat)


def _descent(f: _Slopes, held, flat, bend=None) -> tuple[Optional[torch.Tensor], float]:
    # `bend` is an inverse Hessian for places with a gradient.
    n = len(f.direct)
    held = list(held) or [(False, False)] * n
    sides = f.sides()

    def allowed(d: torch.Tensor) -> Optional[torch.Tensor]:
        d = d.clone()
        for k, (down, up) in enumerate(held):
            if (down and d[k] < 0.) or (up and d[k] > 0.):
                d[k] = 0.
        size = float(d.norm())
        return d / size if size > 0. else None

    scale = max([abs(r) for two in sides for r in two if r is not None], default=0.)
    least = flat * (1. + scale)
    smooth = [a is not None and a == b for a, b in sides]
    best: tuple[Optional[torch.Tensor], float] = (None, -least)

    def offer(d: Optional[torch.Tensor]) -> None:
        nonlocal best
        if d is None:
            return
        rate = f.along(d.tolist())
        if rate is not None and rate < best[1]:
            best = (d, rate)

    if all(smooth):
        down = -torch.tensor([s[0] for s in sides], dtype=torch.float64)
        offer(allowed(down))
        if bend is not None and best[0] is not None:
            quick = allowed(bend @ down)
            rate = None if quick is None else f.along(quick.tolist())
            # Not across the valley floor, nor uphill.
            if rate is not None and rate < 1e-6 * best[1]:
                best = (quick, rate)
        return best if best[0] is not None else (None, 0.)

    # Each parameter alone, whichever way is better.
    start = torch.zeros(n, dtype=torch.float64)
    for k, (down, up) in enumerate(sides):
        falls = [(-down, -1.) if down is not None else (0., 0.),
                 (up, 1.) if up is not None else (0., 0.)]
        rate, way = min(falls)
        if rate < 0. and not held[k][way > 0.]:
            start[k] = -way * rate
            alone = torch.zeros(n, dtype=torch.float64)
            alone[k] = way
            if rate < best[1]:
                best = (alone, rate)
    offer(allowed(start))

    # Rates depend on the direction, and are linear among nearby ones. Collect
    # the gradients that hold in different ones. Against the shortest mean of
    # them all, the loss falls whichever applies.
    dice = torch.Generator().manual_seed(0)
    gradients: list[torch.Tensor] = []
    way = start if start.norm() > 0. else torch.randn(n, generator=dice, dtype=torch.float64)
    for _ in range(4 + 2 * smooth.count(False)):
        # No special direction, so that faces that part do so clearly.
        near = way / way.norm() + 1e-2 * torch.randn(n, generator=dice, dtype=torch.float64)
        base = f.along(near.tolist())
        row = [s[0] if ok else None for s, ok in zip(sides, smooth)]
        if base is not None:
            for k in (k for k in range(n) if not smooth[k]):
                # Small enough to keep the order in which faces move apart.
                moved = near.clone()
                moved[k] += 1e-5
                rate = f.along(moved.tolist())
                row[k] = None if rate is None else (rate - base) / 1e-5
        if base is None or any(r is None for r in row):
            way = torch.randn(n, generator=dice, dtype=torch.float64)
            continue
        gradients.append(torch.tensor(row, dtype=torch.float64))
        shortest = _shortest(torch.stack(gradients))
        if float(shortest.norm()) <= 1e-7 * (1. + scale):
            break
        way = -shortest
        offer(allowed(way))
        offer(allowed(-gradients[-1]))
    return best if best[0] is not None else (None, 0.)


def descend(
    program: CompiledProgram,
    theta0: torch.Tensor,
    loss_fn: Loss,
    *,
    steps: int = 100,
    first_step: Optional[float] = None,
    bounds: Optional[Sequence[Optional[tuple[float, float]]]] = None,
    tol: float = 1e-9,
    circle_segments: int = 3,
) -> DescentResult:
    """Lower a loss of a part's exact integrals, through changes of shape.

    `loss_fn(integrals, theta)` gets the eleven values of
    `CompiledProgram.integrals`. Every step lowers the loss. A step that would
    end close to a change of shape also tries to end exactly on it, where faces
    line up, because losses often have their minimum there. From such a shape
    `steepest_descent` finds the way on, along it or off to either side.
    """
    theta = theta0.detach().double().cpu().clone()
    bounds = list(bounds if bounds is not None else program.bounds) or [None] * theta.numel()
    lo = torch.tensor([-math.inf if b is None else float(b[0]) for b in bounds], dtype=torch.float64)
    hi = torch.tensor([math.inf if b is None else float(b[1]) for b in bounds], dtype=torch.float64)
    theta = theta.clamp(lo, hi)

    def look(t: torch.Tensor) -> _Slopes:
        return _Slopes(program.capture(t, circle_segments=circle_segments), t, loss_fn)

    def attempt(t: torch.Tensor) -> Optional[_Slopes]:
        try:
            return look(t)
        except (*_CAD_ERRORS, FloatingPointError):
            return None

    here = look(theta)
    names = program.param_names
    history: list[DescentStep] = []
    size = first_step if first_step is not None else 0.1 * max(1e-3, float(theta.abs().max()))
    stationary = False
    bend: Optional[torch.Tensor] = None
    for _ in range(steps):
        held = [(bool(theta[k] <= lo[k]), bool(theta[k] >= hi[k])) for k in range(theta.numel())]
        way, slope = _descent(here, held, tol, bend)
        if way is None:
            stationary = True
            break
        corners = [names[k] for k in here.handle.corners()]
        step, found, landed = size, None, None
        for _ in range(40):
            there = (theta + step * way).clamp(lo, hi)
            f = attempt(there)
            if f is not None and f.loss <= here.loss + 1e-4 * step * slope:
                found = (there, f)
                break
            step *= 0.5
        reach = step if found else size
        # Faces that line up nearby, seen from here and from the new shape.
        for start, seen in [(theta, here)] + ([found] if found else []):
            for change in _name_changes(program, start.tolist(), seen.handle.shape_changes()):
                k = change.parameter
                if change.by == 0. or abs(change.by) > 2. * reach * max(abs(float(way[k])), 0.1):
                    continue
                if seen is here:
                    # Follow the direction until this dimension is there.
                    if float(way[k]) * change.by <= 0.:
                        continue
                    there = theta + change.by / float(way[k]) * way
                else:
                    there = start.clone()
                there[k] = change.at
                there = there.clamp(lo, hi)
                f = attempt(there)
                if f is not None and f.loss < min(here.loss, found[1].loss if found else math.inf):
                    found, landed = (there, f), change
        history.append(DescentStep(here.loss, theta.tolist(), slope, corners, landed))
        if found is None:
            break
        moved = float((found[0] - theta).norm())
        gain = here.loss - found[1].loss
        bend = _bent(bend, found[0] - theta, here.gradient(), found[1].gradient())
        theta, here = found
        size = max(2. * moved, 1e-9)
        if gain <= 1e-15 * abs(here.loss):
            break
    return DescentResult(theta.to(theta0), here.loss, stationary, history)
