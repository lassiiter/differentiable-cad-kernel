"""Cross-sections: where a plane cuts a part."""

from __future__ import annotations

import json
from dataclasses import dataclass
from typing import Any, Optional, Sequence

import numpy as np
import torch

from . import _solidgrad
from .autograd import _PlateIntegral
from .expr import ScalarLike, as_expr


@dataclass(frozen=True)
class Section:
    """The flat area in which a plane cuts a part.

    The tensors are exact and differentiable in `theta`. They are integrated along
    the true edges and not along `outline`.
    """

    area: torch.Tensor
    # World coordinates. Not a number if the plane cuts nothing.
    centroid: torch.Tensor
    # Integrals of xx, yy and xy about the centroid, along `x_dir` and `y_dir`.
    second_moments: torch.Tensor
    # Closed lines around the area as (n, 3) world points, without repeating the
    # first. Seen against the normal, the area lies to their left, so holes run
    # clockwise.
    outline: list[np.ndarray]
    origin: np.ndarray
    x_dir: np.ndarray
    y_dir: np.ndarray
    normal: np.ndarray

    @property
    def outline_2d(self) -> list[np.ndarray]:
        """The outline in the plane, from `origin` along `x_dir` and `y_dir`."""
        axes = np.stack([self.x_dir, self.y_dir], axis=1)
        return [(line - self.origin) @ axes for line in self.outline]


def cut(
    handle: _solidgrad.CaptureHandle,
    theta: torch.Tensor,
    origin: Sequence[ScalarLike],
    normal: Sequence[ScalarLike],
    x_dir: Optional[Sequence[ScalarLike]],
    segments: int,
    owner: Any,
) -> Section:
    def vector(v: Sequence[ScalarLike], what: str) -> list[dict[str, Any]]:
        if len(v) != 3:
            raise ValueError(f"{what} needs three components, got {len(v)}")
        return [as_expr(x, owner=owner).to_dict() for x in v]

    plane = {"origin": vector(origin, "origin"), "normal": vector(normal, "normal")}
    if x_dir is not None:
        plane["x_dir"] = vector(x_dir, "x_dir")
    values, rates, why, loops, frame = handle.section(json.dumps(plane), int(segments))

    def jacobian() -> list[list[float]]:
        if rates is None:
            raise _solidgrad.DiffError(why)
        return rates

    numbers = _PlateIntegral.apply(theta, lambda: values, jacobian)
    return Section(
        numbers[0], numbers[1:4], numbers[4:7],
        [np.array(line) for line in loops], *(np.array(v) for v in frame),
    )
