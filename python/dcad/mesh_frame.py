"""Fixed rigid coordinates for mesh output. Model geometry stays in world space."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
import torch

from . import _dcad

_Vector = tuple[float, float, float]
_IDENTITY = ((1., 0., 0.), (0., 1., 0.), (0., 0., 1.))


def _fixed(value, shape: tuple[int, ...], name: str) -> np.ndarray:
    if isinstance(value, torch.Tensor):
        if value.requires_grad or value.dtype != torch.float64:
            raise TypeError(f"{name} must be fixed float64 coordinates")
        value = value.cpu().numpy()
    data = np.asarray(value)
    if data.dtype.kind not in "iuf" or (data.dtype.kind == "f" and data.itemsize != 8):
        raise TypeError(f"{name} requires real, double precision coordinates")
    if data.shape != shape or not np.isfinite(data).all():
        raise ValueError(f"{name} must contain finite coordinates with shape {shape}")
    return data.astype(np.float64, copy=False)


@dataclass(frozen=True, init=False, slots=True)
class MeshFrame:
    """Fixed output frame, independent of sketch workplanes and model parameters.

    Supply an origin in model units (normally mm) and the three local unit
    axes as rows in world coordinates. Coordinates are copied. Arrays and
    tensors with floating values must be float64. Keep the same frame across
    edits when comparing motion. No automatic choice of origin or units.
    """

    origin: _Vector
    axes: tuple[_Vector, _Vector, _Vector]

    def __init__(
        self,
        origin: Sequence[float] | torch.Tensor,
        axes: Sequence[Sequence[float]] | torch.Tensor = _IDENTITY,
    ) -> None:
        point = _fixed(origin, (3,), "origin")
        basis = _fixed(axes, (3, 3), "axes")
        if (np.max(np.abs(basis)) > 1. + 1e-12 or
                np.max(np.abs(basis @ basis.T - np.eye(3))) > 1e-12 or np.linalg.det(basis) <= 0.):
            raise ValueError("MeshFrame axes must be right-handed and orthonormal")
        object.__setattr__(self, "origin", tuple(point.tolist()))
        object.__setattr__(self, "axes", tuple(tuple(row) for row in basis.tolist()))

    def vectors_to_world(self, vectors: torch.Tensor) -> torch.Tensor:
        """Rotate local vectors or normals into world coordinates in float64."""
        return vectors.double() @ vectors.new_tensor(self.axes, dtype=torch.float64)

    def points_to_world(self, points: torch.Tensor) -> torch.Tensor:
        """Recover world positions in float64, preserving autograd connectivity."""
        return self.vectors_to_world(points) + points.new_tensor(self.origin, dtype=torch.float64)

    def vectors_to_local(self, vectors: torch.Tensor) -> torch.Tensor:
        """Rotate world vectors or normals into local coordinates in float64."""
        return vectors.double() @ vectors.new_tensor(self.axes, dtype=torch.float64).T

    def _positions(self, world: torch.Tensor, faces: torch.Tensor, dtype: torch.dtype) -> torch.Tensor:
        # Use ordinary torch operations so the transpose of this fixed
        # rotation feeds double cotangents to the original native VJP.
        basis = world.new_tensor(self.axes)
        local = ((world - world.new_tensor(self.origin)) @ basis.T).to(dtype)
        with torch.no_grad():
            # Even a double output can collapse if its origin is far away.
            # Compare against world edges, before subtraction of the origin.
            if not torch.isfinite(local).all():
                raise _dcad.CadBuildError(f"{dtype} local mesh contains non-finite coordinates")
            rounded = local.double()
            for first in range(0, len(faces), 16384):
                idx = faces[first:first+16384].long()
                a, b, c = world[idx].unbind(1)
                reference = torch.linalg.cross(b-a, c-a) @ basis.T
                a, b, c = rounded[idx].unbind(1)
                signed = (torch.linalg.cross(b-a, c-a)*reference).sum(1)
                bad = ~(torch.isfinite(signed) & (signed > 0.))
                if bad.any():
                    i = first + int(bad.nonzero()[0, 0])
                    raise _dcad.CadBuildError(
                        f"{dtype} local mesh loses orientation at triangle {i}. "
                        "Choose a nearer origin or higher precision."
                    )
        return local

    @torch.no_grad()
    def evaluate_frozen(
        self,
        handle: _dcad.CaptureHandle,
        theta: torch.Tensor,
        *,
        mesh_dtype: torch.dtype | None = None,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Return checked local positions and split normals on a frozen layout.

        This is a non-differentiable replay diagnostic for ordinary handles.
        Use the program's forward methods with mesh_frame for gradients.
        """
        if not isinstance(handle, _dcad.CaptureHandle):
            raise TypeError("Frozen replay requires an ordinary CaptureHandle")
        if theta.ndim != 1 or theta.dtype not in (torch.float32, torch.float64):
            raise ValueError("Expected a one-dimensional float32 or float64 theta")
        dtype = _output_dtype(self, theta, mesh_dtype)
        values = theta.detach().cpu().tolist()

        def vectors(data: bytes) -> torch.Tensor:
            return torch.frombuffer(bytearray(data), dtype=torch.float64).reshape(-1, 3).to(theta.device)

        world = vectors(handle.evaluate_frozen_f64_bytes(values))
        faces = torch.frombuffer(bytearray(handle.triangles_u32_bytes()), dtype=torch.int32).reshape(-1, 3)
        local = self._positions(world, faces.to(theta.device), dtype)
        n = vectors(handle.evaluate_frozen_normals_f64_bytes(values))
        return local, self.vectors_to_local(n).to(dtype)


def _output_dtype(frame: MeshFrame, theta: torch.Tensor, dtype: torch.dtype | None) -> torch.dtype:
    if not isinstance(frame, MeshFrame):
        raise TypeError("mesh_frame must be a MeshFrame")
    result = theta.dtype if dtype is None else dtype
    if result not in (torch.float32, torch.float64):
        raise TypeError("Mesh output requires float32 or float64")
    return result
