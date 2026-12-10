"""PyTorch autograd.Function bridge to vcad-kernel-diff reverse-mode B-rep VJP."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np
import torch

from . import _vcad_torch


@dataclass
class CaptureMeta:
    """Diagnostics and topology metadata returned from a frozen-topology forward pass."""

    signature: Any = None
    census: dict[str, int] = field(default_factory=dict)
    all_analytic: bool = True
    build_ms: float = 0.0
    capture_ms: float = 0.0
    volume: float = 0.0
    backward_timing_ms: dict[str, float] = field(default_factory=dict)
    handle: Any = None


class BRepDiffFunction(torch.autograd.Function):
    """Differentiable B-rep CAD forward/backward op backed by vcad-kernel-diff.

    Forward:
        Builds the exact B-rep solid at `theta`, captures a frozen tessellation plan,
        and returns `(verts, faces)` on `theta.device`.

    Backward:
        Receives per-vertex gradients `dL/dV` (e.g. from `nvdiffrast.backward()`),
        runs a single reverse-mode seam pullback in Rust (`evaluate_with_pullback`),
        synthesizes surface seedings (`synthesize_seeding`), and returns exact `dL/dtheta`.
    """

    @staticmethod
    def forward(  # type: ignore[override]
        ctx: Any,
        theta: torch.Tensor,
        rust_program: _vcad_torch.Program,
        circle_segments: int,
        height_segments: int,
        probe_h: float,
        expected_signature: Optional[_vcad_torch.TopologySignature],
        meta: CaptureMeta,
    ) -> tuple[torch.Tensor, torch.Tensor]:
        if theta.ndim != 1:
            raise ValueError(f"Expected 1-D theta tensor, got shape {tuple(theta.shape)}")
        theta_list = theta.detach().to(device="cpu", dtype=torch.float64).tolist()
        cap = rust_program.capture(
            theta_list,
            int(circle_segments),
            int(height_segments),
            expected_signature,
        )

        verts_np = np.frombuffer(cap.vertices_f64_bytes(), dtype=np.float64).reshape(-1, 3).copy()
        faces_np = np.frombuffer(cap.triangles_u32_bytes(), dtype=np.uint32).reshape(-1, 3).astype(np.int32)

        verts = torch.from_numpy(verts_np).to(device=theta.device, dtype=theta.dtype)
        faces = torch.from_numpy(faces_np).to(device=theta.device, dtype=torch.int32)

        census_tuple = cap.surface_census()
        meta.signature = cap.signature
        meta.census = {
            "plane": census_tuple[0],
            "cylinder": census_tuple[1],
            "sphere": census_tuple[2],
            "cone": census_tuple[3],
            "torus": census_tuple[4],
            "bilinear": census_tuple[5],
            "bspline": census_tuple[6],
        }
        meta.all_analytic = cap.all_analytic()
        meta.build_ms = cap.build_ms
        meta.capture_ms = cap.capture_ms
        meta.volume = cap.volume
        meta.handle = cap

        ctx.cap = cap
        ctx.probe_h = float(probe_h)
        ctx.theta_device = theta.device
        ctx.theta_dtype = theta.dtype
        ctx.meta = meta
        ctx.mark_non_differentiable(faces)

        return verts, faces

    @staticmethod
    def backward(  # type: ignore[override]
        ctx: Any,
        grad_verts: Optional[torch.Tensor],
        grad_faces: Optional[torch.Tensor],
    ) -> tuple[Optional[torch.Tensor], None, None, None, None, None, None]:
        if grad_verts is None:
            return None, None, None, None, None, None, None

        grad_np = np.ascontiguousarray(
            grad_verts.detach().to(device="cpu", dtype=torch.float64).numpy(),
            dtype="<f8",
        )
        grad_theta_list, timing = ctx.cap.backward_bytes(grad_np.tobytes(), ctx.probe_h)
        ctx.meta.backward_timing_ms = {
            "pullback_ms": timing[0],
            "synthesis_ms": timing[1],
            "contract_ms": timing[2],
            "total_ms": timing[3],
        }
        grad_theta = torch.tensor(
            grad_theta_list,
            device=ctx.theta_device,
            dtype=ctx.theta_dtype,
        )
        return grad_theta, None, None, None, None, None, None
