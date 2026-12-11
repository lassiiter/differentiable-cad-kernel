"""GPU-native differentiable 6-DoF rigid transforms and articulated joint kinematics."""

from __future__ import annotations

from typing import Optional

import torch


def rodrigues_matrix(rotvec: torch.Tensor) -> torch.Tensor:
    """Differentiable SO(3) rotation matrix from axis-angle `rotvec` (shape `(3,)`)."""
    theta_sq = torch.dot(rotvec, rotvec)
    theta = torch.sqrt(theta_sq + 1e-12)
    # Taylor expansion around 0 avoids division-by-zero in backward().
    small = theta_sq < 1e-8
    a = torch.where(small, 1.0 - theta_sq / 6.0, torch.sin(theta) / theta)
    b = torch.where(small, 0.5 - theta_sq / 24.0, (1.0 - torch.cos(theta)) / (theta_sq + 1e-12))

    wx, wy, wz = rotvec[0], rotvec[1], rotvec[2]
    zero = torch.zeros_like(wx)
    k = torch.stack(
        [
            torch.stack([zero, -wz, wy]),
            torch.stack([wz, zero, -wx]),
            torch.stack([-wy, wx, zero]),
        ]
    )
    eye = torch.eye(3, device=rotvec.device, dtype=rotvec.dtype)
    return eye + a * k + b * (k @ k)


def apply_rigid_transform(
    verts: torch.Tensor,
    translation: Optional[torch.Tensor] = None,
    rotvec: Optional[torch.Tensor] = None,
    scale: Optional[torch.Tensor] = None,
) -> torch.Tensor:
    """Apply GPU-differentiable scale, SO(3) rotation, and translation to `verts` `(N, 3)`."""
    out = verts
    if scale is not None:
        out = out * scale
    if rotvec is not None:
        rot = rodrigues_matrix(rotvec)
        out = out @ rot.transpose(-1, -2)
    if translation is not None:
        out = out + translation
    return out


def apply_revolute_joint(
    verts: torch.Tensor,
    pivot: torch.Tensor,
    axis: torch.Tensor,
    angle_rad: torch.Tensor,
) -> torch.Tensor:
    """Rotate `verts` `(N, 3)` about an articulated revolute joint `(pivot, axis, angle_rad)`."""
    unit_axis = axis / torch.clamp(torch.linalg.norm(axis), min=1e-12)
    rot = rodrigues_matrix(unit_axis * angle_rad)
    return (verts - pivot) @ rot.transpose(-1, -2) + pivot
