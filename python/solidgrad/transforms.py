"""GPU-native differentiable 6-DoF rigid transforms and articulated joint kinematics."""

from __future__ import annotations

from typing import Optional

import torch


def rodrigues_matrix(rotvec: torch.Tensor) -> torch.Tensor:
    """Differentiable SO(3) rotation matrix from axis-angle `rotvec` (shape `(3,)`).

    Uses the half-angle identity ``(1 - cos θ) / θ² = 2 sin²(θ/2) / θ²`` together
    with a double-where Taylor branch around ``θ = 0``, eliminating float32
    catastrophic cancellation and zero-norm backward NaNs.
    """
    theta_sq = torch.dot(rotvec, rotvec)
    eps = 1e-4 if rotvec.dtype == torch.float32 else 1e-8
    small = theta_sq < eps

    # Double-where keeps backward through sqrt completely finite at theta_sq == 0.
    safe_sq = torch.where(small, torch.ones_like(theta_sq), theta_sq)
    theta = torch.sqrt(safe_sq)
    half = 0.5 * theta
    sin_half = torch.sin(half)

    a = torch.where(
        small,
        1.0 - theta_sq / 6.0 + (theta_sq * theta_sq) / 120.0,
        torch.sin(theta) / theta,
    )
    b = torch.where(
        small,
        0.5 - theta_sq / 24.0 + (theta_sq * theta_sq) / 720.0,
        2.0 * (sin_half * sin_half) / safe_sq,
    )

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


def rpy_to_matrix_torch(rpy: torch.Tensor) -> torch.Tensor:
    """Differentiable URDF fixed-axis RPY rotation matrix ``Rz(yaw) @ Ry(pitch) @ Rx(roll)``."""
    r, p, y = rpy[0], rpy[1], rpy[2]
    cr, sr = torch.cos(r), torch.sin(r)
    cp, sp = torch.cos(p), torch.sin(p)
    cy, sy = torch.cos(y), torch.sin(y)
    return torch.stack(
        [
            torch.stack([cy * cp, cy * sp * sr - sy * cr, cy * sp * cr + sy * sr]),
            torch.stack([sy * cp, sy * sp * sr + cy * cr, sy * sp * cr - cy * sr]),
            torch.stack([-sp, cp * sr, cp * cr]),
        ]
    )


def _safe_unit_axis(axis: torch.Tensor) -> torch.Tensor:
    norm_sq = torch.dot(axis, axis)
    tiny = norm_sq < 1e-24
    safe_sq = torch.where(tiny, torch.ones_like(norm_sq), norm_sq)
    return axis / torch.sqrt(safe_sq)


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
    unit_axis = _safe_unit_axis(axis)
    rot = rodrigues_matrix(unit_axis * angle_rad)
    return (verts - pivot) @ rot.transpose(-1, -2) + pivot


def apply_prismatic_joint(
    verts: torch.Tensor,
    axis: torch.Tensor,
    displacement: torch.Tensor,
) -> torch.Tensor:
    """Translate `verts` `(N, 3)` along a prismatic joint `(axis, displacement)`."""
    unit_axis = _safe_unit_axis(axis)
    return verts + unit_axis * displacement
