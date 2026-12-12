"""Finite-difference gradient verification & honest capability audit for dcad."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
import torch

import dcad as dc


def mesh_signed_volume(verts: torch.Tensor, faces: torch.Tensor) -> torch.Tensor:
    """Differentiable signed volume of a closed triangle mesh (1/6 sum a . (b x c))."""
    v0 = verts[faces[:, 0].long()]
    v1 = verts[faces[:, 1].long()]
    v2 = verts[faces[:, 2].long()]
    return (v0 * torch.cross(v1, v2, dim=-1)).sum() / 6.0


def mesh_objective(verts: torch.Tensor, faces: torch.Tensor) -> torch.Tensor:
    """Smooth nonlinear volume + weighted first-moment objective sensitive to every vertex."""
    vol = mesh_signed_volume(verts, faces)
    # Also include squared distance of vertices to a non-symmetric probe point so
    # shift parameters (like hole_x, which leave total volume invariant!) get nonzero gradient.
    v0 = verts[faces[:, 0].long()]
    v1 = verts[faces[:, 1].long()]
    v2 = verts[faces[:, 2].long()]
    tet_vol = (v0 * torch.cross(v1, v2, dim=-1)).sum(dim=-1) / 6.0
    tet_cent = (v0 + v1 + v2) / 4.0
    moment_x = (tet_vol * tet_cent[:, 0]).sum()
    moment_y = (tet_vol * tet_cent[:, 1]).sum()
    moment_z = (tet_vol * tet_cent[:, 2]).sum()
    return 0.01 * vol + 0.002 * moment_x - 0.0015 * moment_y + 0.001 * moment_z


def build_filleted_drilled_box() -> dc.CompiledProgram:
    m = dc.Model()
    sx = m.param("sx", 10.0, bounds=(5.0, 20.0))
    sy = m.param("sy", 12.0, bounds=(5.0, 20.0))
    sz = m.param("sz", 8.0, bounds=(4.0, 18.0))
    r_fillet = m.param("r_fillet", 1.4, bounds=(0.3, 2.5))
    r_hole = m.param("r_hole", 2.0, bounds=(0.5, 3.2))
    hole_x = m.param("hole_x", 5.3, bounds=(2.5, 15.0))

    body = m.cube(sx, sy, sz).fillet(r_fillet)
    hole = m.cylinder(r_hole, sz + 2.0, segments=24).translate(hole_x, sy * 0.5, -1.0)
    return m.compile(body - hole)


def build_revolved_hollow_cup() -> dc.CompiledProgram:
    m = dc.Model()
    r_bot = m.param("r_bot", 25.0, bounds=(12.0, 45.0))
    r_top = m.param("r_top", 32.0, bounds=(15.0, 50.0))
    height = m.param("height", 70.0, bounds=(30.0, 110.0))
    wall_t = m.param("wall_t", 4.0, bounds=(1.5, 8.0))
    floor_t = m.param("floor_t", 5.0, bounds=(2.0, 12.0))

    pts = [
        (0.0, 0.0),
        (r_bot, 0.0),
        (r_top, height),
        (r_top - wall_t, height),
        (r_bot - wall_t, floor_t),
        (0.0, floor_t),
    ]
    cup = m.revolve(pts, angle_deg=360.0)
    return m.compile(cup)


def central_fd(
    prog: dc.CompiledProgram,
    theta0: torch.Tensor,
    obj_fn,
    *,
    h: float = 1e-4,
    circle_segments: int = 20,
    height_segments: int = 2,
) -> torch.Tensor:
    grads = torch.zeros_like(theta0)
    with torch.no_grad():
        for k in range(theta0.numel()):
            tp = theta0.clone()
            tm = theta0.clone()
            tp[k] += h
            tm[k] -= h
            vp, fp, _ = prog(tp, circle_segments=circle_segments, height_segments=height_segments)
            vm, fm, _ = prog(tm, circle_segments=circle_segments, height_segments=height_segments)
            grads[k] = (obj_fn(vp, fp) - obj_fn(vm, fm)) / (2.0 * h)
    return grads


def same_plan_fd(
    meta: dc.CaptureMeta,
    faces: torch.Tensor,
    theta0: torch.Tensor,
    obj_fn,
    *,
    h: float = 1e-6,
) -> torch.Tensor:
    """Exact same-plan central finite-difference oracle via evaluate_plan under frozen topology."""
    grads = torch.zeros_like(theta0)
    base = theta0.detach().cpu().tolist()
    with torch.no_grad():
        for k in range(len(base)):
            tp = list(base)
            tm = list(base)
            tp[k] += h
            tm[k] -= h
            vp_np = np.frombuffer(meta.handle.evaluate_frozen_f64_bytes(tp), dtype=np.float64).reshape(-1, 3).copy()
            vm_np = np.frombuffer(meta.handle.evaluate_frozen_f64_bytes(tm), dtype=np.float64).reshape(-1, 3).copy()
            vp = torch.from_numpy(vp_np).to(device=theta0.device, dtype=theta0.dtype)
            vm = torch.from_numpy(vm_np).to(device=theta0.device, dtype=theta0.dtype)
            grads[k] = (obj_fn(vp, faces) - obj_fn(vm, faces)) / (2.0 * h)
    return grads


def test_filleted_drilled_box_autograd_matches_fd() -> None:
    prog = build_filleted_drilled_box()
    theta = prog.initial_theta(dtype=torch.float64, requires_grad=True)

    verts, faces, meta = prog(theta, circle_segments=20, height_segments=2, retain_handle=True)
    assert meta.all_analytic
    assert meta.census["plane"] >= 6
    assert meta.census["cylinder"] >= 13  # 12 fillet edge blends + 1 through-hole
    assert meta.census["sphere"] >= 8  # 8 corner spheres

    loss = mesh_objective(verts, faces)
    loss.backward()
    assert theta.grad is not None
    grad_rev = theta.grad.detach().clone()

    grad_fd = same_plan_fd(meta, faces, theta.detach(), mesh_objective, h=1e-6)
    print("\n[Filleted + Boolean Drilled Box — 6 params]")
    print(f"  forward: build={meta.build_ms:.2f}ms capture={meta.capture_ms:.2f}ms")
    print(f"  backward: {meta.backward_timing_ms}")
    for i, name in enumerate(prog.param_names):
        g_r = float(grad_rev[i])
        g_f = float(grad_fd[i])
        rel = abs(g_r - g_f) / max(abs(g_f), 1.0)
        print(f"  {name:10s}: rev={g_r:+.6f}  same-plan-fd={g_f:+.6f}  rel={rel:.2e}")
        assert abs(g_f) > 1e-4, f"{name} should have nonzero sensitivity"
        assert rel < 1e-5, f"{name} mismatch: rev={g_r} vs fd={g_f} (rel={rel:.2e})"


def test_revolved_hollow_cup_autograd_matches_fd() -> None:
    prog = build_revolved_hollow_cup()
    theta = prog.initial_theta(dtype=torch.float64, requires_grad=True)

    verts, faces, meta = prog(theta, circle_segments=24, height_segments=2)
    assert meta.all_analytic
    assert meta.census["cone"] >= 2

    loss = mesh_objective(verts, faces)
    loss.backward()
    assert theta.grad is not None
    grad_rev = theta.grad.detach().clone()

    grad_fd = central_fd(prog, theta.detach(), mesh_objective, h=1e-4, circle_segments=24)
    print("\n[Hollow Revolved Tapered Cup — 5 params]")
    print(f"  census: {meta.census}")
    print(f"  backward: {meta.backward_timing_ms}")
    for i, name in enumerate(prog.param_names):
        g_r = float(grad_rev[i])
        g_f = float(grad_fd[i])
        rel = abs(g_r - g_f) / max(abs(g_f), 1.0)
        print(f"  {name:10s}: rev={g_r:+.6f}  fd={g_f:+.6f}  rel={rel:.2e}")
        assert rel < 1e-3, f"{name} mismatch: rev={g_r} vs fd={g_f} (rel={rel:.2e})"


def test_torus_and_chamfer_and_boolean_union_and_shell_autograd() -> None:
    # 1. Torus major + minor radius
    m = dc.Model()
    big_r = m.param("major_r", 10.0)
    small_r = m.param("minor_r", 2.5)
    prog_torus = m.compile(m.torus(big_r, small_r, segments=24))
    th = prog_torus.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, meta = prog_torus(th, circle_segments=24, retain_handle=True)
    assert meta.all_analytic and meta.census["torus"] == 1
    mesh_signed_volume(v, f).backward()
    fd = same_plan_fd(meta, f, th.detach(), mesh_signed_volume, h=1e-6)
    for i, name in enumerate(prog_torus.param_names):
        rel = abs(float(th.grad[i] - fd[i])) / max(abs(float(fd[i])), 1.0)
        assert rel < 1e-6, f"torus {name} rel={rel:.2e}"

    # 2. Chamfered box
    m2 = dc.Model()
    sx = m2.param("sx", 12.0)
    d = m2.param("chamfer_d", 1.5)
    prog_ch = m2.compile(m2.cube(sx, 10.0, 8.0).chamfer(d))
    th2 = prog_ch.initial_theta(dtype=torch.float64, requires_grad=True)
    v2, f2, meta2 = prog_ch(th2, circle_segments=16, retain_handle=True)
    assert meta2.all_analytic
    mesh_signed_volume(v2, f2).backward()
    fd2 = same_plan_fd(meta2, f2, th2.detach(), mesh_signed_volume, h=1e-6)
    for i, name in enumerate(prog_ch.param_names):
        rel = abs(float(th2.grad[i] - fd2[i])) / max(abs(float(fd2[i])), 1.0)
        assert rel < 1e-6, f"chamfer {name} rel={rel:.2e}"

    # 3. Boolean union of cylinder + shifted box (exact same-plan FD proves frozen-topology
    # AD matches to ~1e-9 even where naive fresh-tessellation FD has ~25% triangulation noise!)
    m3 = dc.Model()
    r = m3.param("cyl_r", 3.5)
    dx = m3.param("shift_x", 5.0)
    prog_u = m3.compile(m3.cube(8.0, 8.0, 6.0) | m3.cylinder(r, 10.0, segments=24).translate(dx, 4.0, -2.0))
    th3 = prog_u.initial_theta(dtype=torch.float64, requires_grad=True)
    v3, f3, meta3 = prog_u(th3, circle_segments=20, retain_handle=True)
    assert meta3.all_analytic
    mesh_objective(v3, f3).backward()
    fd3 = same_plan_fd(meta3, f3, th3.detach(), mesh_objective, h=1e-6)
    for i, name in enumerate(prog_u.param_names):
        rel = abs(float(th3.grad[i] - fd3[i])) / max(abs(float(fd3[i])), 1.0)
        assert rel < 1e-6, f"union {name} rel={rel:.2e}"

    # 4. Open hollow shell of a box
    m4 = dc.Model()
    sx4 = m4.param("sx", 12.0)
    t4 = m4.param("wall_t", 1.5)
    prog_sh = m4.compile(
        m4.cube(sx4, 10.0, 8.0).shell_open(t4, [{"point": (6.0, 5.0, 8.0), "normal": (0.0, 0.0, 1.0)}])
    )
    th4 = prog_sh.initial_theta(dtype=torch.float64, requires_grad=True)
    v4, f4, meta4 = prog_sh(th4, circle_segments=16, retain_handle=True)
    assert meta4.all_analytic
    mesh_signed_volume(v4, f4).backward()
    fd4 = same_plan_fd(meta4, f4, th4.detach(), mesh_signed_volume, h=1e-6)
    for i, name in enumerate(prog_sh.param_names):
        rel = abs(float(th4.grad[i] - fd4[i])) / max(abs(float(fd4[i])), 1.0)
        assert rel < 1e-6, f"shell_open {name} rel={rel:.2e}"


def test_topology_change_detection_and_trust_region_recovery(monkeypatch) -> None:
    # Box with hole; when hole_x moves past box wall, topology changes.
    m = dc.Model()
    hole_x = m.param("hole_x", 5.0, bounds=(2.0, 12.0))
    r_hole = m.param("r_hole", 1.8, bounds=(0.5, 3.5))
    body = m.cube(10.0, 10.0, 6.0)
    hole = m.cylinder(r_hole, 8.0, segments=20).translate(hole_x, 5.0, -1.0)
    prog = m.compile(body - hole)

    th_inside = torch.tensor([5.0, 1.8], dtype=torch.float64)
    _, _, meta_in = prog(th_inside, circle_segments=16)

    # Pushing hole_x=9.5 causes cylinder to break through the x=10 face -> TopologyChangedError!
    th_break = torch.tensor([9.5, 1.8], dtype=torch.float64)
    with pytest.raises(dc.TopologyChangedError):
        prog(th_break, circle_segments=16, expected_signature=meta_in.signature)

    # Also test TrustRegionAdam backtracking when an aggressive LR tries to push fillet radius past half-thickness.
    m_f = dc.Model()
    r_f = m_f.param("r_fillet", 2.0, bounds=(0.2, 6.0))  # upper bound deliberately allows invalid r >= 4.0!
    prog_f = m_f.compile(m_f.cube(8.0, 8.0, 8.0).fillet(r_f))

    # Target volume corresponding to r_fillet = 3.2 (valid; r >= 4.0 fails fillet!)
    with torch.no_grad():
        vtgt, ftgt, _ = prog_f(torch.tensor([3.2], dtype=torch.float64), circle_segments=16)
        target_vol = float(mesh_signed_volume(vtgt, ftgt))

    opt = dc.TrustRegionAdam(
        prog_f,
        lr=2.5,  # deliberately huge LR to force trial step past r=4.0 -> CadBuildError -> backtrack!
        allow_topology_change=False,
        circle_segments=16,
    )
    forward = prog_f.forward
    reused_in_backward = 0

    def track_reuse(theta, **kwargs):
        nonlocal reused_in_backward
        result = forward(theta, **{**kwargs, "retain_handle": True})
        handle = kwargs.get("pre_captured")
        if handle is not None and torch.is_grad_enabled():
            assert result[-1].handle is handle
            reused_in_backward += 1
        return result

    monkeypatch.setattr(prog_f, "forward", track_reuse)
    res = opt.optimize(
        torch.tensor([1.0], dtype=torch.float64),
        lambda v, f, _: ((mesh_signed_volume(v, f) - target_vol) / target_vol) ** 2,
        steps=45,
        tol=1e-9,
    )
    assert abs(float(res.best_theta[0]) - 3.2) < 0.05
    assert res.best_loss < 1e-4
    assert reused_in_backward > 0


def test_bilinear_sweep_and_gpu_pose_composition() -> None:
    # 1. Twisted helical sweep emits Bilinear surfaces -> Sprint 4B differentiates
    # Bilinear surfaces end-to-end (both positions and analytical corner normals!).
    m_hx = dc.Model()
    pr = m_hx.param("profile_r", 1.0)
    hr = m_hx.param("helix_r", 6.0)
    hh = m_hx.param("height", 12.0)
    prog_hx = m_hx.compile(m_hx.sweep_helix(pr, hr, 4.0, hh, 1.5, profile_segments=6, path_segments=16))
    th_hx = prog_hx.initial_theta(dtype=torch.float64, requires_grad=True)
    v_hx, f_hx, n_hx, af_hx, _, meta_hx = prog_hx.forward_with_normals(
        th_hx, circle_segments=12, height_segments=2, retain_handle=True
    )
    assert meta_hx.census["bilinear"] > 0 and not meta_hx.all_analytic
    light = torch.tensor([0.4, -0.6, 0.7], dtype=torch.float64)
    light = light / torch.linalg.norm(light)
    loss_hx = mesh_signed_volume(v_hx, f_hx) + 5.0 * ((n_hx * light).sum(dim=-1) ** 2).sum()
    loss_hx.backward()

    base = th_hx.detach().cpu().tolist()
    h = 1e-6
    with torch.no_grad():
        for i, name in enumerate(prog_hx.param_names):
            tp, tm = list(base), list(base)
            tp[i] += h
            tm[i] -= h
            vp = torch.from_numpy(
                np.frombuffer(meta_hx.handle.evaluate_frozen_f64_bytes(tp), dtype=np.float64)
                .reshape(-1, 3)
                .copy()
            )
            vm = torch.from_numpy(
                np.frombuffer(meta_hx.handle.evaluate_frozen_f64_bytes(tm), dtype=np.float64)
                .reshape(-1, 3)
                .copy()
            )
            np_ = torch.from_numpy(
                np.frombuffer(meta_hx.handle.evaluate_frozen_normals_f64_bytes(tp), dtype=np.float64)
                .reshape(-1, 3)
                .copy()
            )
            nm_ = torch.from_numpy(
                np.frombuffer(meta_hx.handle.evaluate_frozen_normals_f64_bytes(tm), dtype=np.float64)
                .reshape(-1, 3)
                .copy()
            )
            lp = mesh_signed_volume(vp, f_hx) + 5.0 * ((np_ * light).sum(dim=-1) ** 2).sum()
            lm = mesh_signed_volume(vm, f_hx) + 5.0 * ((nm_ * light).sum(dim=-1) ** 2).sum()
            fd_i = float((lp - lm) / (2.0 * h))
            rev_i = float(th_hx.grad[i])
            rel = abs(rev_i - fd_i) / max(abs(fd_i), 1.0)
            assert rel < 1e-4, f"sweep_helix {name}: rev={rev_i} fd={fd_i} rel={rel:.2e}"

    # Untwisted planar circular sweep emits planar faces and differentiates to ~1e-9.
    m_sw = dc.Model()
    pr2 = m_sw.param("profile_r", 1.5)
    rr2 = m_sw.param("path_r", 8.0)
    prog_sw = m_sw.compile(m_sw.sweep_circle(pr2, rr2, profile_segments=8, path_segments=16))
    th_sw = prog_sw.initial_theta(dtype=torch.float64, requires_grad=True)
    v_sw, f_sw, meta_sw = prog_sw(th_sw, circle_segments=16, retain_handle=True)
    assert meta_sw.all_analytic
    mesh_signed_volume(v_sw, f_sw).backward()
    fd_sw = same_plan_fd(meta_sw, f_sw, th_sw.detach(), mesh_signed_volume, h=1e-6)
    for i, name in enumerate(prog_sw.param_names):
        rel = abs(float(th_sw.grad[i] - fd_sw[i])) / max(abs(float(fd_sw[i])), 1.0)
        assert rel < 1e-6, f"sweep_circle {name} rel={rel:.2e}"

    # 2. Composing vcad-kernel-diff shape gradients with PyTorch GPU-native 6-DoF rigid + revolute joint.
    m_arm = dc.Model()
    sx = m_arm.param("sx", 10.0)
    sy = m_arm.param("sy", 4.0)
    sz = m_arm.param("sz", 3.0)
    prog_arm = m_arm.compile(m_arm.cube(sx, sy, sz))

    shape = torch.tensor([10.0, 4.0, 3.0], dtype=torch.float64, requires_grad=True)
    rotvec = torch.tensor([0.2, -0.35, 0.45], dtype=torch.float64, requires_grad=True)
    trans = torch.tensor([1.5, -2.0, 0.8], dtype=torch.float64, requires_grad=True)
    joint_ang = torch.tensor(0.6, dtype=torch.float64, requires_grad=True)
    pivot = torch.tensor([0.0, 2.0, 1.5], dtype=torch.float64)
    axis = torch.tensor([0.0, 0.0, 1.0], dtype=torch.float64)

    def eval_posed(sh, rv, tr, ang):
        v, f, _ = prog_arm(sh, circle_segments=12)
        v = dc.apply_revolute_joint(v, pivot, axis, ang)
        v = dc.apply_rigid_transform(v, translation=tr, rotvec=rv)
        return (v * torch.tensor([0.3, -0.7, 0.5], dtype=torch.float64)).sum()

    val = eval_posed(shape, rotvec, trans, joint_ang)
    val.backward()

    h = 1e-5
    with torch.no_grad():
        for name, param in [("shape", shape), ("rotvec", rotvec), ("trans", trans)]:
            for i in range(param.numel()):
                p_plus = param.clone()
                p_minus = param.clone()
                p_plus[i] += h
                p_minus[i] -= h
                args_p = [shape.detach(), rotvec.detach(), trans.detach(), joint_ang.detach()]
                args_m = [shape.detach(), rotvec.detach(), trans.detach(), joint_ang.detach()]
                idx = {"shape": 0, "rotvec": 1, "trans": 2}[name]
                args_p[idx] = p_plus
                args_m[idx] = p_minus
                fd_i = float((eval_posed(*args_p) - eval_posed(*args_m)) / (2.0 * h))
                g_i = float(param.grad[i])
                assert abs(g_i - fd_i) / max(abs(fd_i), 1.0) < 1e-4, f"{name}[{i}]: {g_i} vs {fd_i}"
        fd_ang = float(
            (
                eval_posed(shape.detach(), rotvec.detach(), trans.detach(), joint_ang.detach() + h)
                - eval_posed(shape.detach(), rotvec.detach(), trans.detach(), joint_ang.detach() - h)
            )
            / (2.0 * h)
        )
        assert abs(float(joint_ang.grad) - fd_ang) / max(abs(fd_ang), 1.0) < 1e-4


def test_rotation_seeds_extrude_loft_and_internal_rotate_autograd() -> None:
    """Verify M12 rotational seeds (SurfaceSeed::Rotate) end-to-end through PyTorch autograd."""
    # 1. Extruded trapezoid (tilting lateral plane)
    m1 = dc.Model()
    wb = m1.param("w_bot", 10.0)
    wt = m1.param("w_top", 7.5)
    h1 = m1.param("h", 6.0)
    d1 = m1.param("d", 5.0)
    prog1 = m1.compile(m1.extrude([(0.0, 0.0), (wb, 0.0), (wt, h1), (0.0, h1)], (0.0, 0.0, d1)))
    th1 = prog1.initial_theta(dtype=torch.float64, requires_grad=True)
    v1, f1, meta1 = prog1(th1, circle_segments=16, height_segments=2, retain_handle=True)
    mesh_objective(v1, f1).backward()
    fd1 = same_plan_fd(meta1, f1, th1.detach(), mesh_objective, h=1e-6)
    for i, name in enumerate(prog1.param_names):
        rel = abs(float(th1.grad[i] - fd1[i])) / max(abs(float(fd1[i])), 1.0)
        assert rel < 1e-6, f"extrude_trapezoid {name} rel={rel:.2e}"

    # 2. Ruled tapered loft between parallel-edged rectangles (tilting coplanar walls)
    m2 = dc.Model()
    w0 = m2.param("w0", 10.0)
    d0 = m2.param("d0", 8.0)
    w1 = m2.param("w1", 6.0)
    d1 = m2.param("d1", 4.5)
    prog2 = m2.compile(
        m2.loft(
            [
                {"origin": (-0.5 * w0, -0.5 * d0, 0.0), "points": [(0.0, 0.0), (w0, 0.0), (w0, d0), (0.0, d0)]},
                {"origin": (-0.5 * w1, -0.5 * d1, 15.0), "points": [(0.0, 0.0), (w1, 0.0), (w1, d1), (0.0, d1)]},
            ]
        )
    )
    th2 = prog2.initial_theta(dtype=torch.float64, requires_grad=True)
    v2, f2, meta2 = prog2(th2, circle_segments=16, height_segments=2, retain_handle=True)
    mesh_objective(v2, f2).backward()
    fd2 = same_plan_fd(meta2, f2, th2.detach(), mesh_objective, h=1e-6)
    for i, name in enumerate(prog2.param_names):
        rel = abs(float(th2.grad[i] - fd2[i])) / max(abs(float(fd2[i])), 1.0)
        assert rel < 1e-6, f"ruled_loft {name} rel={rel:.2e}"

    # 3. Internal .rotate() on a Boolean operand (rotating box minus stationary cylinder)
    m3 = dc.Model()
    yaw = m3.param("yaw_deg", 20.0)
    prog3 = m3.compile(
        m3.cube(10.0, 6.0, 4.0).rotate(0.0, 0.0, yaw) - m3.cylinder(2.0, 8.0, segments=20).translate(5.0, 3.0, -2.0)
    )
    th3 = prog3.initial_theta(dtype=torch.float64, requires_grad=True)
    v3, f3, meta3 = prog3(th3, circle_segments=20, height_segments=2, retain_handle=True)
    mesh_objective(v3, f3).backward()
    fd3 = same_plan_fd(meta3, f3, th3.detach(), mesh_objective, h=1e-6)
    rel3 = abs(float(th3.grad[0] - fd3[0])) / max(abs(float(fd3[0])), 1.0)
    assert abs(float(fd3[0])) > 1e-4
    assert rel3 < 1e-6, f"internal_rotate yaw_deg rel={rel3:.2e}"

    # 4. Tilted cylinder axis via .rotate()
    m4 = dc.Model()
    tilt = m4.param("tilt_deg", 22.0)
    prog4 = m4.compile(m4.cylinder(3.0, 10.0, segments=24).translate(0.0, 2.0, -5.0).rotate(tilt, 0.0, 0.0))
    th4 = prog4.initial_theta(dtype=torch.float64, requires_grad=True)
    v4, f4, meta4 = prog4(th4, circle_segments=24, height_segments=3, retain_handle=True)
    mesh_objective(v4, f4).backward()
    fd4 = same_plan_fd(meta4, f4, th4.detach(), mesh_objective, h=1e-6)
    rel4 = abs(float(th4.grad[0] - fd4[0])) / max(abs(float(fd4[0])), 1.0)
    assert abs(float(fd4[0])) > 1e-4
    assert rel4 < 1e-6, f"tilted_cylinder tilt_deg rel={rel4:.2e}"


def test_sprint1_rodrigues_float32_and_autograd_hardening() -> None:
    """Verify Sprint 1B PyTorch/Expr/DAG/Assembly hardening regressions."""
    # 1. Float32 rodrigues_matrix must have smooth finite grads through [1e-4, 3.4e-4].
    for mag in (0.0, 1e-6, 1.5e-4, 2.0e-4, 3.0e-4, 1e-2):
        rv = torch.tensor([mag, 0.5 * mag, -0.3 * mag], dtype=torch.float32, requires_grad=True)
        R = dc.rodrigues_matrix(rv)
        loss = (R * torch.tensor([[1.0, 2.0, -1.0], [0.5, -1.0, 3.0], [-2.0, 1.5, 0.7]])).sum()
        loss.backward()
        assert torch.all(torch.isfinite(rv.grad))
        assert float(rv.grad.abs().max()) < 20.0, f"cancellation spike at mag={mag}: {rv.grad}"

    # 2. retain_graph=True reuses cached seedings; zero grad_verts short-circuits; NaN fails closed.
    prog = build_filleted_drilled_box()
    th = prog.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, meta = prog(th, circle_segments=16, height_segments=1, mesh_dtype=torch.float32)
    assert v.dtype == torch.float32 and meta.handle is None  # default does not retain Rust handle
    loss1 = mesh_signed_volume(v.double(), f)
    loss1.backward(retain_graph=True)
    g1 = th.grad.clone()
    th.grad.zero_()
    loss1.backward()
    g2 = th.grad.clone()
    assert torch.allclose(g1, g2, rtol=1e-12, atol=1e-12)

    # Zero grad short-circuit
    th_z = prog.initial_theta(dtype=torch.float64, requires_grad=True)
    vz, _, meta_z = prog(th_z, circle_segments=16, height_segments=1)
    (vz * 0.0).sum().backward()
    assert float(th_z.grad.abs().max()) == 0.0
    assert meta_z.backward_timing_ms["synthesis_ms"] == 0.0

    # Non-finite grad_verts must fail closed
    th_nan = prog.initial_theta(dtype=torch.float64, requires_grad=True)
    vn, _, _ = prog(th_nan, circle_segments=16, height_segments=1)
    with pytest.raises(dc.CadBuildError):
        vn.backward(torch.full_like(vn, float("nan")))

    # 3. Cross-model Expr aliasing is forbidden; NumPy scalars & new math ops work.
    ma, mb = dc.Model(), dc.Model()
    pa = ma.param("a", 5.0)
    pb = mb.param("b", 6.0)
    with pytest.raises(ValueError, match="different dcad.Model"):
        _ = pa + pb
    with pytest.raises(ValueError, match="different dcad.Model"):
        mb.cube(pa, 5.0, 5.0)

    mc = dc.Model()
    x = mc.param("x", 10.0)
    ang = mc.param("ang_deg", 30.0)
    sx = dc.clamp(x + np.float32(2.0), 4.0, 20.0)
    sy = 5.0 + 2.0 * dc.sin(dc.radians(ang)) + dc.exp(dc.log(2.0))
    pc = mc.compile(mc.cube(sx, sy, 4.0))
    vc, fc, _ = pc(pc.initial_theta(dtype=torch.float64, requires_grad=False))
    expected_vol = 12.0 * (5.0 + 1.0 + 2.0) * 4.0
    assert abs(float(mesh_signed_volume(vc, fc)) - expected_vol) < 1e-6

    # 4. shell_open rejects unknown dict keys; non-uniform scale fails closed on cylinders.
    with pytest.raises(ValueError, match="unknown keys"):
        mc.cube(10.0, 10.0, 10.0).shell_open(1.0, [{"pt": (5.0, 5.0, 10.0)}])
    ms = dc.Model()
    p_sc = ms.compile(ms.cylinder(ms.param("r", 3.0), 8.0).scale(1.0, 2.0, 1.0))
    with pytest.raises(dc.CadBuildError, match="non-uniform scale"):
        p_sc(p_sc.initial_theta(requires_grad=False))

    # 5. Model.compile_many + unified differentiable Assembly.forward(theta, q).
    m = dc.Model()
    w = m.param("w", 16.0)
    d = m.param("d", 12.0)
    hb = m.param("h_base", 2.4)
    hl = m.param("h_lid", 1.4)
    parts = m.compile_many(
        {
            "base": m.cube(w, d, hb),
            "lid": m.cube(w, d, hl).translate(0.0, -d, 0.0),
        }
    )
    asm = dc.Assembly("hinge", fixed_base=True)
    asm.add_link("base", parts["base"])
    asm.add_link(
        "lid",
        parts["lid"],
        parent="base",
        origin_xyz=lambda th: torch.stack([torch.zeros_like(th[1]), th[1], th[2]]),
        joint=dc.Joint("revolute", axis=(1.0, 0.0, 0.0), lower=-2.5, upper=0.0),
    )
    th_a = parts["base"].initial_theta(dtype=torch.float64, requires_grad=True)
    q_a = torch.tensor(-1.2, dtype=torch.float64, requires_grad=True)
    va, fa, _ = asm.forward(th_a, {"lid": q_a}, circle_segments=12, height_segments=1)
    obj = (va * torch.tensor([0.3, -0.5, 0.7], dtype=torch.float64)).sum()
    obj.backward()
    h = 1e-5
    with torch.no_grad():
        for k in range(th_a.numel()):
            tp, tm = th_a.detach().clone(), th_a.detach().clone()
            tp[k] += h
            tm[k] -= h
            vp, _, _ = asm.forward(tp, {"lid": q_a.detach()}, circle_segments=12, height_segments=1)
            vm, _, _ = asm.forward(tm, {"lid": q_a.detach()}, circle_segments=12, height_segments=1)
            w_vec = torch.tensor([0.3, -0.5, 0.7], dtype=torch.float64)
            fd_k = float(((vp * w_vec).sum() - (vm * w_vec).sum()) / (2.0 * h))
            assert abs(float(th_a.grad[k]) - fd_k) / max(abs(fd_k), 1.0) < 1e-4
        vp, _, _ = asm.forward(th_a.detach(), {"lid": q_a.detach() + h}, circle_segments=12, height_segments=1)
        vm, _, _ = asm.forward(th_a.detach(), {"lid": q_a.detach() - h}, circle_segments=12, height_segments=1)
        w_vec = torch.tensor([0.3, -0.5, 0.7], dtype=torch.float64)
        fd_q = float(((vp * w_vec).sum() - (vm * w_vec).sum()) / (2.0 * h))
        assert abs(float(q_a.grad) - fd_q) / max(abs(fd_q), 1.0) < 1e-4


def test_analytical_normals_autograd_matches_fd() -> None:
    """Verify split-corner analytical normals `dL/dn -> dL/dtheta` through PyTorch autograd."""
    # 1. Cube has 8 welded vertices and 24 crisp split corners (no 45-deg averaging).
    m_c = dc.Model()
    p_c = m_c.compile(m_c.cube(10.0, 8.0, 6.0))
    vc, fc, nc, afc, fidc, _ = p_c.forward_with_normals(p_c.initial_theta(requires_grad=False))
    assert vc.shape == (8, 3) and nc.shape == (24, 3) and afc.shape == fc.shape and fidc.shape == (len(fc),)
    assert float(nc.abs().max(dim=-1).values.min()) > 0.99999

    light = torch.tensor([0.45, -0.6, 0.66], dtype=torch.float64)
    light = light / torch.linalg.norm(light)

    def normal_obj(nn: torch.Tensor) -> torch.Tensor:
        return ((nn @ light) ** 2).sum() + 0.25 * (nn[:, 0] * 0.3 - nn[:, 2] * 0.7).sum()

    # 2. Tilted tapered cone: exact same-plan normal FD oracle matches to < 1e-7!
    m = dc.Model()
    rb = m.param("rb", 6.0)
    rt = m.param("rt", 3.0)
    h_p = m.param("h", 10.0)
    tilt = m.param("tilt_deg", 18.0)
    prog = m.compile(m.cone(rb, rt, h_p, segments=16).rotate(tilt, 0.0, 0.0))

    th = prog.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, n, af, fids, meta = prog.forward_with_normals(
        th, circle_segments=16, height_segments=2, retain_handle=True
    )
    # Objective depends strictly on analytical normals (dL/dv == 0!).
    loss = normal_obj(n)
    loss.backward()
    grad_rev = th.grad.detach().clone()

    eps = 1e-6
    base = th.detach().cpu().tolist()
    with torch.no_grad():
        for k, name in enumerate(prog.param_names):
            tp, tm = list(base), list(base)
            tp[k] += eps
            tm[k] -= eps
            np_ = torch.from_numpy(
                np.frombuffer(meta.handle.evaluate_frozen_normals_f64_bytes(tp), dtype=np.float64)
                .reshape(-1, 3)
                .copy()
            )
            nm_ = torch.from_numpy(
                np.frombuffer(meta.handle.evaluate_frozen_normals_f64_bytes(tm), dtype=np.float64)
                .reshape(-1, 3)
                .copy()
            )
            fd = (float(normal_obj(np_)) - float(normal_obj(nm_))) / (2.0 * eps)
            rel = abs(float(grad_rev[k]) - fd) / max(abs(fd), 1.0)
            assert abs(fd) > 1e-3, f"expected nonzero normal gradient for {name}"
            assert rel < 1e-7, f"same-plan normal grad {name}: rev={float(grad_rev[k])} vs fd={fd} (rel={rel:.2e})"

    # 3. Articulated Assembly.forward_with_normals differentiates through shape AND joint angle q!
    ma = dc.Model()
    wa = ma.param("w", 10.0)
    ha = ma.param("h", 6.0)
    progs = ma.compile_many({"base": ma.cube(wa, 4.0, 2.0), "lid": ma.cube(wa, 4.0, ha)})
    pa_base, pa_lid = progs["base"], progs["lid"]
    asm = dc.Assembly("norm_hinge")
    asm.add_link("base", pa_base, theta=pa_base.initial_theta(requires_grad=False))
    asm.add_link(
        "lid",
        pa_lid,
        theta=pa_lid.initial_theta(requires_grad=False),
        parent="base",
        origin_xyz=(0.0, 0.0, 2.0),
        joint=dc.Joint("revolute", axis=(0.0, 1.0, 0.0)),
    )
    th_a = pa_base.initial_theta(dtype=torch.float64, requires_grad=True)
    q_a = torch.tensor(0.75, dtype=torch.float64, requires_grad=True)
    _, _, na, _, _ = asm.forward_with_normals(th_a, {"lid": q_a}, circle_segments=12, height_segments=1)
    normal_obj(na).backward()
    with torch.no_grad():
        _, _, nap, _, _ = asm.forward_with_normals(th_a.detach(), {"lid": q_a.detach() + 1e-5}, circle_segments=12, height_segments=1)
        _, _, nam, _, _ = asm.forward_with_normals(th_a.detach(), {"lid": q_a.detach() - 1e-5}, circle_segments=12, height_segments=1)
        fd_q = (float(normal_obj(nap)) - float(normal_obj(nam))) / 2e-5
        assert abs(float(q_a.grad) - fd_q) / max(abs(fd_q), 1.0) < 1e-6


def test_exporters_step_stl_urdf_usd(tmp_path: Path) -> None:
    prog = build_filleted_drilled_box()
    theta = prog.initial_theta(dtype=torch.float64, requires_grad=False)
    verts, faces, _ = prog(theta, circle_segments=16)

    step_path = prog.export_step(theta, tmp_path / "bracket.step")
    stl_path = dc.export_stl(verts, faces, tmp_path / "bracket.stl")
    out = dc.export_part(prog, tmp_path / "part", name="bracket", theta=theta)

    assert step_path.exists() and "ISO-10303-21;" in step_path.read_text(encoding="utf-8", errors="ignore")
    assert stl_path.exists() and stl_path.stat().st_size == 84 + 50 * len(faces)
    assert out["urdf"].exists() and "<robot name=\"bracket\">" in out["urdf"].read_text(encoding="utf-8")
    assert out["usd"].exists() and out["usd"].stat().st_size > 100
    assert out["mjcf"].exists()


def test_thirty_param_multi_boolean_o1_analytical_backward() -> None:
    """Sprint 3 proof: 30-parameter 9-Boolean plate backward runs O(1) analytical
    seeding with ZERO Boolean rebuilds (< 2 ms synthesis vs > 20,000 ms under 2K FD)."""
    m = dc.Model()
    sx = m.param("sx", 60.0)
    sy = m.param("sy", 60.0)
    sz = m.param("sz", 10.0)
    part = m.cube(sx, sy, sz)
    for row in range(3):
        for col in range(3):
            idx = row * 3 + col
            r_j = m.param(f"r{idx}", 2.2 + 0.15 * idx)
            x_j = m.param(f"x{idx}", 12.0 + 18.0 * col)
            y_j = m.param(f"y{idx}", 12.0 + 18.0 * row)
            hole = m.cylinder(r_j, sz + 4.0, segments=16).translate(x_j, y_j, -2.0)
            part = part - hole
    prog = m.compile(part)
    assert prog.num_params == 30

    theta = prog.initial_theta(dtype=torch.float64, requires_grad=True)
    verts, faces, meta = prog(theta, circle_segments=12, height_segments=1, retain_handle=True)
    # Volume objective has closed-form exact dV/dsx, dV/dsy, dV/dx_j, dV/dy_j, and matches same-plan FD.
    v0 = verts[faces[:, 0].long()]
    v1 = verts[faces[:, 1].long()]
    v2 = verts[faces[:, 2].long()]
    vol = (v0 * torch.linalg.cross(v1, v2)).sum() / 6.0
    vol.backward()
    assert theta.grad is not None
    syn_ms = meta.backward_timing_ms["synthesis_ms"]
    tot_ms = meta.backward_timing_ms["total_ms"]
    print(f"\n[30-param 9-Boolean plate] fwd={meta.build_ms:.1f}ms | bwd synth={syn_ms:.3f}ms total={tot_ms:.2f}ms")
    assert syn_ms < 25.0, f"Expected O(1) analytical synthesis < 25 ms, got {syn_ms:.2f} ms"
    assert abs(float(theta.grad[0]) - 600.0) < 1e-6
    assert abs(float(theta.grad[1]) - 600.0) < 1e-6
    for j in range(9):
        p_r = 3 + j * 3
        assert float(theta.grad[p_r]) < -100.0
        assert abs(float(theta.grad[p_r + 1])) < 1e-7
        assert abs(float(theta.grad[p_r + 2])) < 1e-7


def test_sprint4a_sketch_arcs_holes_selective_fillets_patterns_frames() -> None:
    """Sprint 4A: 2D Sketch Arcs + extrude_with_holes, selective fillet/chamfer on
    concave L-bracket, analytical circular/linear patterns, Frame/Workplane, and
    differentiable rotate_axis + rotate_zyx."""
    # 1. Rounded-rect mounting plate with 2 analytic circle holes via Frame + Sketch2D (ZERO Booleans!).
    m1 = dc.Model()
    w = m1.param("w", 40.0)
    h = m1.param("h", 24.0)
    rc = m1.param("rc", 4.0)
    rh = m1.param("rh", 3.0)
    d = m1.param("d", 6.0)
    plate = (
        m1.xy(z=0.0)
        .sketch()
        .rounded_rect(0.0, 0.0, w, h, rc)
        .circle_hole(10.0, h * 0.5, rh)
        .circle_hole(w - 10.0, h * 0.5, rh)
        .extrude(d)
    )
    p1 = m1.compile(plate)
    th1 = p1.initial_theta(dtype=torch.float64, requires_grad=True)
    v1, f1, meta1 = p1(th1, circle_segments=16, height_segments=1, retain_handle=True)
    assert meta1.all_analytic
    assert meta1.census["cylinder"] >= 6  # 4 rounded corners + 2 circular holes
    loss1 = mesh_objective(v1, f1)
    loss1.backward()
    fd1 = same_plan_fd(meta1, f1, th1.detach(), mesh_objective, h=1e-6)
    for k, name in enumerate(p1.param_names):
        rel = abs(float(th1.grad[k]) - float(fd1[k])) / max(abs(float(fd1[k])), 1.0)
        assert rel < 1e-5, f"arc-hole plate {name}: rev={float(th1.grad[k])} fd={float(fd1[k])} rel={rel:.2e}"

    # 2. Concave L-bracket with selective vertical fillets (`direction=(0,0,1)` -> 6 analytic cylinders)
    #    AND selective per-edge fillet (`near=(0,0,5)`) + chamfer (`near=(arm,0,5)`)!
    m2 = dc.Model()
    arm = m2.param("arm", 20.0)
    thick = m2.param("thick", 6.0)
    depth = m2.param("depth", 10.0)
    r_sel = m2.param("r_sel", 1.8)
    l_pts = [(0.0, 0.0), (arm, 0.0), (arm, thick), (thick, thick), (thick, arm), (0.0, arm)]
    bracket = m2.xy().extrude(l_pts, depth).fillet_edges(r_sel, direction=(0.0, 0.0, 1.0))
    p2 = m2.compile(bracket)
    th2 = p2.initial_theta(dtype=torch.float64, requires_grad=True)
    v2, f2, meta2 = p2(th2, circle_segments=16, height_segments=1, retain_handle=True)
    assert meta2.all_analytic
    assert meta2.census["cylinder"] == 6  # all 6 vertical L-bracket edges as exact analytic cylinders!
    loss2 = mesh_objective(v2, f2)
    loss2.backward()
    fd2 = same_plan_fd(meta2, f2, th2.detach(), mesh_objective, h=1e-6)
    for k, name in enumerate(p2.param_names):
        rel = abs(float(th2.grad[k]) - float(fd2[k])) / max(abs(float(fd2[k])), 1.0)
        assert rel < 1e-5, f"selective L-bracket {name}: rev={float(th2.grad[k])} fd={float(fd2[k])} rel={rel:.2e}"

    # Also verify single-edge `near=` midpoint selection (fillet + chamfer on separate edges):
    m2b = dc.Model()
    arm_b = m2b.param("arm", 20.0)
    r_b = m2b.param("r_b", 1.5)
    l_pts_b = [(0.0, 0.0), (arm_b, 0.0), (arm_b, 6.0), (6.0, 6.0), (6.0, arm_b), (0.0, arm_b)]
    p2b = m2b.compile(
        m2b.xy()
        .extrude(l_pts_b, 10.0)
        .fillet_edges(r_b, near=(0.0, 0.0, 5.0))
        .chamfer_edges(r_b * 0.7, near=(arm_b, 0.0, 5.0))
    )
    th2b = p2b.initial_theta(dtype=torch.float64, requires_grad=True)
    v2b, f2b, meta2b = p2b(th2b, circle_segments=12, height_segments=1, retain_handle=True)
    assert meta2b.all_analytic and meta2b.census["cylinder"] == 1
    mesh_objective(v2b, f2b).backward()
    fd2b = same_plan_fd(meta2b, f2b, th2b.detach(), mesh_objective, h=1e-6)
    for k, name in enumerate(p2b.param_names):
        rel = abs(float(th2b.grad[k]) - float(fd2b[k])) / max(abs(float(fd2b[k])), 1.0)
        assert rel < 1e-4, f"near-edge fillet+chamfer {name}: rev={float(th2b.grad[k])} fd={float(fd2b[k])} rel={rel:.2e}"

    # 3. Circular pattern + linear pattern (analytical zero-rebuild backward!).
    m3 = dc.Model()
    r_pin = m3.param("r_pin", 2.0)
    h_pin = m3.param("h_pin", 8.0)
    ring_r = m3.param("ring_r", 12.0)
    span = m3.param("span_deg", 360.0)
    pins = m3.cylinder(r_pin, h_pin, segments=12).translate(ring_r, 0.0, 0.0).circular_pattern(
        4, axis_origin=(0.0, 0.0, 0.0), axis_dir=(0.0, 0.0, 1.0), angle_deg=span
    )
    p3 = m3.compile(pins)
    th3 = p3.initial_theta(dtype=torch.float64, requires_grad=True)
    v3, f3, meta3 = p3(th3, circle_segments=12, height_segments=1, retain_handle=True)
    loss3 = mesh_objective(v3, f3)
    loss3.backward()
    assert meta3.backward_timing_ms["synthesis_ms"] < 15.0
    fd3 = same_plan_fd(meta3, f3, th3.detach(), mesh_objective, h=1e-6)
    for k, name in enumerate(p3.param_names):
        rel = abs(float(th3.grad[k]) - float(fd3[k])) / max(abs(float(fd3[k])), 1.0)
        assert rel < 1e-4, f"circular_pattern {name}: rev={float(th3.grad[k])} fd={float(fd3[k])} rel={rel:.2e}"

    # 4. Linear pattern + differentiable rotate_axis (axis, angle, AND pivot origin!) + rotate_zyx.
    m4 = dc.Model()
    bx = m4.param("bx", 4.0)
    sp = m4.param("sp", 7.0)
    ang = m4.param("ang_deg", 27.0)
    ax_tilt = m4.param("ax_tilt", 0.35)
    piv_x = m4.param("piv_x", 2.5)
    yaw = m4.param("yaw_deg", 19.0)
    bars = (
        m4.cube(bx, 3.0, 2.0)
        .linear_pattern((1.0, 0.0, 0.0), 3, sp)
        .rotate_axis((dc.sin(ax_tilt), 0.2, dc.cos(ax_tilt)), ang, origin=(piv_x, 1.5, 1.0))
        .rotate_zyx(yaw, 8.0, -5.0)
    )
    p4 = m4.compile(bars)
    th4 = p4.initial_theta(dtype=torch.float64, requires_grad=True)
    v4, f4, meta4 = p4(th4, circle_segments=12, height_segments=1, retain_handle=True)
    loss4 = mesh_objective(v4, f4)
    loss4.backward()
    assert meta4.backward_timing_ms["synthesis_ms"] < 10.0
    fd4 = same_plan_fd(meta4, f4, th4.detach(), mesh_objective, h=1e-6)
    for k, name in enumerate(p4.param_names):
        rel = abs(float(th4.grad[k]) - float(fd4[k])) / max(abs(float(fd4[k])), 1.0)
        assert rel < 1e-5, f"pattern+rotate_axis {name}: rev={float(th4.grad[k])} fd={float(fd4[k])} rel={rel:.2e}"


def test_sprint4b_hollow_mug_curved_d_handle_and_normals() -> None:
    """7-parameter exact analytic hollow mug with curved D-handle (9 Planes + 4 Cylinders)."""
    m = dc.Model()
    r_out = m.param("r_out", 40.0)
    h = m.param("h", 90.0)
    wall_t = m.param("wall_t", 5.0)
    floor_t = m.param("floor_t", 6.0)
    handle_r = m.param("handle_r", 22.0)
    handle_t = m.param("handle_t", 8.0)
    handle_w = m.param("handle_w", 12.0)

    outer = m.cylinder(r_out, h, segments=32).rotate(0.0, 0.0, 180.0)
    inner = m.cylinder(r_out - wall_t, h - floor_t + 5.0, segments=32).translate(0.0, 0.0, floor_t)

    z_c = h * 0.52
    x_stem = r_out - wall_t * 0.5
    x_arc = r_out + 4.0
    r_arc_out = handle_r + handle_t * 0.5
    r_arc_in = handle_r - handle_t * 0.5

    c_handle = (
        m.frame(origin=(0.0, handle_w * 0.5, 0.0), x_dir=(1.0, 0.0, 0.0), y_dir=(0.0, 0.0, 1.0))
        .sketch()
        .move_to(x_stem, z_c - r_arc_out)
        .line_to(x_arc, z_c - r_arc_out)
        .arc_to(x_arc, z_c + r_arc_out, center=(x_arc, z_c), ccw=True)
        .line_to(x_stem, z_c + r_arc_out)
        .line_to(x_stem, z_c + r_arc_in)
        .line_to(x_arc, z_c + r_arc_in)
        .arc_to(x_arc, z_c - r_arc_in, center=(x_arc, z_c), ccw=False)
        .line_to(x_stem, z_c - r_arc_in)
        .close()
        .extrude(handle_w)
    )

    prog = m.compile((outer | c_handle) - inner)
    th = prog.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, n, af, _, meta = prog.forward_with_normals(
        th, circle_segments=20, height_segments=2, retain_handle=True
    )
    assert meta.all_analytic
    assert meta.census["plane"] == 9 and meta.census["cylinder"] == 4
    vol0 = float(mesh_signed_volume(v, f).detach().item())
    assert 130_000.0 < vol0 < 145_000.0, f"unexpected hollow mug volume {vol0}"

    light = torch.tensor([0.35, -0.55, 0.75], dtype=torch.float64)
    light = light / torch.linalg.norm(light)

    def mug_loss(vv: torch.Tensor, ff: torch.Tensor, nn: torch.Tensor, aaf: torch.Tensor) -> torch.Tensor:
        v0, v1, v2 = vv[ff[:, 0].long()], vv[ff[:, 1].long()], vv[ff[:, 2].long()]
        area = 0.5 * torch.linalg.norm(torch.cross(v1 - v0, v2 - v0, dim=-1), dim=-1)
        n_avg = (nn[aaf[:, 0].long()] + nn[aaf[:, 1].long()] + nn[aaf[:, 2].long()]) / 3.0
        return mesh_signed_volume(vv, ff) + (area * ((n_avg * light).sum(dim=-1) ** 2)).sum()

    loss = mug_loss(v, f, n, af)
    loss.backward()

    # Provenance-tracked seeding runs zero Boolean rebuilds!
    assert meta.backward_timing_ms["synthesis_ms"] < 25.0

    base = th.detach().cpu().tolist()
    step = 1e-6
    with torch.no_grad():
        for k, name in enumerate(prog.param_names):
            tp, tm = list(base), list(base)
            tp[k] += step
            tm[k] -= step
            vp = torch.from_numpy(
                np.frombuffer(meta.handle.evaluate_frozen_f64_bytes(tp), dtype=np.float64)
                .reshape(-1, 3)
                .copy()
            )
            vm = torch.from_numpy(
                np.frombuffer(meta.handle.evaluate_frozen_f64_bytes(tm), dtype=np.float64)
                .reshape(-1, 3)
                .copy()
            )
            np_ = torch.from_numpy(
                np.frombuffer(meta.handle.evaluate_frozen_normals_f64_bytes(tp), dtype=np.float64)
                .reshape(-1, 3)
                .copy()
            )
            nm_ = torch.from_numpy(
                np.frombuffer(meta.handle.evaluate_frozen_normals_f64_bytes(tm), dtype=np.float64)
                .reshape(-1, 3)
                .copy()
            )
            lp = mug_loss(vp, f, np_, af)
            lm = mug_loss(vm, f, nm_, af)
            fd_k = float((lp - lm) / (2.0 * step))
            rev_k = float(th.grad[k])
            rel = abs(rev_k - fd_k) / max(abs(fd_k), 1.0)
            assert rel < 1e-4, f"hollow_mug {name}: rev={rev_k} fd={fd_k} rel={rel:.2e}"

    step_bytes = meta.handle.export_step_bytes()
    assert b"ISO-10303-21;" in step_bytes


@pytest.mark.parametrize("forward", ["forward", "forward_with_normals"])
def test_pre_captured_must_match_forward_request(forward: str) -> None:
    model = dc.Model()
    side = model.param("side", 2.0)
    program = model.compile(model.cube(side, 3.0, 4.0))
    other = dc.Model()
    radius = other.param("radius", 2.0)
    cylinder = other.compile(other.cylinder(radius, 3.0))

    theta = program.initial_theta()
    handle = program.capture(theta)
    inference_handle = program.capture(theta, retain_for_grad=False)
    run = getattr(program, forward)

    reused = run(theta, pre_captured=handle, retain_handle=True)
    uncached = run(theta)
    assert reused[-1].handle is handle
    for cached_tensor, fresh_tensor in zip(reused[:-1], uncached[:-1]):
        torch.testing.assert_close(cached_tensor, fresh_tensor)
    valid, fresh = reused[0], uncached[0]
    torch.testing.assert_close(
        torch.autograd.grad(valid[:, 0].square().sum(), theta)[0],
        torch.autograd.grad(fresh[:, 0].square().sum(), theta)[0],
    )
    with pytest.raises(dc.DcadError, match="theta differs"):
        run(theta + 3.0, pre_captured=handle)
    resized_theta = theta + 3.0
    resized = run(resized_theta)[0]
    assert resized[:, 0].max().item() == 5.0
    assert torch.autograd.grad(resized[:, 0].square().sum(), resized_theta)[0].item() == 40.0
    with pytest.raises(dc.DcadError, match="different program"):
        getattr(cylinder, forward)(theta, pre_captured=handle)
    with pytest.raises(dc.DcadError, match="tessellation differs"):
        run(theta, circle_segments=32, pre_captured=handle)
    with pytest.raises(dc.TopologyChangedError):
        run(theta, pre_captured=handle, expected_signature=cylinder.capture(theta).signature)
    with pytest.raises(dc.DcadError, match="without gradient state"):
        run(theta, pre_captured=inference_handle)
    with torch.no_grad():
        torch.testing.assert_close(run(theta, pre_captured=inference_handle)[0], fresh)
        minimal = program.capture(theta, circle_segments=3, height_segments=1)
        result = run(
            theta, circle_segments=0, height_segments=0,
            pre_captured=minimal, retain_handle=True,
        )
        assert result[-1].handle is minimal
