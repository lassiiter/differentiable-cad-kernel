"""Live RTX GPU nvdiffrast.backward() multi-view inverse CAD rendering benchmarks."""

from __future__ import annotations

import math
import time

import pytest
import torch

import vcad_torch as vt

try:
    import nvdiffrast.torch as dr  # type: ignore[import-not-found]

    HAS_NVDIFFRAST = torch.cuda.is_available()
except Exception:
    dr = None
    HAS_NVDIFFRAST = False


pytestmark = pytest.mark.skipif(not HAS_NVDIFFRAST, reason="CUDA + nvdiffrast required")


def look_at_mvp(
    eye: torch.Tensor,
    target: torch.Tensor,
    up: torch.Tensor,
    fov_y_deg: float = 40.0,
    near: float = 1.0,
    far: float = 500.0,
) -> torch.Tensor:
    """OpenGL-style clip-space projection * view matrix (4x4)."""
    device, dtype = eye.device, eye.dtype
    z_axis = torch.nn.functional.normalize(eye - target, dim=-1)
    x_axis = torch.nn.functional.normalize(torch.cross(up, z_axis, dim=-1), dim=-1)
    y_axis = torch.cross(z_axis, x_axis, dim=-1)

    view = torch.eye(4, device=device, dtype=dtype)
    view[0, :3] = x_axis
    view[1, :3] = y_axis
    view[2, :3] = z_axis
    view[0, 3] = -torch.dot(x_axis, eye)
    view[1, 3] = -torch.dot(y_axis, eye)
    view[2, 3] = -torch.dot(z_axis, eye)

    f = 1.0 / math.tan(math.radians(fov_y_deg) * 0.5)
    proj = torch.zeros((4, 4), device=device, dtype=dtype)
    proj[0, 0] = f
    proj[1, 1] = f
    proj[2, 2] = (far + near) / (near - far)
    proj[2, 3] = (2.0 * far * near) / (near - far)
    proj[3, 2] = -1.0
    return proj @ view


def make_camera_ring(
    center: tuple[float, float, float],
    radius: float,
    elev_azim_deg: list[tuple[float, float]],
    device: torch.device,
) -> torch.Tensor:
    tgt = torch.tensor(center, device=device, dtype=torch.float32)
    mvps = []
    for elev, azim in elev_azim_deg:
        e = math.radians(elev)
        a = math.radians(azim)
        eye = tgt + radius * torch.tensor(
            [math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), math.sin(e)],
            device=device,
            dtype=torch.float32,
        )
        up = torch.tensor([0.0, 0.0, 1.0], device=device, dtype=torch.float32)
        if abs(elev) > 85.0:
            up = torch.tensor([0.0, 1.0, 0.0], device=device, dtype=torch.float32)
        mvps.append(look_at_mvp(eye, tgt, up, fov_y_deg=38.0, near=0.5, far=radius * 6.0))
    return torch.stack(mvps, dim=0)  # (V, 4, 4)


def render_silhouettes(
    glctx: "dr.RasterizeCudaContext",
    verts: torch.Tensor,
    faces: torch.Tensor,
    mvps: torch.Tensor,
    resolution: int = 256,
) -> torch.Tensor:
    """Differentiably render antialiased multi-view silhouettes `(V, H, W, 1)`."""
    n_verts = verts.shape[0]
    ones = torch.ones((n_verts, 1), device=verts.device, dtype=verts.dtype)
    v_h = torch.cat([verts, ones], dim=-1)  # (N, 4)
    pos_clip = torch.einsum("vij,nj->vni", mvps, v_h).contiguous()  # (V, N, 4)

    rast, _ = dr.rasterize(glctx, pos_clip, faces.contiguous(), resolution=[resolution, resolution])
    mask = (rast[..., 3:4] > 0).to(verts.dtype)
    sil = dr.antialias(mask, rast, pos_clip, faces.contiguous())
    return sil


def compute_iou(pred: torch.Tensor, target: torch.Tensor) -> float:
    p = pred.detach() > 0.5
    t = target.detach() > 0.5
    inter = (p & t).sum().item()
    union = (p | t).sum().item()
    return float(inter / max(union, 1))


def test_nvdiffrast_inverse_filleted_drilled_bracket() -> None:
    """Recover ALL 6 CAD params (box dims, rolling-ball fillet radius, Boolean hole radius & offset)
    purely from 8 calibrated multi-view silhouettes via nvdiffrast.backward() -> vcad-kernel-diff VJP.
    """
    device = torch.device("cuda")
    glctx = dr.RasterizeCudaContext(device=device)

    m = vt.Model()
    sx = m.param("sx", 9.5, bounds=(5.0, 20.0))
    sy = m.param("sy", 13.0, bounds=(5.0, 20.0))
    sz = m.param("sz", 5.2, bounds=(3.0, 15.0))
    r_fillet = m.param("r_fillet", 0.7, bounds=(0.25, 2.5))
    r_hole = m.param("r_hole", 1.2, bounds=(0.5, 3.2))
    hole_x = m.param("hole_x", 4.4, bounds=(2.2, 16.0))

    body = m.cube(sx, sy, sz).fillet(r_fillet)
    hole = m.cylinder(r_hole, sz + 2.0, segments=24).translate(hole_x, sy * 0.5, -1.0)
    prog = m.compile(body - hole)

    theta_gt = torch.tensor([12.0, 10.0, 7.0, 1.5, 2.1, 6.8], device=device, dtype=torch.float32)
    theta_init = prog.initial_theta(device=device, dtype=torch.float32, requires_grad=True)

    # 10 calibrated views including near-axial top/bottom views so the through-hole
    # actually has unobstructed daylight through the 7 mm plate.
    views = [
        (25.0, 35.0),
        (25.0, 125.0),
        (25.0, 215.0),
        (25.0, 305.0),
        (88.0, 0.0),
        (-88.0, 90.0),
        (65.0, 20.0),
        (-55.0, 75.0),
        (5.0, 0.0),
        (5.0, 90.0),
    ]
    mvps = make_camera_ring((6.0, 5.0, 3.5), radius=28.0, elev_azim_deg=views, device=device)

    with torch.no_grad():
        v_gt, f_gt, _ = prog(theta_gt, circle_segments=20, height_segments=2)
        target_sil = render_silhouettes(glctx, v_gt, f_gt, mvps, resolution=256)

        v_0, f_0, _ = prog(theta_init, circle_segments=20, height_segments=2)
        sil_0 = render_silhouettes(glctx, v_0, f_0, mvps, resolution=256)
        iou_init = compute_iou(sil_0, target_sil)

    t0 = time.perf_counter()
    opt = vt.TrustRegionAdam(
        prog,
        lr=0.35,
        allow_topology_change=True,
        circle_segments=20,
        height_segments=2,
        probe_h=1e-6,
    )

    def sil_loss(verts: torch.Tensor, faces: torch.Tensor, _meta: vt.CaptureMeta) -> torch.Tensor:
        pred_sil = render_silhouettes(glctx, verts, faces, mvps, resolution=256)
        return torch.nn.functional.mse_loss(pred_sil, target_sil)

    res = opt.optimize(theta_init, sil_loss, steps=100, tol=1e-6)
    elapsed_s = time.perf_counter() - t0

    with torch.no_grad():
        v_fit, f_fit, _ = prog(res.best_theta, circle_segments=20, height_segments=2)
        sil_fit = render_silhouettes(glctx, v_fit, f_fit, mvps, resolution=256)
        iou_final = compute_iou(sil_fit, target_sil)

    fwd_ms = sum(h.forward_ms for h in res.history) / len(res.history)
    bwd_ms = sum(h.backward_ms for h in res.history) / len(res.history)
    print("\n=== nvdiffrast.backward() -> vcad-kernel-diff: Filleted Boolean Bracket (6 params) ===")
    print(f"  IoU: {iou_init:.4f} -> {iou_final:.4f} in {len(res.history)} steps ({elapsed_s:.2f}s)")
    print(f"  Mean Rust forward={fwd_ms:.2f}ms/step, backward={bwd_ms:.2f}ms/step, backtracks={res.total_backtracks}")
    for i, name in enumerate(prog.param_names):
        gt_v = float(theta_gt[i])
        in_v = float(theta_init.detach()[i])
        fit_v = float(res.best_theta[i])
        print(f"  {name:10s}: init={in_v:6.3f}  fit={fit_v:6.3f}  gt={gt_v:6.3f}  err={abs(fit_v - gt_v):.4f}")

    assert iou_final > 0.99, f"Expected IoU > 0.99, got {iou_final:.4f}"
    max_err = float((res.best_theta - theta_gt).abs().max().item())
    assert max_err < 0.10, f"Max parameter error {max_err:.4f} mm exceeded 0.10 mm"


def test_nvdiffrast_inverse_revolved_cup_with_6dof_pose() -> None:
    """Jointly recover revolved B-rep cup shape (r_bot, r_top, height) + GPU 6-DoF rigid pose
    from calibrated multi-view silhouettes in ONE unified PyTorch backward() pass.
    """
    device = torch.device("cuda")
    glctx = dr.RasterizeCudaContext(device=device)

    m = vt.Model()
    r_bot = m.param("r_bot", 18.0, bounds=(10.0, 40.0))
    r_top = m.param("r_top", 24.0, bounds=(14.0, 45.0))
    height = m.param("height", 48.0, bounds=(25.0, 95.0))
    wall_t = 4.0
    floor_t = 5.0
    pts = [
        (0.0, 0.0),
        (r_bot, 0.0),
        (r_top, height),
        (r_top - wall_t, height),
        (r_bot - wall_t, floor_t),
        (0.0, floor_t),
    ]
    prog = m.compile(m.revolve(pts, angle_deg=360.0))

    shape_gt = torch.tensor([24.0, 33.0, 66.0], device=device, dtype=torch.float32)
    trans_gt = torch.tensor([4.5, -3.5, 2.0], device=device, dtype=torch.float32)
    rot_gt = torch.tensor([0.28, -0.22, 0.15], device=device, dtype=torch.float32)

    shape = prog.initial_theta(device=device, dtype=torch.float32, requires_grad=True)
    trans = torch.tensor([0.0, 0.0, 0.0], device=device, dtype=torch.float32, requires_grad=True)
    rot = torch.tensor([0.0, 0.0, 0.0], device=device, dtype=torch.float32, requires_grad=True)

    views = [
        (20.0, 0.0),
        (20.0, 60.0),
        (20.0, 120.0),
        (20.0, 180.0),
        (20.0, 240.0),
        (20.0, 300.0),
        (65.0, 45.0),
        (-30.0, 135.0),
    ]
    mvps = make_camera_ring((0.0, 0.0, 30.0), radius=150.0, elev_azim_deg=views, device=device)

    with torch.no_grad():
        vg, fg, _ = prog(shape_gt, circle_segments=24, height_segments=2)
        vg = vt.apply_rigid_transform(vg, translation=trans_gt, rotvec=rot_gt)
        target_sil = render_silhouettes(glctx, vg, fg, mvps, resolution=256)

        v0, f0, _ = prog(shape, circle_segments=24, height_segments=2)
        v0 = vt.apply_rigid_transform(v0, translation=trans, rotvec=rot)
        iou_init = compute_iou(render_silhouettes(glctx, v0, f0, mvps, resolution=256), target_sil)

    opt = torch.optim.Adam(
        [
            {"params": [shape], "lr": 1.0},
            {"params": [trans], "lr": 0.45},
            {"params": [rot], "lr": 0.03},
        ]
    )
    t0 = time.perf_counter()
    for _ in range(100):
        opt.zero_grad(set_to_none=True)
        # Keep probe_h=1e-6 so shallow cone apex motion stays far below synthesize MATCH_TOL (1e-3 mm).
        v, f, _ = prog(shape, circle_segments=24, height_segments=2, probe_h=1e-6)
        v_world = vt.apply_rigid_transform(v, translation=trans, rotvec=rot)
        pred_sil = render_silhouettes(glctx, v_world, f, mvps, resolution=256)
        loss = torch.nn.functional.mse_loss(pred_sil, target_sil)
        loss.backward()
        opt.step()
        vt.clamp_bounds(shape, prog.bounds)
    elapsed_s = time.perf_counter() - t0

    with torch.no_grad():
        vf, ff, _ = prog(shape, circle_segments=24, height_segments=2)
        vf = vt.apply_rigid_transform(vf, translation=trans, rotvec=rot)
        iou_final = compute_iou(render_silhouettes(glctx, vf, ff, mvps, resolution=256), target_sil)

    print("\n=== nvdiffrast.backward() -> Revolved Hollow Cup + 6-DoF Pose (9 params) ===")
    print(f"  IoU: {iou_init:.4f} -> {iou_final:.4f} in 100 steps ({elapsed_s:.2f}s)")
    print(f"  shape fit={[round(x, 3) for x in shape.detach().cpu().tolist()]} vs gt={shape_gt.cpu().tolist()}")
    print(f"  trans fit={[round(x, 3) for x in trans.detach().cpu().tolist()]} vs gt={trans_gt.cpu().tolist()}")
    print(f"  rot   fit={[round(x, 3) for x in rot.detach().cpu().tolist()]} vs gt={rot_gt.cpu().tolist()}")

    assert iou_final > 0.99, f"Expected IoU > 0.99, got {iou_final:.4f}"
    assert float((shape.detach() - shape_gt).abs().max().item()) < 0.5
    assert float((trans.detach() - trans_gt).abs().max().item()) < 0.5


def test_nvdiffrast_inverse_articulated_filleted_hinge() -> None:
    """Jointly recover filleted B-rep lid dimensions + hinge angle (Open state)
    from calibrated multi-view silhouettes in ONE unified PyTorch autograd pass.
    """
    device = torch.device("cuda")
    glctx = dr.RasterizeCudaContext(device=device)

    m_base = vt.Model()
    bw = m_base.param("w", 12.0, bounds=(6.0, 22.0))
    bd = m_base.param("d", 10.0, bounds=(5.0, 18.0))
    bh = m_base.param("h", 2.0, bounds=(0.8, 5.0))
    br = m_base.param("r_f", 0.4, bounds=(0.15, 0.85))
    prog_base = m_base.compile(m_base.cube(bw, bd, bh).fillet(br))

    m_lid = vt.Model()
    lw = m_lid.param("w", 12.0, bounds=(6.0, 22.0))
    ld = m_lid.param("d", 10.0, bounds=(5.0, 18.0))
    lh = m_lid.param("h", 1.5, bounds=(0.6, 4.0))
    lr = m_lid.param("r_f", 0.35, bounds=(0.15, 0.7))
    prog_lid = m_lid.compile(m_lid.cube(lw, ld, lh).fillet(lr))

    base_gt = torch.tensor([16.0, 12.0, 2.4, 0.55], device=device, dtype=torch.float32)
    lid_gt = torch.tensor([16.0, 12.0, 1.4, 0.35], device=device, dtype=torch.float32)
    angle_gt = torch.tensor(math.radians(108.0), device=device, dtype=torch.float32)

    base_p = torch.tensor([12.0, 9.5, 1.8, 0.30], device=device, dtype=torch.float32, requires_grad=True)
    lid_p = torch.tensor([12.0, 9.5, 1.8, 0.25], device=device, dtype=torch.float32, requires_grad=True)
    angle_p = torch.tensor(math.radians(65.0), device=device, dtype=torch.float32, requires_grad=True)

    axis = torch.tensor([1.0, 0.0, 0.0], device=device, dtype=torch.float32)
    views = [
        (22.0, 30.0),
        (22.0, 120.0),
        (22.0, 210.0),
        (22.0, 300.0),
        (60.0, 45.0),
        (10.0, 0.0),
    ]
    mvps = make_camera_ring((8.0, 6.0, 5.0), radius=38.0, elev_azim_deg=views, device=device)

    def assemble(bp: torch.Tensor, lp: torch.Tensor, ang: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        vb, fb, _ = prog_base(bp, circle_segments=14, height_segments=1, probe_h=1e-6)
        vl, fl, _ = prog_lid(lp, circle_segments=14, height_segments=1, probe_h=1e-6)
        # Shift lid onto top of base, then rotate around hinge edge y=d, z=h_base.
        z_hinge = bp[2]
        y_hinge = bp[1]
        vl = vl + torch.stack([torch.zeros_like(z_hinge), torch.zeros_like(z_hinge), z_hinge])
        pivot = torch.stack([torch.zeros_like(y_hinge), y_hinge, z_hinge])
        vl = vt.apply_revolute_joint(vl, pivot, axis, -ang)
        verts = torch.cat([vb, vl], dim=0)
        faces = torch.cat([fb, fl + vb.shape[0]], dim=0)
        return verts, faces

    with torch.no_grad():
        vg, fg = assemble(base_gt, lid_gt, angle_gt)
        target_sil = render_silhouettes(glctx, vg, fg, mvps, resolution=256)
        v0, f0 = assemble(base_p, lid_p, angle_p)
        iou_init = compute_iou(render_silhouettes(glctx, v0, f0, mvps, resolution=256), target_sil)

    opt = torch.optim.Adam(
        [
            {"params": [base_p, lid_p], "lr": 0.28},
            {"params": [angle_p], "lr": 0.045},
        ]
    )
    t0 = time.perf_counter()
    for _ in range(85):
        opt.zero_grad(set_to_none=True)
        v, f = assemble(base_p, lid_p, angle_p)
        pred_sil = render_silhouettes(glctx, v, f, mvps, resolution=256)
        loss = torch.nn.functional.mse_loss(pred_sil, target_sil)
        loss.backward()
        opt.step()
        vt.clamp_bounds(base_p, prog_base.bounds)
        vt.clamp_bounds(lid_p, prog_lid.bounds)
        with torch.no_grad():
            # Keep rolling-ball fillet radius strictly below half of the thinnest box extent.
            base_p[3].clamp_(max=0.42 * float(base_p[:3].min().item()))
            lid_p[3].clamp_(max=0.42 * float(lid_p[:3].min().item()))
            angle_p.clamp_(0.1, math.radians(170.0))
    elapsed_s = time.perf_counter() - t0

    with torch.no_grad():
        vf, ff = assemble(base_p, lid_p, angle_p)
        iou_final = compute_iou(render_silhouettes(glctx, vf, ff, mvps, resolution=256), target_sil)

    ang_err_deg = abs(math.degrees(float(angle_p.detach())) - math.degrees(float(angle_gt)))
    print("\n=== nvdiffrast.backward() -> Articulated Filleted 2-Link Hinge (9 params) ===")
    print(f"  IoU: {iou_init:.4f} -> {iou_final:.4f} in 85 steps ({elapsed_s:.2f}s)")
    print(f"  angle: init=65.00° -> fit={math.degrees(float(angle_p.detach())):.2f}° (gt=108.00°, err={ang_err_deg:.2f}°)")
    print(f"  base : fit={[round(x, 3) for x in base_p.detach().cpu().tolist()]} vs gt={base_gt.cpu().tolist()}")
    print(f"  lid  : fit={[round(x, 3) for x in lid_p.detach().cpu().tolist()]} vs gt={lid_gt.cpu().tolist()}")

    assert iou_final > 0.985, f"Expected IoU > 0.985, got {iou_final:.4f}"
    assert ang_err_deg < 1.0, f"Hinge angle error {ang_err_deg:.2f}° exceeded 1.0°"


def test_nvdiffrast_inverse_tapered_loft_with_internal_rotation() -> None:
    """Recover a tapered ruled loft (tilting planar walls) AND an internal .rotate()
    angle purely from multi-view silhouettes via nvdiffrast.backward() -> SurfaceSeed::Rotate.
    """
    device = torch.device("cuda")
    glctx = dr.RasterizeCudaContext(device=device)

    m = vt.Model()
    w_bot = m.param("w_bot", 11.0, bounds=(5.0, 20.0))
    d_bot = m.param("d_bot", 9.0, bounds=(4.0, 18.0))
    w_top = m.param("w_top", 8.5, bounds=(3.0, 16.0))
    d_top = m.param("d_top", 7.0, bounds=(3.0, 14.0))
    yaw = m.param("yaw_deg", 12.0, bounds=(-45.0, 75.0))

    frustum = m.loft(
        [
            {"origin": (-0.5 * w_bot, -0.5 * d_bot, 0.0), "points": [(0.0, 0.0), (w_bot, 0.0), (w_bot, d_bot), (0.0, d_bot)]},
            {"origin": (-0.5 * w_top, -0.5 * d_top, 14.0), "points": [(0.0, 0.0), (w_top, 0.0), (w_top, d_top), (0.0, d_top)]},
        ]
    ).rotate(0.0, 0.0, yaw)
    prog = m.compile(frustum)

    theta_gt = torch.tensor([14.0, 10.5, 6.0, 4.5, 34.0], device=device, dtype=torch.float32)
    theta_init = prog.initial_theta(device=device, dtype=torch.float32, requires_grad=True)

    views = [
        (22.0, 20.0),
        (22.0, 110.0),
        (22.0, 200.0),
        (22.0, 290.0),
        (72.0, 35.0),
        (-25.0, 75.0),
        (5.0, 0.0),
        (5.0, 90.0),
    ]
    mvps = make_camera_ring((0.0, 0.0, 7.0), radius=36.0, elev_azim_deg=views, device=device)

    with torch.no_grad():
        v_gt, f_gt, _ = prog(theta_gt, circle_segments=16, height_segments=2)
        target_sil = render_silhouettes(glctx, v_gt, f_gt, mvps, resolution=256)
        v_0, f_0, _ = prog(theta_init, circle_segments=16, height_segments=2)
        iou_init = compute_iou(render_silhouettes(glctx, v_0, f_0, mvps, resolution=256), target_sil)

    t0 = time.perf_counter()
    opt = torch.optim.Adam(
        [
            {"params": [theta_init], "lr": 0.45},
        ]
    )
    # Give yaw_deg a larger step scale (~10 deg vs ~3 mm) via per-param gradient scaling
    # or simple TrustRegionAdam with standard Adam steps.
    for _ in range(90):
        opt.zero_grad(set_to_none=True)
        v, f, _ = prog(theta_init, circle_segments=16, height_segments=2, probe_h=1e-6)
        pred_sil = render_silhouettes(glctx, v, f, mvps, resolution=256)
        loss = torch.nn.functional.mse_loss(pred_sil, target_sil)
        loss.backward()
        opt.step()
        vt.clamp_bounds(theta_init, prog.bounds)
    elapsed_s = time.perf_counter() - t0

    with torch.no_grad():
        vf, ff, _ = prog(theta_init, circle_segments=16, height_segments=2)
        iou_final = compute_iou(render_silhouettes(glctx, vf, ff, mvps, resolution=256), target_sil)

    print("\n=== nvdiffrast.backward() -> Tapered Ruled Loft + Internal .rotate() (5 params) ===")
    print(f"  IoU: {iou_init:.4f} -> {iou_final:.4f} in 90 steps ({elapsed_s:.2f}s)")
    for i, name in enumerate(prog.param_names):
        gt_v = float(theta_gt[i])
        fit_v = float(theta_init.detach()[i])
        print(f"  {name:10s}: fit={fit_v:6.3f}  gt={gt_v:6.3f}  err={abs(fit_v - gt_v):.4f}")

    assert iou_final > 0.99, f"Expected IoU > 0.99, got {iou_final:.4f}"
    assert float((theta_init.detach()[:4] - theta_gt[:4]).abs().max().item()) < 0.25
    assert abs(float(theta_init.detach()[4]) - float(theta_gt[4])) < 0.8
