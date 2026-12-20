"""Live RTX GPU nvdiffrast.backward() multi-view inverse CAD rendering benchmarks."""

from __future__ import annotations

import math
import time

import pytest
import torch

import solidgrad as dc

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


def render_shaded_rgb(
    glctx: "dr.RasterizeCudaContext",
    verts: torch.Tensor,
    faces: torch.Tensor,
    normals: torch.Tensor,
    attr_faces: torch.Tensor,
    mvps: torch.Tensor,
    resolution: int = 256,
) -> tuple[torch.Tensor, torch.Tensor]:
    """Differentiably render antialiased multi-view shaded RGB `(V, H, W, 3)` and
    silhouette `(V, H, W, 1)` using split-corner analytical B-rep normals via
    `dr.interpolate(normals, rast, attr_faces)`.
    """
    n_verts = verts.shape[0]
    ones = torch.ones((n_verts, 1), device=verts.device, dtype=verts.dtype)
    v_h = torch.cat([verts, ones], dim=-1)
    pos_clip = torch.einsum("vij,nj->vni", mvps, v_h).contiguous()

    rast, _ = dr.rasterize(glctx, pos_clip, faces.contiguous(), resolution=[resolution, resolution])
    mask = (rast[..., 3:4] > 0).to(verts.dtype)

    # Interpolate analytical split-corner normals (crisp creases + smooth quadrics!).
    interp_n, _ = dr.interpolate(normals.unsqueeze(0).contiguous(), rast, attr_faces.contiguous())
    interp_n = torch.nn.functional.normalize(interp_n, dim=-1, eps=1e-8)

    # Multi-directional 3-color key/fill/rim studio lighting so every normal
    # direction (including interior cavity walls & floor) carries unique RGB signal.
    l1 = torch.nn.functional.normalize(torch.tensor([0.5, 0.3, 0.8], device=verts.device, dtype=verts.dtype), dim=0)
    l2 = torch.nn.functional.normalize(torch.tensor([-0.6, 0.5, 0.6], device=verts.device, dtype=verts.dtype), dim=0)
    l3 = torch.nn.functional.normalize(torch.tensor([0.1, -0.7, 0.7], device=verts.device, dtype=verts.dtype), dim=0)
    c1 = torch.tensor([0.85, 0.55, 0.35], device=verts.device, dtype=verts.dtype)
    c2 = torch.tensor([0.30, 0.70, 0.85], device=verts.device, dtype=verts.dtype)
    c3 = torch.tensor([0.55, 0.40, 0.75], device=verts.device, dtype=verts.dtype)

    d1 = torch.clamp((interp_n * l1).sum(dim=-1, keepdim=True), min=0.0)
    d2 = torch.clamp((interp_n * l2).sum(dim=-1, keepdim=True), min=0.0)
    d3 = torch.clamp((interp_n * l3).sum(dim=-1, keepdim=True), min=0.0)
    # Combine diffuse studio lighting + world-normal tint for crisp interior contrast.
    rgb = (0.12 + d1 * c1 + d2 * c2 + d3 * c3) * mask
    rgb = dr.antialias(rgb.contiguous(), rast, pos_clip, faces.contiguous())
    sil = dr.antialias(mask.contiguous(), rast, pos_clip, faces.contiguous())
    return rgb, sil


def multi_scale_loss(pred: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
    """Multi-scale pyramid MSE loss (1x + 4x + 16x) to widen silhouette gradient basins."""
    loss = torch.nn.functional.mse_loss(pred, target)
    p = pred.permute(0, 3, 1, 2)
    t = target.permute(0, 3, 1, 2)
    for k in (4, 16):
        p_ds = torch.nn.functional.avg_pool2d(p, kernel_size=k, stride=k)
        t_ds = torch.nn.functional.avg_pool2d(t, kernel_size=k, stride=k)
        loss = loss + 0.5 * torch.nn.functional.mse_loss(p_ds, t_ds)
    return loss


def compute_iou(pred: torch.Tensor, target: torch.Tensor) -> float:
    p = pred.detach() > 0.5
    t = target.detach() > 0.5
    inter = (p & t).sum().item()
    union = (p | t).sum().item()
    return float(inter / max(union, 1))


def test_nvdiffrast_inverse_filleted_drilled_bracket() -> None:
    """Recover ALL 6 CAD params (box dims, rolling-ball fillet radius, Boolean hole radius & offset)
    purely from 8 calibrated multi-view silhouettes via nvdiffrast.backward() -> solidgrad-diff VJP.
    """
    device = torch.device("cuda")
    glctx = dr.RasterizeCudaContext(device=device)

    m = dc.Model()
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
        # Decoupled high-resolution ground truth (no identical-tessellation inverse crime!).
        v_gt, f_gt, _ = prog(theta_gt, circle_segments=64, height_segments=4)
        target_sil = render_silhouettes(glctx, v_gt, f_gt, mvps, resolution=256)

        v_0, f_0, _ = prog(theta_init, circle_segments=20, height_segments=2)
        sil_0 = render_silhouettes(glctx, v_0, f_0, mvps, resolution=256)
        iou_init = compute_iou(sil_0, target_sil)

    t0 = time.perf_counter()
    opt = dc.TrustRegionAdam(
        prog,
        lr=0.35,
        allow_topology_change=True,
        circle_segments=20,
        height_segments=2,
        probe_h=1e-6,
    )

    def sil_loss(verts: torch.Tensor, faces: torch.Tensor, _meta: dc.CaptureMeta) -> torch.Tensor:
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
    print("\n=== nvdiffrast.backward() -> solidgrad-diff: Filleted Boolean Bracket (6 params) ===")
    print(f"  IoU: {iou_init:.4f} -> {iou_final:.4f} in {len(res.history)} steps ({elapsed_s:.2f}s)")
    print(f"  Mean Rust forward={fwd_ms:.2f}ms/step, backward={bwd_ms:.2f}ms/step, backtracks={res.total_backtracks}")
    for i, name in enumerate(prog.param_names):
        gt_v = float(theta_gt[i])
        in_v = float(theta_init.detach()[i])
        fit_v = float(res.best_theta[i])
        print(f"  {name:10s}: init={in_v:6.3f}  fit={fit_v:6.3f}  gt={gt_v:6.3f}  err={abs(fit_v - gt_v):.4f}")

    assert iou_final > 0.985, f"Expected IoU > 0.985, got {iou_final:.4f}"
    max_err = float((res.best_theta - theta_gt).abs().max().item())
    assert max_err < 0.15, f"Max parameter error {max_err:.4f} mm exceeded 0.15 mm"


def test_nvdiffrast_inverse_revolved_cup_with_6dof_pose() -> None:
    """Jointly recover revolved B-rep cup shape (r_bot, r_top, height) + observable
    5-DoF rigid pose (translation + roll/pitch; axisymmetric yaw is unobservable)
    from calibrated silhouettes rendered from a decoupled 64-segment GT mesh.
    """
    device = torch.device("cuda")
    glctx = dr.RasterizeCudaContext(device=device)

    m = dc.Model()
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
    rot_gt = torch.tensor([0.28, -0.22, 0.0], device=device, dtype=torch.float32)

    shape = prog.initial_theta(device=device, dtype=torch.float32, requires_grad=True)
    trans = torch.tensor([0.0, 0.0, 0.0], device=device, dtype=torch.float32, requires_grad=True)
    rot_xy = torch.tensor([0.0, 0.0], device=device, dtype=torch.float32, requires_grad=True)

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
        # Decoupled high-res GT (64 segments) vs coarse optimization (24 segments).
        vg, fg, _ = prog(shape_gt, circle_segments=64, height_segments=4)
        vg = dc.apply_rigid_transform(vg, translation=trans_gt, rotvec=rot_gt)
        target_sil = render_silhouettes(glctx, vg, fg, mvps, resolution=256)

        v0, f0, _ = prog(shape, circle_segments=24, height_segments=2)
        rot0 = torch.cat([rot_xy, torch.zeros(1, device=device, dtype=torch.float32)])
        v0 = dc.apply_rigid_transform(v0, translation=trans, rotvec=rot0)
        iou_init = compute_iou(render_silhouettes(glctx, v0, f0, mvps, resolution=256), target_sil)

    opt = torch.optim.Adam(
        [
            {"params": [shape], "lr": 1.0},
            {"params": [trans], "lr": 0.45},
            {"params": [rot_xy], "lr": 0.03},
        ]
    )
    t0 = time.perf_counter()
    for _ in range(100):
        opt.zero_grad(set_to_none=True)
        v, f, _ = prog(shape, circle_segments=24, height_segments=2, probe_h=1e-6)
        rot = torch.cat([rot_xy, torch.zeros(1, device=device, dtype=torch.float32)])
        v_world = dc.apply_rigid_transform(v, translation=trans, rotvec=rot)
        pred_sil = render_silhouettes(glctx, v_world, f, mvps, resolution=256)
        loss = multi_scale_loss(pred_sil, target_sil)
        loss.backward()
        opt.step()
        dc.clamp_bounds(shape, prog.bounds)
    elapsed_s = time.perf_counter() - t0

    with torch.no_grad():
        vf, ff, _ = prog(shape, circle_segments=24, height_segments=2)
        rot_f = torch.cat([rot_xy, torch.zeros(1, device=device, dtype=torch.float32)])
        vf = dc.apply_rigid_transform(vf, translation=trans, rotvec=rot_f)
        iou_final = compute_iou(render_silhouettes(glctx, vf, ff, mvps, resolution=256), target_sil)

    rot_err_deg = math.degrees(float((rot_xy.detach() - rot_gt[:2]).abs().max().item()))
    print("\n=== nvdiffrast.backward() -> Revolved Cup + 5-DoF Pose (Decoupled 64-seg GT) ===")
    print(f"  IoU: {iou_init:.4f} -> {iou_final:.4f} in 100 steps ({elapsed_s:.2f}s)")
    print(f"  shape fit={[round(x, 3) for x in shape.detach().cpu().tolist()]} vs gt={shape_gt.cpu().tolist()}")
    print(f"  trans fit={[round(x, 3) for x in trans.detach().cpu().tolist()]} vs gt={trans_gt.cpu().tolist()}")
    print(f"  rotXY fit={[round(x, 4) for x in rot_xy.detach().cpu().tolist()]} vs gt={rot_gt[:2].cpu().tolist()} (max {rot_err_deg:.2f} deg)")

    assert iou_final > 0.985, f"Expected IoU > 0.985, got {iou_final:.4f}"
    assert float((shape.detach() - shape_gt).abs().max().item()) < 0.6
    assert float((trans.detach() - trans_gt).abs().max().item()) < 0.5
    assert rot_err_deg < 1.0, f"Tilt angle error {rot_err_deg:.2f} deg exceeded 1.0 deg"


def test_nvdiffrast_inverse_articulated_filleted_hinge() -> None:
    """Jointly recover filleted B-rep lid dimensions + hinge angle (Open state)
    from calibrated multi-view silhouettes in ONE unified PyTorch autograd pass.
    """
    device = torch.device("cuda")
    glctx = dr.RasterizeCudaContext(device=device)

    m_base = dc.Model()
    bw = m_base.param("w", 12.0, bounds=(6.0, 22.0))
    bd = m_base.param("d", 10.0, bounds=(5.0, 18.0))
    bh = m_base.param("h", 2.0, bounds=(0.8, 5.0))
    br = m_base.param("r_f", 0.4, bounds=(0.15, 0.85))
    prog_base = m_base.compile(m_base.cube(bw, bd, bh).fillet(br))

    m_lid = dc.Model()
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
        vl = dc.apply_revolute_joint(vl, pivot, axis, -ang)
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
        dc.clamp_bounds(base_p, prog_base.bounds)
        dc.clamp_bounds(lid_p, prog_lid.bounds)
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

    m = dc.Model()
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
        dc.clamp_bounds(theta_init, prog.bounds)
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


def test_nvdiffrast_inverse_shaded_rgb_hollow_cup_interior() -> None:
    """True shaded RGB + analytical-normal inverse rendering (decoupled 64-seg GT):
    recovers ALL 5 hollow-cup parameters INCLUDING interior `wall_t` and `floor_t`
    (which are 100% invisible to silhouettes!) via `forward_with_normals` ->
    `dr.interpolate(normals, rast, attr_faces)` -> `dL/dn + dL/dx -> dL/dtheta`.
    """
    device = torch.device("cuda")
    glctx = dr.RasterizeCudaContext(device=device)

    m = dc.Model()
    r_bot = m.param("r_bot", 20.0, bounds=(14.0, 38.0))
    r_top = m.param("r_top", 27.0, bounds=(18.0, 45.0))
    height = m.param("height", 52.0, bounds=(32.0, 90.0))
    wall_t = m.param("wall_t", 2.5, bounds=(1.5, 10.0))
    floor_t = m.param("floor_t", 16.0, bounds=(3.0, 26.0))

    pts = [
        (0.0, 0.0),
        (r_bot, 0.0),
        (r_top, height),
        (r_top - wall_t, height),
        (r_bot - wall_t, floor_t),
        (0.0, floor_t),
    ]
    prog = m.compile(m.revolve(pts, angle_deg=360.0))

    theta_gt = torch.tensor([26.0, 35.0, 64.0, 5.5, 8.0], device=device, dtype=torch.float64)
    theta = prog.initial_theta(device=device, dtype=torch.float64, requires_grad=True)

    # 8 calibrated views including high-elevation overhead views looking into the cavity.
    views = [
        (18.0, 0.0),
        (18.0, 120.0),
        (18.0, 240.0),
        (55.0, 30.0),
        (55.0, 150.0),
        (55.0, 270.0),
        (78.0, 60.0),
        (82.0, 210.0),
    ]
    mvps = make_camera_ring((0.0, 0.0, 30.0), radius=145.0, elev_azim_deg=views, device=device)

    with torch.no_grad():
        # Decoupled high-res GT (64 segments, 4 height rings) vs 24-segment optimization!
        vg, fg, ng, afg, _, _ = prog.forward_with_normals(
            theta_gt, circle_segments=64, height_segments=4, mesh_dtype=torch.float32
        )
        target_rgb, target_sil = render_shaded_rgb(glctx, vg, fg, ng, afg, mvps, resolution=256)

        v0, f0, n0, af0, _, _ = prog.forward_with_normals(
            theta, circle_segments=24, height_segments=2, mesh_dtype=torch.float32
        )
        rgb0, sil0 = render_shaded_rgb(glctx, v0, f0, n0, af0, mvps, resolution=256)
        rgb_mse_init = float(torch.nn.functional.mse_loss(rgb0, target_rgb).item())
        iou_init = compute_iou(sil0, target_sil)

    opt = torch.optim.Adam([theta], lr=0.9)
    t0 = time.perf_counter()
    for _ in range(110):
        opt.zero_grad(set_to_none=True)
        v, f, n, af, _, _ = prog.forward_with_normals(
            theta, circle_segments=24, height_segments=2, probe_h=1e-6, mesh_dtype=torch.float32
        )
        pred_rgb, pred_sil = render_shaded_rgb(glctx, v, f, n, af, mvps, resolution=256)
        loss = multi_scale_loss(pred_rgb, target_rgb) + 0.5 * multi_scale_loss(pred_sil, target_sil)
        loss.backward()
        opt.step()
        dc.clamp_bounds(theta, prog.bounds)
    elapsed_s = time.perf_counter() - t0

    with torch.no_grad():
        vf, ff, nf, aff, _, _ = prog.forward_with_normals(
            theta, circle_segments=24, height_segments=2, mesh_dtype=torch.float32
        )
        rgbf, silf = render_shaded_rgb(glctx, vf, ff, nf, aff, mvps, resolution=256)
        rgb_mse_final = float(torch.nn.functional.mse_loss(rgbf, target_rgb).item())
        iou_final = compute_iou(silf, target_sil)

        # Also evaluate the recovered parameters at the GT's 64-seg resolution.
        vf64, ff64, nf64, aff64, _, _ = prog.forward_with_normals(
            theta, circle_segments=64, height_segments=4, mesh_dtype=torch.float32
        )
        rgbf64, silf64 = render_shaded_rgb(glctx, vf64, ff64, nf64, aff64, mvps, resolution=256)
        rgb_mse_64 = float(torch.nn.functional.mse_loss(rgbf64, target_rgb).item())
        iou_64 = compute_iou(silf64, target_sil)

    print("\n=== nvdiffrast.backward() -> Shaded RGB Hollow Cup + Interior wall_t/floor_t (64-seg GT) ===")
    print(
        f"  IoU (24-seg): {iou_init:.4f} -> {iou_final:.4f}, RGB MSE: {rgb_mse_init:.5f} -> {rgb_mse_final:.6f} "
        f"(at 64-seg: IoU={iou_64:.4f}, RGB MSE={rgb_mse_64:.6f}) ({elapsed_s:.2f}s)"
    )
    for i, name in enumerate(prog.param_names):
        gt_v = float(theta_gt[i])
        fit_v = float(theta.detach()[i])
        print(f"  {name:10s}: fit={fit_v:6.3f}  gt={gt_v:6.3f}  err={abs(fit_v - gt_v):.4f}")

    assert iou_final > 0.99, f"Expected IoU > 0.99, got {iou_final:.4f}"
    assert rgb_mse_final < 5e-3, f"Expected 24-seg RGB MSE < 5e-3, got {rgb_mse_final:.5f}"
    assert rgb_mse_64 < 6e-3, f"Expected 64-seg re-rendered RGB MSE < 6e-3, got {rgb_mse_64:.5f}"
    max_err = float((theta.detach() - theta_gt).abs().max().item())
    assert max_err < 0.35, f"Max cup param error (incl. interior wall_t/floor_t) {max_err:.3f} mm exceeded 0.35 mm"
