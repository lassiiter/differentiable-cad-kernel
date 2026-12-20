"""Empirical capability & precision audit of SolidGrad across CAD operations."""

from __future__ import annotations

import torch
import solidgrad as dc
import numpy as np


def signed_volume(verts: torch.Tensor, faces: torch.Tensor) -> torch.Tensor:
    v0 = verts[faces[:, 0].long()]
    v1 = verts[faces[:, 1].long()]
    v2 = verts[faces[:, 2].long()]
    return (v0 * torch.cross(v1, v2, dim=-1)).sum() / 6.0


def same_plan_fd(meta: dc.CaptureMeta, faces: torch.Tensor, theta0: torch.Tensor, h: float = 1e-6) -> list[float]:
    base = theta0.detach().cpu().tolist()
    out = []
    with torch.no_grad():
        for k in range(len(base)):
            tp, tm = list(base), list(base)
            tp[k] += h
            tm[k] -= h
            vp = torch.from_numpy(np.frombuffer(meta.handle.evaluate_frozen_f64_bytes(tp), dtype=np.float64).reshape(-1, 3).copy())
            vm = torch.from_numpy(np.frombuffer(meta.handle.evaluate_frozen_f64_bytes(tm), dtype=np.float64).reshape(-1, 3).copy())
            out.append(float((signed_volume(vp, faces) - signed_volume(vm, faces)) / (2.0 * h)))
    return out


def audit(name, builder):
    """Compare the pullback of mesh volume with a central difference on that plan."""
    model = dc.Model()
    prog = model.compile(builder(model))
    th = prog.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, meta = prog(th, circle_segments=20, height_segments=2, retain_handle=True)
    signed_volume(v, f).backward()
    rev = th.grad.detach().cpu().numpy()
    fd = np.asarray(same_plan_fd(meta, f, th.detach(), h=1e-6))
    if rev.shape != fd.shape or len(prog.param_names) != fd.size or not fd.size:
        raise AssertionError(f"{name}: inconsistent parameter counts")
    errors = np.abs(rev - fd) / np.maximum(np.abs(fd), 1.0)
    if not np.isfinite(errors).all() or errors.max() > 1e-4:
        raise AssertionError(f"{name}: scaled gradient errors {dict(zip(prog.param_names, errors))}")
    return errors.max(), meta.build_ms + meta.capture_ms, meta.backward_timing_ms["total_ms"]


def cases():
    yield ("cube", lambda m: m.cube(m.param("sx", 10.0), m.param("sy", 12.0), m.param("sz", 8.0)))
    yield ("cylinder", lambda m: m.cylinder(m.param("r", 5.0), m.param("h", 12.0), segments=24))
    yield ("sphere", lambda m: m.sphere(m.param("r", 6.0), segments=24))
    yield ("cone", lambda m: m.cone(m.param("rb", 8.0), m.param("rt", 4.0), m.param("h", 12.0), segments=24))
    yield ("torus", lambda m: m.torus(m.param("R", 10.0), m.param("r", 2.5), segments=24))
    yield ("fillet_all", lambda m: m.cube(m.param("sx", 10.0), 10.0, 10.0).fillet(m.param("r", 1.5)))
    yield ("chamfer_all", lambda m: m.cube(m.param("sx", 10.0), 10.0, 10.0).chamfer(m.param("d", 1.5)))
    yield ("bool_diff_hole", lambda m: m.cube(10.0, 10.0, 6.0) - m.cylinder(m.param("r", 2.0), 8.0, segments=24).translate(m.param("hx", 5.0), 5.0, -1.0))
    yield ("bool_union_box_cyl", lambda m: m.cube(8.0, 8.0, 6.0) | m.cylinder(m.param("r", 3.5), 10.0, segments=24).translate(m.param("dx", 5.0), 4.0, -2.0))
    yield ("bool_intersect", lambda m: m.cube(10.0, 10.0, 10.0) & m.cylinder(m.param("r", 4.0), 12.0, segments=24).translate(5.0, 5.0, -1.0))
    yield ("extrude_rect_parallel", lambda m: (
        lambda w, h, d: m.extrude([(0.0, 0.0), (w, 0.0), (w, h), (0.0, h)], (0.0, 0.0, d))
    )(m.param("w", 10.0), m.param("h", 6.0), m.param("d", 5.0)))
    yield ("extrude_trapezoid", lambda m: (
        lambda wb, wt, h, d: m.extrude([(0.0, 0.0), (wb, 0.0), (wt, h), (0.0, h)], (0.0, 0.0, d))
    )(m.param("w_bot", 10.0), m.param("w_top", 7.5), m.param("h", 6.0), m.param("d", 5.0)))
    yield ("revolve_hollow_cup", lambda m: (
        lambda rb, rt, h, wt, ft: m.revolve([
            (0.0, 0.0),
            (rb, 0.0),
            (rt, h),
            (rt - wt, h),
            (rb - wt, ft),
            (0.0, ft),
        ], angle_deg=360.0)
    )(m.param("rb", 25.0), m.param("rt", 32.0), m.param("h", 70.0), m.param("wt", 4.0), m.param("ft", 5.0)))
    yield ("shell_open_box", lambda m: m.cube(m.param("sx", 12.0), 10.0, 8.0).shell_open(m.param("t", 1.5), [{"point": (6.0, 5.0, 8.0), "normal": (0.0, 0.0, 1.0)}]))
    yield ("loft_ruled_taper", lambda m: (
        lambda w0, w1: m.loft([
            {"origin": (0.0, 0.0, 0.0), "points": [(0.0, 0.0), (w0, 0.0), (w0, 10.0), (0.0, 10.0)]},
            {"origin": (2.0, 2.0, 15.0), "points": [(0.0, 0.0), (w1, 0.0), (w1, 6.0), (0.0, 6.0)]},
        ])
    )(m.param("w0", 10.0), m.param("w1", 6.0)))
    yield ("sweep_circle", lambda m: m.sweep_circle(m.param("pr", 1.5), m.param("rr", 8.0), profile_segments=8, path_segments=16))
    yield ("sweep_helix", lambda m: m.sweep_helix(m.param("pr", 1.0), m.param("hr", 6.0), 4.0, 12.0, 2.0, profile_segments=8, path_segments=24))
    def build_hollow_mug_handle(m: dc.Model):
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
        return (outer | c_handle) - inner

    yield ("hollow_mug_d_handle", build_hollow_mug_handle)
    yield ("internal_rotate", lambda m: m.cube(10.0, 6.0, 4.0).rotate(0.0, 0.0, m.param("yaw_deg", 20.0)) - m.cylinder(2.0, 8.0, segments=20).translate(5.0, 3.0, -2.0))


if __name__ == "__main__":
    for name, builder in cases():
        error, forward, backward = audit(name, builder)
        print(f"{name:24s} max_scaled={error:.2e} forward={forward:.2f}ms backward={backward:.2f}ms")
