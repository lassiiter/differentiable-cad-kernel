"""Permanent Python regressions for v1.164 distant (1e8 mm) tilted drilled-plate
mesh closure, outward winding, resolution parity, and vertex/normal derivatives."""

import numpy as np
import pytest
import torch

import solidgrad as sg


def _mesh_stats(cap):
    tris = np.frombuffer(cap.triangles_u32_bytes(), dtype=np.uint32).reshape(-1, 3)
    verts = np.frombuffer(cap.vertices_f64_bytes(), dtype=np.float64).reshape(-1, 3)
    edges = {}
    for a, b, c in tris:
        for u, v in ((int(a), int(b)), (int(b), int(c)), (int(c), int(a))):
            k = (u, v) if u < v else (v, u)
            edges.setdefault(k, []).append((u, v))
    open_edges = sum(1 for v in edges.values() if len(v) != 2)
    bad_winding = sum(1 for v in edges.values() if len(v) == 2 and v[0][0] == v[1][0])
    center = verts.mean(axis=0)
    v0, v1, v2 = verts[tris[:, 0]] - center, verts[tris[:, 1]] - center, verts[tris[:, 2]] - center
    vol = float(np.sum(np.einsum("ij,ij->i", v0, np.cross(v1, v2))) / 6.0)
    return len(verts), len(tris), open_edges, bad_winding, vol, verts


def _build_plate(kind: str, mode: str):
    m = sg.Model()
    sx, sy, sz = m.param("sx", 30.0), m.param("sy", 24.0), m.param("sz", 10.0)
    r = m.param("r", 3.0)
    s = m.cube(sx, sy, sz)
    if kind in ("rounded_bore", "rounded_fillet", "chain_fillet", "chain_chamfer"):
        rb = m.param("rb", 4.0)
        s = s.fillet_edges(rb, direction=(0.0, 0.0, 1.0))
    s = s - m.cylinder(r, sz + 4.0).translate(15.0, 12.0, -2.0)
    if kind in ("bore_fillet", "rounded_fillet"):
        bf = m.param("bf", 1.2)
        s = s.fillet_edges(bf, near=(18.0, 12.0, 10.0))
    elif kind == "bore_chamfer":
        bc = m.param("bc", 1.2)
        s = s.chamfer_edges(bc, near=(18.0, 12.0, 10.0))
    elif kind in ("ext_fillet", "chain_fillet"):
        ef = m.param("ef", 1.2)
        s = s.fillet_edges(ef, near=(15.0, 0.0, 10.0))
    elif kind == "chain_chamfer":
        cc = m.param("cc", 1.2)
        s = s.chamfer_edges(cc, near=(15.0, 0.0, 10.0))
    if mode == "orig":
        s = s.rotate(37.0, -23.0, 51.0)
    elif mode == "trailing_1e8":
        s = s.rotate(37.0, -23.0, 51.0).translate(1e8, -2e8, 3e8)
    else:
        s = s.translate(1e8, -2e8, 3e8).rotate(37.0, -23.0, 51.0)
    return m.compile(s)


@pytest.mark.parametrize(
    "kind",
    [
        "plain_bore",
        "rounded_bore",
        "bore_fillet",
        "bore_chamfer",
        "rounded_fillet",
        "ext_fillet",
        "chain_fillet",
        "chain_chamfer",
    ],
)
@pytest.mark.parametrize("mode", ["trailing_1e8", "post_euler_1e8"])
def test_distant_tilted_drilled_plate_closure_and_pullback_parity(kind, mode):
    p0 = _build_plate(kind, "orig")
    pf = _build_plate(kind, mode)
    theta = p0.initial_theta(dtype=torch.float64)
    c0 = p0.capture(theta, circle_segments=24)
    cf = pf.capture(theta, circle_segments=24)

    nv0, nt0, oe0, bw0, vol0, v0 = _mesh_stats(c0)
    nvf, ntf, oef, bwf, volf, vf = _mesh_stats(cf)
    assert (oe0, bw0) == (0, 0)
    assert (oef, bwf) == (0, 0)
    assert (nvf, ntf, cf.num_corners) == (nv0, nt0, c0.num_corners)
    assert abs(volf - vol0) / abs(vol0) < 1e-8
    dp = float(np.max(np.abs((vf - vf.mean(0)) - (v0 - v0.mean(0)))))
    assert dp < 1e-5

    seeding = cf.analytical_seeding_stats()
    assert cf.all_analytic()
    assert seeding["local_probe_steps"] == 0
    assert seeding["full_fallback_params"] == 0

    rng = np.random.default_rng(164)
    gv = rng.standard_normal((nv0, 3))
    gn = rng.standard_normal((c0.num_corners, 3))
    zv, zn = np.zeros_like(gv), np.zeros_like(gn)
    g0v, _ = c0.backward_with_normals_bytes(gv.tobytes(), zn.tobytes(), 1e-6)
    gfv, _ = cf.backward_with_normals_bytes(gv.tobytes(), zn.tobytes(), 1e-6)
    g0n, _ = c0.backward_with_normals_bytes(zv.tobytes(), gn.tobytes(), 1e-6)
    gfn, _ = cf.backward_with_normals_bytes(zv.tobytes(), gn.tobytes(), 1e-6)
    g0v, gfv = np.asarray(g0v, dtype=np.float64), np.asarray(gfv, dtype=np.float64)
    g0n, gfn = np.asarray(g0n, dtype=np.float64), np.asarray(gfn, dtype=np.float64)
    assert float(np.max(np.abs(gfv - g0v)) / max(1.0, float(np.max(np.abs(g0v))))) < 5e-7
    assert float(np.max(np.abs(gfn - g0n)) / max(1.0, float(np.max(np.abs(g0n))))) < 5e-7


def test_distant_bore_fillet_high_resolution_parity():
    p0 = _build_plate("bore_fillet", "orig")
    pf = _build_plate("bore_fillet", "trailing_1e8")
    theta = p0.initial_theta(dtype=torch.float64)
    c0 = p0.capture(theta, circle_segments=128)
    cf = pf.capture(theta, circle_segments=128)
    nv0, nt0, oe0, bw0, vol0, _ = _mesh_stats(c0)
    nvf, ntf, oef, bwf, volf, _ = _mesh_stats(cf)
    assert (oe0, bw0) == (0, 0)
    assert (oef, bwf) == (0, 0)
    assert (nvf, ntf) == (nv0, nt0)
    assert abs(volf - vol0) / abs(vol0) < 1e-8


def test_distant_post_origin_bore_chamfer_active_rotation_and_topo_refusal():
    m = sg.Model()
    w, d, h = m.param("w", 24.0), m.param("d", 18.0), m.param("h", 10.0)
    r, sf, ang = m.param("r", 2.2), m.param("sf", 0.65), m.param("ang", 31.0)
    b = m.cube(w, d, h) - m.cylinder(r, 18.0).translate(11.0, 8.5, -4.0)
    b = b.chamfer_edges(sf, near=(13.2, 8.5, 10.0))
    b = b.translate(1e8, -6e7, 4e7).rotate(ang, -17.0, 23.0)
    prog = m.compile(b)
    theta = prog.initial_theta(dtype=torch.float64)
    cap = prog.capture(theta, circle_segments=24)

    nv, _, oe, bw, _, verts = _mesh_stats(cap)
    assert (oe, bw) == (0, 0)
    omega = np.array([np.pi / 180.0, 0.0, 0.0])
    pi = list(prog.param_names).index("ang")
    vel = np.frombuffer(cap.forward_velocities_bytes(pi, 1e-6), dtype=np.float64).reshape(-1, 3)
    assert float(np.max(np.linalg.norm(vel - np.cross(omega, verts), axis=1))) < 1e-6

    normals = np.frombuffer(cap.corner_normals_f64_bytes(), dtype=np.float64).reshape(-1, 3)
    rng = np.random.default_rng(7)
    gn = rng.standard_normal(normals.shape)
    zv = np.zeros((nv, 3))
    g_n, _ = cap.backward_with_normals_bytes(zv.tobytes(), gn.tobytes(), 1e-6)
    exact_n = float(np.sum(gn * np.cross(omega, normals)))
    assert abs(g_n[pi] - exact_n) / max(1.0, abs(exact_n)) < 1e-7

    t_bad = theta.clone()
    t_bad[3] = 12.0
    with pytest.raises(Exception):
        cap.evaluate_frozen_f64_bytes(t_bad.tolist())
