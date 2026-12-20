"""Simulator-native export tests: exact mass properties, MJCF, URDF, OpenUSD + UsdPhysics."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
import torch

import solidgrad as dc

mujoco = pytest.importorskip("mujoco")
pxr = pytest.importorskip("pxr")


def _filleted_drilled_box() -> dc.CompiledProgram:
    m = dc.Model()
    sx = m.param("sx", 40.0)
    sy = m.param("sy", 30.0)
    sz = m.param("sz", 12.0)
    r_f = m.param("r_fillet", 2.0)
    r_h = m.param("r_hole", 5.0)
    body = m.cube(sx, sy, sz).fillet(r_f)
    hole = m.cylinder(r_h, sz + 2.0, segments=32).translate(sx * 0.5, sy * 0.5, -1.0)
    return m.compile(body - hole)


def _hollow_cup() -> dc.CompiledProgram:
    m = dc.Model()
    r_bot = m.param("r_bot", 30.0)
    r_top = m.param("r_top", 38.0)
    height = m.param("height", 90.0)
    wall = m.param("wall", 4.0)
    floor = m.param("floor", 6.0)
    pts = [
        (0.0, 0.0),
        (r_bot, 0.0),
        (r_top, height),
        (r_top - wall, height),
        (r_bot - wall, floor),
        (0.0, floor),
    ]
    return m.compile(m.revolve(pts, angle_deg=360.0))


def test_mass_properties_match_kernel_and_closed_form() -> None:
    # 1. Box: exact closed form for mass and inertia.
    m = dc.Model()
    prog = m.compile(m.cube(m.param("a", 40.0), m.param("b", 20.0), m.param("c", 10.0)))
    theta = prog.initial_theta(dtype=torch.float64, requires_grad=False)
    v, f, _ = prog(theta)
    rho = 2.7e-6  # kg / mm^3 (aluminium)
    mp = dc.mass_properties(v, f, density=rho)
    a, b, c = 40.0, 20.0, 10.0
    mass = rho * a * b * c
    assert abs(float(mp["mass"]) - mass) / mass < 1e-12
    np.testing.assert_allclose(mp["com"].numpy(), [a / 2, b / 2, c / 2], rtol=1e-12)
    expected_i = np.diag([mass / 12 * (b * b + c * c), mass / 12 * (a * a + c * c), mass / 12 * (a * a + b * b)])
    np.testing.assert_allclose(mp["inertia"].numpy(), expected_i, rtol=1e-10, atol=1e-12)

    # 2. Filleted, drilled box: PyTorch integrator == Rust kernel integrator.
    prog2 = _filleted_drilled_box()
    th2 = prog2.initial_theta(dtype=torch.float64, requires_grad=False)
    v2, f2, meta2 = prog2(th2, circle_segments=24, retain_handle=True)
    mp2 = dc.mass_properties(v2, f2, density=rho)
    vol_k, mass_k, com_k, inertia_k = meta2.handle.mass_properties(rho)
    assert abs(float(mp2["volume"]) - vol_k) / vol_k < 1e-12
    assert abs(float(mp2["mass"]) - mass_k) / mass_k < 1e-12
    np.testing.assert_allclose(mp2["com"].numpy(), com_k, rtol=1e-10)
    # Off-diagonals are ~1e-11 of the diagonal (pure roundoff), so compare relative to the tensor scale.
    scale = float(np.abs(np.array(inertia_k)).max())
    np.testing.assert_allclose(mp2["inertia"].numpy(), np.array(inertia_k), rtol=0.0, atol=1e-10 * scale)


def test_mass_and_inertia_are_differentiable_through_brep() -> None:
    """d(mass)/d(theta) and d(I_zz)/d(theta) through the B-rep match same-plan finite differences."""
    prog = _hollow_cup()
    theta = prog.initial_theta(dtype=torch.float64, requires_grad=True)
    v, f, meta = prog(theta, circle_segments=32, retain_handle=True)
    rho = 1.2e-6
    mp = dc.mass_properties(v, f, density=rho)
    objective = mp["mass"] + 10.0 * mp["inertia"][2, 2] + 0.1 * mp["com"][2]
    objective.backward()
    grad = theta.grad.detach().clone()

    h = 1e-6
    base = theta.detach().tolist()
    for k, name in enumerate(prog.param_names):
        tp, tm = list(base), list(base)
        tp[k] += h
        tm[k] -= h
        vals = []
        for t in (tp, tm):
            vv = torch.from_numpy(
                np.frombuffer(meta.handle.evaluate_frozen_f64_bytes(t), dtype=np.float64).reshape(-1, 3).copy()
            )
            m2 = dc.mass_properties(vv, f, density=rho)
            vals.append(float(m2["mass"] + 10.0 * m2["inertia"][2, 2] + 0.1 * m2["com"][2]))
        fd = (vals[0] - vals[1]) / (2.0 * h)
        rel = abs(float(grad[k]) - fd) / max(abs(fd), 1e-9)
        assert rel < 1e-5, f"{name}: autograd {float(grad[k])} vs FD {fd} (rel {rel:.2e})"


def _hinge_assembly() -> dc.Assembly:
    # Single Model sharing (w, d) across both base and lid via compile_many!
    m = dc.Model()
    w = m.param("w", 200.0)
    d = m.param("d", 140.0)
    hb = m.param("h_base", 15.0)
    rb = m.param("r_base", 3.0)
    hl = m.param("h_lid", 8.0)
    rl = m.param("r_lid", 2.0)
    parts = m.compile_many(
        {
            "base": m.cube(w, d, hb).fillet(rb),
            # Lid extends along -Y from the hinge line so it closes over the base.
            "lid": m.cube(w, d, hl).fillet(rl).translate(0.0, -d, 0.0),
        }
    )

    asm = dc.Assembly("laptop", fixed_base=True)
    asm.add_link("base", parts["base"], density=2700.0, color=(0.6, 0.6, 0.65, 1.0))
    asm.add_link(
        "lid",
        parts["lid"],
        density=2700.0,
        parent="base",
        origin_xyz=(0.0, 140.0, 15.0),
        origin_rpy=(math.radians(-100.0), 0.0, 0.0),
        joint=dc.Joint("revolute", axis=(1.0, 0.0, 0.0), lower=math.radians(-170.0), upper=0.0, damping=0.05),
        color=(0.2, 0.2, 0.25, 1.0),
    )
    return asm


def test_articulated_assembly_exports_load_and_simulate(tmp_path: Path) -> None:
    asm = _hinge_assembly()
    paths = asm.export_all(tmp_path)
    base_i = asm.inertial(asm.links[0])
    lid_i = asm.inertial(asm.links[1])

    # --- MJCF in MuJoCo -----------------------------------------------------
    rep = dc.validate_mjcf(paths["mjcf"], steps=800)
    assert rep["finite"], "MuJoCo simulation produced NaNs"
    assert rep["njnt"] == 1
    assert abs(rep["body_mass"]["base"] - base_i.mass) / base_i.mass < 1e-6
    assert abs(rep["body_mass"]["lid"] - lid_i.mass) / lid_i.mass < 1e-6
    # MuJoCo diagonalizes inertia; principal moments must match ours.
    np.testing.assert_allclose(np.sort(rep["body_inertia"]["lid"]), np.sort(lid_i.principal()[0]), rtol=1e-5)
    # Gravity swings the lid (opened 100 deg, past vertical) open toward the -170 deg stop.
    q_end = float(rep["qpos"][0])
    assert q_end < -0.2, f"lid should fall open under gravity, got q={q_end:.3f} rad"
    assert q_end >= math.radians(-170.0) - 0.05, "joint limit violated"

    # --- URDF through MuJoCo's URDF importer ---------------------------------
    urdf_model = mujoco.MjModel.from_xml_path(str(paths["urdf"]))
    names = [urdf_model.body(i).name for i in range(urdf_model.nbody)]
    assert "base" in names and "lid" in names
    lid_id = names.index("lid")
    assert abs(float(urdf_model.body_mass[lid_id]) - lid_i.mass) / lid_i.mass < 1e-6

    # --- OpenUSD + UsdPhysics -------------------------------------------------
    usd = dc.validate_usd(paths["usd"])
    assert usd["issues"] == [], usd["issues"]
    assert usd["rigid_bodies"] == 2
    assert usd["joints"] == 2  # root-fixed (to defaultPrim) + revolute
    assert usd["articulation_root"]
    assert usd["meters_per_unit"] == 1.0 and usd["up_axis"] == "Z"
    assert abs(usd["masses"]["lid"] - lid_i.mass) / lid_i.mass < 1e-6

    # Verify no embedded PhysicsScene inside defaultPrim and DriveAPI damping present.
    from pxr import Usd, UsdPhysics  # type: ignore[import-not-found]

    st = Usd.Stage.Open(str(paths["usd"]))
    assert not st.GetPrimAtPath("/laptop/PhysicsScene").IsValid()
    lid_j = st.GetPrimAtPath("/laptop/joints/lid_joint")
    drive = UsdPhysics.DriveAPI.Get(lid_j, "angular")
    assert drive and abs(float(drive.GetDampingAttr().Get()) - 0.05) < 1e-6

    # --- STEP per link (BOTH base and lid are now program-backed!) -------------
    assert len(paths["step"]) == 2
    for sp in paths["step"]:
        assert "ISO-10303-21;" in sp.read_text(encoding="utf-8", errors="ignore")


def test_free_floating_cup_settles_upright_in_mujoco(tmp_path: Path) -> None:
    prog = _hollow_cup()
    out = dc.export_part(prog, tmp_path, name="cup", density=1100.0, origin_xyz=(0.0, 0.0, 30.0))
    rep = dc.validate_mjcf(out["mjcf"], steps=1500)
    assert rep["finite"]
    qpos = rep["qpos"]
    # Free joint qpos = [x, y, z, qw, qx, qy, qz]. Cup should land on its base and stay upright.
    z = float(qpos[2])
    assert -0.005 < z < 0.01, f"cup base should rest on the floor, z={z:.4f} m"
    up = dc.sim.quat_to_matrix(qpos[3:7])[:, 2]
    assert up[2] > 0.995, f"cup should stay upright, local z axis = {up}"

    expected_mass = dc.Assembly("tmp", fixed_base=False)
    expected_mass.add_link("cup", prog, density=1100.0)
    cup_i = expected_mass.inertial(expected_mass.links[0])
    assert abs(float(rep["body_mass"]["cup"]) - cup_i.mass) / cup_i.mass < 1e-6
    # A hollow cup's centre of mass sits well below half its height (heavy floor, thin walls),
    # which a convex-hull inertia estimate would get wrong.
    assert 0.0 < cup_i.com[2] < 0.045
    usd = dc.validate_usd(out["usd"])
    assert usd["issues"] == [] and usd["rigid_bodies"] == 1


def test_sim_spec_hardening_prismatic_static_and_centroid_inertia(tmp_path: Path) -> None:
    # 1. Unlimited prismatic joint in URDF must NOT default to +-pi*unit_scale (+-3.14 mm)!
    m = dc.Model()
    parts = m.compile_many({"rail": m.cube(100.0, 20.0, 10.0), "slider": m.cube(20.0, 20.0, 10.0)})
    asm = dc.Assembly("stage", fixed_base=True)
    asm.add_link("rail", parts["rail"])
    asm.add_link(
        "slider",
        parts["slider"],
        parent="rail",
        origin_xyz=(0.0, 0.0, 10.0),
        joint=dc.Joint("prismatic", axis=(1.0, 0.0, 0.0)),
    )
    urdf_path = asm.export_urdf(tmp_path / "prismatic")
    urdf_txt = urdf_path.read_text(encoding="utf-8")
    assert 'lower="-1000000"' in urdf_txt and 'upper="1000000"' in urdf_txt

    # 2. Single fixed_base part without joints exports as static collider (no 0-DoF articulation).
    static_asm = dc.Assembly("table", fixed_base=True)
    static_asm.add_link("top", parts["rail"])
    usd_static = static_asm.export_usd(tmp_path / "table.usda")
    rep = dc.validate_usd(usd_static)
    assert rep["issues"] == [] and not rep["articulation_root"] and rep["rigid_bodies"] == 0

    # 3. Off-origin float32 mesh inertia stays accurate (centroid-shifted mass_properties).
    th = parts["slider"].initial_theta(dtype=torch.float32, requires_grad=False)
    v, f, _ = parts["slider"](th)
    v_far = v + torch.tensor([1e4, -2e4, 3e4], dtype=torch.float32)
    mp_near = dc.mass_properties(v, f, density=1.0)
    mp_far = dc.mass_properties(v_far, f, density=1.0)
    assert torch.allclose(mp_far["inertia"], mp_near["inertia"], rtol=1e-4, atol=1e-2)

    # 4. Invalid USD/XML names and zero joint axes fail loudly.
    with pytest.raises(ValueError, match="identifier"):
        dc.Assembly("1_bad-name")
    with pytest.raises(ValueError, match="non-zero"):
        dc.Joint("revolute", axis=(0.0, 0.0, 0.0))
