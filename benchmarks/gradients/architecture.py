"""A0 controls for comparing mesh pullbacks and continuous plate derivatives."""

from __future__ import annotations

import json
import math
from time import perf_counter_ns

import numpy as np

import solidgrad as sg
from .audit_ops import cases

CONTROLS = ("bool_diff_hole", "shared_tool", "fillet_all")
LIMITS = {
    "mesh_adjoint": 1e-8,
    "mesh_frozen_fd": 1e-5,
    "cached": 1e-10,
    "moments": 1e-8,
    "moment_jacobian": 1e-8,
    "moment_rebuild_fd": 1e-6,
    "moment_remesh": 1e-8,
}


def control(name):
    model = sg.Model()
    if name == "shared_tool":
        # The same cylinder feeds two nodes. The x parameter has opposite
        # signs on the two branches, so the total first moment is stationary.
        r = model.param("r", 1.5)
        x = model.param("x", 4.0)
        tool = model.cylinder(r, 8.0)
        left = tool.translate(x, 5.0, -1.0)
        right = tool.translate(20.0 - x, 5.0, -1.0)
        part = model.cube(20.0, 10.0, 6.0) - left - right
    else:
        part = dict(cases())[name](model)
    return model.compile(part)


def plate_reference(name, r, x):
    """Volume and raw first moments for a box minus one or two full bores."""
    paired = name == "shared_tool"
    width = 20.0 if paired else 10.0
    centers = [x, width - x] if paired else [x]
    stock = width * 10 * 6 * np.array([1, width / 2, 5, 3])
    removed = math.pi * r**2 * 6
    factors = np.array([len(centers), sum(centers), 5 * len(centers), 3 * len(centers)])
    dr = -2 * math.pi * r * 6 * factors
    dx = np.array([0, 0 if paired else -removed, 0, 0])
    return stock - removed * factors, np.stack([dr, dx])


def scaled(actual, expected):
    a, b = np.asarray(actual), np.asarray(expected)
    if a.shape != b.shape or not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise AssertionError("incompatible or nonfinite derivative data")
    return float(np.max(np.abs(a - b) / np.maximum(1.0, np.abs(b))))


def weights(cap):
    # A nonuniform loss sees opposite motions even when total volume is constant.
    return np.cos(np.arange(3 * cap.num_vertices, dtype=np.float64) * 0.37)


def check(name, h=1e-5):
    program = control(name)
    theta = program.initial_theta().tolist()
    cap = program.capture(theta)
    w = weights(cap)
    reverse, _ = cap.backward_bytes(w.tobytes())
    cached, _ = cap.backward_bytes(w.tobytes())
    forward, frozen, fresh = [], [], []
    for i in range(len(theta)):
        forward.append(w @ np.frombuffer(cap.forward_velocities_bytes(i), dtype=np.float64))
        plus, minus = theta.copy(), theta.copy()
        plus[i] += h
        minus[i] -= h
        vp = np.frombuffer(cap.evaluate_frozen_f64_bytes(plus), dtype=np.float64)
        vm = np.frombuffer(cap.evaluate_frozen_f64_bytes(minus), dtype=np.float64)
        frozen.append(w @ (vp - vm) / (2 * h))
        if name != "fillet_all":
            mp = np.array(program.capture(plus).plate_moments())
            mm = np.array(program.capture(minus).plate_moments())
            fresh.append((mp - mm) / (2 * h))
    errors = {
        "mesh_adjoint": scaled(reverse, forward),
        "mesh_frozen_fd": scaled(reverse, frozen),
        "cached": scaled(cached, reverse),
    }
    remesh_vertices = None
    if name != "fillet_all":
        value, jac = plate_reference(name, *theta)
        actual = cap.plate_moments_jacobian()
        other = program.capture(theta, circle_segments=64, height_segments=6)
        remesh_vertices = other.num_vertices
        if remesh_vertices == cap.num_vertices:
            raise AssertionError("the remesh control needs a different vertex count")
        errors.update(
            moments=scaled(cap.plate_moments(), value),
            moment_jacobian=scaled(actual, jac),
            moment_rebuild_fd=scaled(actual, fresh),
            moment_remesh=max(scaled(other.plate_moments(), value),
                              scaled(other.plate_moments_jacobian(), jac)),
        )
    for key, err in errors.items():
        if err > LIMITS[key]:
            raise AssertionError(f"{name} {key} error {err} exceeds {LIMITS[key]}")
    return {
        "params": program.param_names, "theta": theta, "step": h,
        "vertices": cap.num_vertices, "remesh_vertices": remesh_vertices,
        "faces": cap.signature.faces,
        "mesh_vjp": reverse, "errors": errors,
        # This runs synthesis again. Never count it as work done by backward.
        "diagnostic_rerun": cap.analytical_seeding_stats(),
    }


def translation_chain(count, depth):
    """Hold geometry fixed while varying parameter reuse or graph depth."""
    model = sg.Model()
    offsets = [model.param(f"dx{i}", 1.0 / depth) for i in range(count)]
    tool = model.cylinder(2.0, 12.0).translate(8.0, 7.0, -1.0)
    for i in range(depth):
        tool = tool.translate(offsets[i % count], 0.0, 0.0)
    return model.compile(model.cube(20.0, 15.0, 10.0) - tool)


def scaling_programs():
    # All translations move in x. This isolates overhead at rank one.
    result = {}
    reference = None
    for count, depth in [(1, 1), (1, 8), (1, 32), (1, 64), (8, 64), (32, 64), (64, 64)]:
        program = translation_chain(count, depth)
        cap = program.capture(program.initial_theta())
        mesh = cap.vertices_f64_bytes(), cap.triangles_u32_bytes()
        if reference is None:
            reference = mesh
        if mesh != reference:
            raise AssertionError("translation sweep changed the output mesh")
        # Every offset is used depth / count times. The removed volume is
        # constant and only its first moment along x changes.
        expected = np.zeros((count, 4))
        expected[:, 1] = -40 * math.pi * depth / count
        if scaled(cap.plate_moments_jacobian(), expected) > LIMITS["moment_jacobian"]:
            raise AssertionError(f"incorrect offset derivatives at {count=}, {depth=}")
        result[f"params{count}_depth{depth}"] = program
    return result


def measure(program, moments):
    theta = program.initial_theta().tolist()
    cap = program.capture(theta)
    data = weights(cap).tobytes()
    _, (pullback, synthesis, contraction, total) = cap.backward_bytes(data)
    _, cached = cap.backward_bytes(data)
    result = dict(build=cap.build_ms, capture=cap.capture_ms, pullback=pullback,
                  synthesis=synthesis, contraction=contraction, first=total, cached=cached[-1])
    if moments:
        start = perf_counter_ns()
        cap.plate_moments_jacobian()
        result["moment_jacobian_wall"] = (perf_counter_ns() - start) / 1e6
    return result


if __name__ == "__main__":
    checks = {name: check(name) for name in CONTROLS}
    programs = {name: control(name) for name in CONTROLS}
    programs.update(scaling_programs())
    samples = {name: [] for name in programs}
    for repeat in range(17):
        for name in programs if repeat % 2 == 0 else reversed(programs):
            times = measure(programs[name], name != "fillet_all")
            if repeat >= 2:
                samples[name].append(times)
    print(json.dumps(dict(limits=LIMITS, checks=checks, samples_ms=samples), allow_nan=False))
