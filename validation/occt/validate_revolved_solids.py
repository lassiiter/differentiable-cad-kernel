"""CPU comparison of native mesh derivatives and STEP against OpenCASCADE.

Run with the SolidGrad extension, CadQuery, PyTorch and NumPy installed. A nonzero
exit after writing the report signals one or more failing comparisons.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import re
import tempfile

import cadquery as cq
import solidgrad
import numpy as np
import torch


SCALES = (0.25, 1.0, 4.0)
CASES = (
    "box",
    "cylinder",
    "frustum",
    "revolved_cylinder",
    "revolved_frustum",
    "tube",
    "straight_cup",
    "flared_cup",
    "tilted_cup",
    "narrow_cup",
)
STEPS = (1e-5, 5e-5, 1e-4)
FROZEN_STEPS = (1e-7, 2e-7, 4e-7)
SEGMENTS = 96
LIMITS = dict(
    step_volume_rel=1e-6,
    step_center_mm_per_scale=1e-5,
    mesh_volume_rel=0.001,
    mesh_center_mm_per_scale=0.01,
    grad_atol=2e-5,
    grad_rtol=2e-4,
    occt_grad_atol=0.0005,
    occt_grad_rtol=0.002,
)


def profile(kind, values):
    base, rim, height, wall, floor, _, _ = values
    if kind in ("revolved_cylinder", "straight_cup", "tube"):
        rim = base
    if kind == "tube":
        return [(base, 0), (base, height), (base - wall, height), (base - wall, 0)]
    points = [(0, 0), (base, 0), (rim, height)]
    if kind.endswith("_cup"):
        # Constant radial wall thickness above the floor.
        inside = base + (rim - base) * floor / height - wall
        points += [(rim - wall, height), (inside, floor), (0, floor)]
    else:
        points += [(0, height)]
    return points


def build(kind, scale, model=None, theta=None):
    """Native and OCCT implementations share dimensions and a meridian."""
    base, rim = (35.0, 24.0) if kind == "narrow_cup" else (25.0, 37.0)
    vals = [base, rim, 78.0, 2.6, 4.0, 7.0, 13.0]
    if theta is not None:
        vals = [v * t for v, t in zip(vals, theta)]
    b, r, h, wall, floor, tx, angle = [v * scale for v in vals[:6]] + [vals[-1]]
    if kind == "box":
        return model.cube(b, r, h) if model else cq.Solid.makeBox(b, r, h)
    if kind == "cylinder":
        return model.cylinder(b, h) if model else cq.Solid.makeCylinder(b, h)
    if kind == "frustum":
        return model.cone(b, r, h) if model else cq.Solid.makeCone(b, r, h)
    points = profile(kind, [b, r, h, wall, floor, tx, angle])
    if model:
        result = model.revolve(points)
        if kind == "tilted_cup":
            result = result.rotate(angle, 0.0, 0.0).translate(tx, -3 * scale, 4 * scale)
    else:
        result = (
            cq.Workplane("XZ")
            .polyline(points)
            .close()
            .revolve(360, (0, 0), (0, 1))
            .val()
        )
        if kind == "tilted_cup":
            result = result.rotate((0, 0, 0), (1, 0, 0), angle).translate(
                (tx, -3 * scale, 4 * scale)
            )
    return result


def mass_properties(v, f):
    tri = v[f.long()]
    weights = (tri[:, 0] * torch.cross(tri[:, 1], tri[:, 2], dim=-1)).sum(-1) / 6
    volume = weights.sum()
    center = (weights[:, None] * tri.sum(1)).sum(0) / (4 * volume)
    return volume, center


def geometry_check(kind, scale, folder):
    reference = build(kind, scale)
    assert reference.isValid() and len(reference.Solids()) == 1
    target_volume = reference.Volume()
    target_center = np.array(reference.Center().toTuple())
    row = dict(
        case=kind,
        scale=scale,
        reference_volume_mm3=target_volume,
        reference_center_mm=target_center.tolist(),
    )
    m = solidgrad.Model()
    p = m.compile(build(kind, scale, m))
    theta = p.initial_theta()
    v, f, _ = p.forward(theta, circle_segments=SEGMENTS, height_segments=2)
    volume, center = mass_properties(v, f)
    mesh_rel = abs(float(volume) / target_volume - 1)
    mesh_gap = float(np.linalg.norm(center.detach().numpy() - target_center))
    row["mesh"] = dict(
        volume_rel=mesh_rel,
        center_error_mm=mesh_gap,
        ok=mesh_rel < LIMITS["mesh_volume_rel"]
        and mesh_gap < LIMITS["mesh_center_mm_per_scale"] * scale,
    )
    step = dict(ok=False)
    row["step"] = step
    try:
        path = p.export_step(theta, folder / "test.step")
        text = path.read_text()
        zeros = [
            x
            for x in re.findall(r"= VECTOR\([^;]+?,\s*([-+.0-9Ee]+)\);", text)
            if float(x) == 0
        ]
        step.update(circles=text.count("= CIRCLE("), zero_vectors=len(zeros))
        imported = cq.importers.importStep(str(path))
        bodies = [s for part in imported.vals() for s in part.Solids()]
        valid = all(part.isValid() for part in imported.vals()) and len(bodies) == 1
        step.update(solids=len(bodies), valid_single=valid)
        if valid:
            body = bodies[0]
            relative = abs(body.Volume() / target_volume - 1)
            shift = float(
                np.linalg.norm(np.array(body.Center().toTuple()) - target_center)
            )
            step.update(
                volume_rel=relative,
                center_error_mm=shift,
                ok=relative < LIMITS["step_volume_rel"]
                and shift < LIMITS["step_center_mm_per_scale"] * scale,
            )
    except Exception as exc:
        step.update(error=type(exc).__name__, detail=str(exc))
    return row


def gradient_check(scale, *, external_pose):
    # Use dimensionless multipliers so finite-difference steps have the same
    # fractional size for every dimension and at every physical scale.
    names = ["base", "rim", "height", "wall", "floor", "translate_x", "tilt_x"]
    model = solidgrad.Model()
    count = 5 if external_pose else 7
    params = [model.param(k, 1.0) for k in names[:count]]
    shape = "flared_cup" if external_pose else "tilted_cup"
    program = model.compile(build(shape, scale, model, params + [1.0] * (7 - count)))
    assert list(program.param_names) == names[:count]
    theta = torch.ones(7, dtype=torch.float64, requires_grad=True)

    def measure(x, v, f, n, attr):
        if external_pose:
            angle = torch.deg2rad(x[6] * 13.0) * x.new_tensor([1.0, 0.0, 0.0])
            offset = (
                torch.stack([7 * x[5], x.new_tensor(-3.0), x.new_tensor(4.0)]) * scale
            )
            v = solidgrad.apply_rigid_transform(v, offset, angle)
            n = solidgrad.apply_rigid_transform(n, rotvec=angle)
        volume, center = mass_properties(v / scale, f)
        # Index-invariant averages of the actual split-corner normals.
        orientation = (
            (n[attr.long()] @ n.new_tensor([0.31, -0.43, 0.83])).square().mean()
        )
        return torch.stack(
            [volume / 1e5, center[0] / 100, center[2] / 100, orientation]
        )

    settings = dict(circle_segments=SEGMENTS, height_segments=2)
    v, f, n, attr, _, meta = program.forward_with_normals(
        theta[:count], retain_handle=True, **settings
    )
    y = measure(theta, v, f, n, attr)
    jacobian = torch.stack(
        [torch.autograd.grad(yi, theta, retain_graph=True)[0] for yi in y]
    ).numpy()

    def fresh_objectives(x):
        a, b, c, d, _, _ = program.forward_with_normals(
            x[:count], expected_signature=meta.signature, **settings
        )
        return measure(x, a, b, c, d)

    def frozen_objectives(x):
        def field(evaluate):
            buf = evaluate(x[:count].tolist())
            return torch.from_numpy(
                np.frombuffer(buf, dtype=np.float64).reshape(-1, 3).copy()
            )

        return measure(
            x,
            field(meta.handle.evaluate_frozen_f64_bytes),
            f,
            field(meta.handle.evaluate_frozen_normals_f64_bytes),
            attr,
        )

    def reference(x):
        s = build("tilted_cup", scale, theta=x.tolist())
        assert s.isValid() and len(s.Solids()) == 1
        center = s.Center()
        return np.array(
            [
                s.Volume() / scale**3 / 1e5,
                center.x / scale / 100,
                center.z / scale / 100,
            ]
        )

    rows = []
    with torch.no_grad():
        for i, name in enumerate(names):
            analytic = jacobian[:, i]
            fresh = []
            frozen = []
            occt = []
            for h in STEPS:
                delta = torch.zeros_like(theta)
                delta[i] = h
                plus, minus = theta + delta, theta - delta
                fresh.append(
                    (
                        (fresh_objectives(plus) - fresh_objectives(minus)) / (2 * h)
                    ).tolist()
                )
                occt.append(((reference(plus) - reference(minus)) / (2 * h)).tolist())
            # Frozen correspondence has a displacement limit in mm.
            for h in FROZEN_STEPS:
                delta = torch.zeros_like(theta)
                delta[i] = h
                plus, minus = theta + delta, theta - delta
                frozen.append(
                    (
                        (frozen_objectives(plus) - frozen_objectives(minus)) / (2 * h)
                    ).tolist()
                )
            match = np.isclose(
                fresh, analytic, atol=LIMITS["grad_atol"], rtol=LIMITS["grad_rtol"]
            )
            same_plan = np.isclose(
                frozen, analytic, atol=LIMITS["grad_atol"], rtol=LIMITS["grad_rtol"]
            )
            independent = np.isclose(
                occt,
                analytic[:3],
                atol=LIMITS["occt_grad_atol"],
                rtol=LIMITS["occt_grad_rtol"],
            )
            rows.append(
                dict(
                    parameter=name,
                    native=analytic.tolist(),
                    fresh_fd=fresh,
                    frozen_fd=frozen,
                    occt_fd=occt,
                    fresh_ok=match.all(axis=0).tolist(),
                    frozen_ok=same_plan.all(axis=0).tolist(),
                    occt_ok=independent.all(axis=0).tolist(),
                    ok=bool(match.all() and same_plan.all() and independent.all()),
                )
            )
    return dict(
        scale=scale,
        pose="external" if external_pose else "internal",
        objective_values=y.detach().tolist(),
        rows=rows,
    )


def main(path):
    torch.set_num_threads(1)
    versions = {
        name: importlib.metadata.version(name)
        for name in ("numpy", "torch", "cadquery", "cadquery-ocp")
    }
    module = Path(solidgrad._solidgrad.__file__)
    data = dict(
        versions=versions,
        extension_sha256=hashlib.sha256(module.read_bytes()).hexdigest(),
        limits=LIMITS,
        segments=SEGMENTS,
        steps=STEPS,
        frozen_steps=FROZEN_STEPS,
        objectives=["volume", "centroid_x", "centroid_z", "normal_projection_squared"],
        solids=[],
        derivatives=[],
    )
    with tempfile.TemporaryDirectory() as tmp:
        for scale in SCALES:
            for kind in CASES:
                row = geometry_check(kind, scale, Path(tmp))
                data["solids"].append(row)
                print(scale, kind, row["mesh"]["ok"], row["step"], flush=True)
            for external in (False, True):
                grad = gradient_check(scale, external_pose=external)
                data["derivatives"].append(grad)
                print(
                    scale,
                    grad["pose"],
                    [(r["parameter"], r["ok"]) for r in grad["rows"]],
                    flush=True,
                )
    failures = [
        (r["case"], r["scale"], field)
        for r in data["solids"]
        for field in ("mesh", "step")
        if not r[field]["ok"]
    ]
    failures.extend(
        (r["parameter"], d["scale"], "derivative_" + d["pose"])
        for d in data["derivatives"]
        for r in d["rows"]
        if not r["ok"]
    )
    data["failures"] = failures
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(f"{len(failures)} failing comparisons. Report saved to {path}")
    return int(bool(failures))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    raise SystemExit(main(parser.parse_args().output))
