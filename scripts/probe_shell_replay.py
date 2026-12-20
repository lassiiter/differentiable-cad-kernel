"""Separate open-box layout changes from face and vertex motion errors."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess

import numpy as np
import torch

import solidgrad._solidgrad
from validate_loft_motion import vectors
from validate_opening_replay import measure, valid
from validate_shell_faces import direction, model, rotation, stocks


def corners(x, pose, side):
    bits = np.array(list(itertools.product((0, 1), repeat=3)))
    outer = bits*x[:3]
    signs = 1-2*bits
    shift = np.where(signs == -direction(side), 0, signs)
    return np.vstack([outer, outer+x[3]*shift]) @ rotation(pose).T


def check(row, probe_h=1e-6, retain_for_grad=False):
    x, pose, side = row["x"], row["pose"], row["id"] % 6
    p = model(x, pose, side, "name")
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=24, mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, a, _, meta = sample(t)
    ref = torch.from_numpy(corners(x, pose, side))
    idx = torch.cdist(ref, v).argmin(1)
    if len(v) != 16 or idx.unique().numel() != 16 or not valid(measure(v, f, n, a)):
        raise ValueError("expected a closed shell with 16 distinct corners")
    row["corner_mm"] = float((ref-v[idx]).abs().max())
    # retain_handle alone preserves the frozen plan. Keep the original
    # full-rebuild diagnostic and measure retained seeding separately.
    handle = meta.handle
    if retain_for_grad:
        handle = p.capture(t, circle_segments=24)
        if not handle.same_mesh_layout(meta.handle):
            raise ValueError("retained capture layout differs")
        row["seeding"] = handle.analytical_seeding_stats(probe_h)
    velocity = []
    for param, e in enumerate(np.eye(4)):
        exact = corners(x+1e-20j*e, pose, side).imag/1e-20
        actual = vectors(handle.forward_velocities_bytes(param, probe_h))[idx].numpy()
        velocity.append(float(np.abs(exact-actual).max()))
    row["velocity"] = velocity
    for i, delta in itertools.product(range(4), (1e-5, -1e-5, 5e-6, -5e-6)):
        edit = dict(parameter=i, delta=delta, ok=False)
        u = t.clone()
        u[i] += delta
        ref = torch.from_numpy(corners(u.numpy(), pose, side))
        try:
            z, g, h, b, _, other = sample(u)
            edit.update(signature=other.signature == meta.signature, faces=torch.equal(g, f),
                        corners=torch.equal(a, b), fresh=valid(measure(z, g, h, b)),
                        fresh_mm=float((z[idx]-ref).abs().max()))
            q = vectors(meta.handle.evaluate_frozen_f64_bytes(u.tolist()))
            r = vectors(meta.handle.evaluate_frozen_normals_f64_bytes(u.tolist()))
            edit.update(frozen=valid(measure(q, f, r, a)), frozen_mm=float((q[idx]-ref).abs().max()),
                        position_mm=float((z-q).abs().max()), normal=float((h-r).abs().max()))
            edit["same_mesh_layout"] = meta.handle.same_mesh_layout(other.handle)
            if not edit["faces"] and f.shape == g.shape:
                owners = np.frombuffer(meta.handle.triangle_faces_u32_bytes(), np.uint32)
                changed = np.unique(owners[(g != f).any(dim=1).numpy()])
                mask = np.isin(owners, changed)
                edit.update(changed_faces=changed.tolist(), before=f[mask].tolist(), after=g[mask].tolist(),
                            same_owners=meta.handle.triangle_faces_u32_bytes()
                            == other.handle.triangle_faces_u32_bytes())
            edit["ok"] = (edit["same_mesh_layout"]
                          and all(edit[k] for k in ("signature", "faces", "corners", "fresh", "frozen"))
                          and max(edit[k] for k in ("fresh_mm", "frozen_mm", "position_mm", "normal")) < 1e-7)
        except Exception as exc:
            edit["error"] = repr(exc)[:400]
        row["edits"].append(edit)
    return max(row["corner_mm"], *velocity) < 1e-7 and all(e["ok"] for e in row["edits"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--probe-h", type=float, default=1e-6)
    parser.add_argument("--retain-for-grad", action="store_true")
    args = parser.parse_args()
    report = dict(probe_h=args.probe_h, retain_for_grad=args.retain_for_grad,
                  revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  reserved=args.reserved, rows=[])
    for i, (x, pose) in enumerate(stocks(args.reserved)):
        row = dict(id=i, x=x, pose=pose, ok=False, edits=[])
        try:
            row["ok"] = check(row, args.probe_h, args.retain_for_grad)
        except Exception as exc:
            row["error"] = repr(exc)[:400]
        report["rows"].append(row)
        print(i, row["ok"], sum(e["ok"] for e in row["edits"]), row.get("error", ""), flush=True)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    raise SystemExit(int(not all(row["ok"] for row in report["rows"])))
