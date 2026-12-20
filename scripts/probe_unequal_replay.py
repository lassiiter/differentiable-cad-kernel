"""Separate fresh index changes, frozen correspondence failures and smooth probes."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import torch

import solidgrad._solidgrad
from validate_loft_motion import vectors
from validate_opening_replay import measure, valid
from validate_paired_squares import model


def projected_areas(points, faces, theta):
    # Signed areas along the rotated stock Z axis on the caps.
    x, z = torch.deg2rad(theta[-2:])
    axis = torch.stack((x.sin()*z.sin(), -x.sin()*z.cos(), x.cos()))
    a, b, c = points[faces.long()].unbind(1)
    return (torch.cross(b-a, c-a, dim=1) @ axis)/2


def check(case, details=False, *, volumes=False):
    p = model(case["x"], case["reverse"], disk="both")
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=24, mesh_dtype=u.dtype, retain_handle=True)

    v, f, n, a, _, meta = sample(t)
    if details:
        from validate_bore_correspondence import match, stations
        indices = match(v, stations(case["x"]))
    for delta in (1e-5, 5e-6):
        for i, d in enumerate(torch.eye(len(t), dtype=t.dtype)):
            for sign in (1, -1):
                edit = t + sign*delta*d
                row = dict(delta=sign*delta, parameter=i)
                try:
                    z, g, m, b, _, info = sample(edit)
                    fresh = measure(z, g, m, b)
                    row.update(fresh=valid(fresh),
                               signature=info.signature == meta.signature, faces=torch.equal(f, g),
                               corners=torch.equal(a, b), counts=[len(z), len(m)])
                    if details:
                        expected = torch.from_numpy(stations(edit.tolist()))
                        row["fresh_station_mm"] = float((z[indices]-expected).abs().max())
                        if f.shape == g.shape and (f != g).any():
                            changed = (f != g).any(dim=1)
                            old, new = f[changed], g[changed]
                            if torch.isin(torch.cat((old, new)), torch.tensor(indices)).all():
                                row["changed_caps"] = dict(
                                    captured_mm2=projected_areas(v, old, t).tolist(),
                                    stale_mm2=projected_areas(z, old, edit).tolist(),
                                    fresh_mm2=projected_areas(z, new, edit).tolist())
                except Exception as exc:
                    row["fresh_error"] = repr(exc)[:320]
                try:
                    q = vectors(meta.handle.evaluate_frozen_f64_bytes(edit.tolist()))
                    h = vectors(meta.handle.evaluate_frozen_normals_f64_bytes(edit.tolist()))
                    frozen = measure(q, f, h, a)
                    row.update(frozen=valid(frozen))
                    if details and "fresh_station_mm" in row:
                        row.update(frozen_station_mm=float((q[indices]-expected).abs().max()),
                                   volume_delta_mm3=fresh["signed_mm3"]-frozen["signed_mm3"],
                                   changed_triangles=int((f != g).any(dim=1).sum()) if f.shape == g.shape else None)
                        if volumes:
                            row.update(fresh_mm3=fresh["signed_mm3"], frozen_mm3=frozen["signed_mm3"])
                    if row.get("faces") and row.get("corners"):
                        row.update(position_mm=float((z-q).abs().max()), normal=float((m-h).abs().max()))
                except Exception as exc:
                    row["replay_error"] = repr(exc)[:320]
                    if details:
                        for name, fn in (("positions", meta.handle.evaluate_frozen_f64_bytes),
                                         ("normals", meta.handle.evaluate_frozen_normals_f64_bytes)):
                            try:
                                fn(edit.tolist())
                                row[name] = "returned"
                            except Exception as error:
                                row[name] = repr(error)[:320]
                yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--failures", action="store_true", help="diagnose every failed reserved bore case")
    parser.add_argument("--group", choices=("reserved", "confirmation", "audit", "verification"), default="reserved",
                        help="ordered study to diagnose with --failures")
    args = parser.parse_args()
    if args.group != "reserved" and not args.failures:
        parser.error("--group requires --failures")
    output = args.output
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(), rows=[])
    source = args.group+".json" if args.failures else "unequal-motion.json"
    cases = json.loads((output.parent/source).read_text())["rows"]
    if args.failures:
        if len(cases) != 32:
            raise ValueError("expected 32 complete ordered cases")
        cases = [r for r in cases if not r["ok"]]
        if not cases:
            output.write_text(json.dumps(report, indent=2)+"\n")
    elif len(cases) != 6:
        raise ValueError("run probe_unequal_motion.py first")
    key = "id" if args.failures else "angle_deg"
    for case in cases:
        rows = list(check(case, args.failures, volumes=args.group in ("confirmation", "audit", "verification")))
        report["rows"].append({"x": case["x"], "reverse": case["reverse"], key: case[key], "edits": rows})
        output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(case[key], case["reverse"],
              Counter((r.get("fresh"), r.get("faces"), r.get("frozen")) for r in rows), flush=True)
