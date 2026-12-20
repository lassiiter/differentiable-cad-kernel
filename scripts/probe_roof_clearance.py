"""Explore right-edge clearance using the same reference as the through-cut study."""

import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import subprocess
import tempfile

import torch

import solidgrad._solidgrad
from validate_roof_cuts import check, model


def inspect_mesh(row):
    """Separate B-rep signature, mesh connectivity and geometry from backward."""
    p = model(row["x"], row["circle"])
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    dh = torch.zeros_like(t)
    dh[0] = 1e-5
    for count in (24, 48):
        info = row[str(count)] = {}
        try:
            def sample(theta):
                v, f, n, attr, _, meta = p.forward_with_normals(
                    theta, circle_segments=count, mesh_dtype=t.dtype)
                a, b, c = v[f.long()].unbind(1)
                tri = torch.cross(b-a, c-a, dim=1)
                edges = torch.cat([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]]).long()
                idx = edges[:, 0]*len(v)+edges[:, 1]
                rev = edges[:, 1]*len(v)+edges[:, 0]
                data = dict(vertices=len(v), triangles=len(f),
                            closed=torch.equal(idx.sort().values, rev.sort().values) and len(idx.unique()) == len(idx),
                            bad=int(((tri[:, None]*n[attr.long()]).sum(-1) <= 0.).any(1).sum()),
                            signed_mm3=float((a*tri).sum()/6))
                return data, f, meta.signature

            info["base"], faces, sig = sample(t)
            for key, d in (("plus", dh), ("minus", -dh)):
                info[key], edited, signature = sample(t+d)
                info[key].update(same_signature=signature == sig,
                                 same_indices=torch.equal(faces, edited))
        except Exception as exc:
            info["error"] = repr(exc)[:400]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mesh", action="store_true")
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), rows=[])
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        for i, gap in enumerate((.5, .12, .03, .003, .00003, .000005)):
            for circle in (False, True):
                # The edit in check() grows the radius by the distance it
                # shifts the center left, preserving the right-hand gap.
                x = [8., 2., 2., 2., 2., 10.-gap, 5., 2., 0., 0.]
                row = dict(id=i, gap_mm=gap, circle=circle, x=x)
                if args.mesh:
                    inspect_mesh(row)
                else:
                    row["ok"] = False
                    try:
                        row["ok"] = check(row, Path(tmp)/"cut.step")
                    except Exception as exc:
                        row["error"] = repr(exc)[:400]
                    print(gap, circle, row["ok"], row.get("error", ""), flush=True)
                report["rows"].append(row)
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
