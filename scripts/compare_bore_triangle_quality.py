"""Measure projected triangle changes between two builds on identical bore inputs."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import torch

import solidgrad._solidgrad
from check_bore_study import require
from validate_bore_correspondence import AUDIT, CONFIRMATION, SEED, layouts
from validate_opening_replay import measure, valid
from validate_paired_squares import model


def capture(p, n):
    t = p.initial_theta(dtype=torch.float64, requires_grad=False)
    v, f, normals, attrs, *_ = p.forward_with_normals(
        t, circle_segments=n, mesh_dtype=t.dtype, retain_handle=True)
    require(valid(measure(v, f, normals, attrs)), "invalid mesh")
    # Canonical vertex numbers and cyclic orders, retaining winding.
    points, indices = np.unique(v.numpy(), axis=0, return_inverse=True)
    require(len(points) == len(v), "duplicate vertex")
    faces = indices.reshape(-1)[f.numpy()]
    start = faces.argmin(axis=1)[:, None]
    triangles = np.take_along_axis(faces, (start+np.arange(3)) % 3, axis=1)
    return points, triangles


def difference(points, before, after, pose):
    rx, rz = np.deg2rad(pose)
    u, v = np.cos(rx), np.sin(rx)
    c, s = np.cos(rz), np.sin(rz)
    xy = points @ np.array([[c, -u*s], [s, u*c], [0., v]])

    def summarize(faces):
        a, b, c = xy[np.array(sorted(faces))].transpose(1, 0, 2)
        ab, ac = b-a, c-a
        twice = ab[:, 0]*ac[:, 1]-ab[:, 1]*ac[:, 0]
        lengths = np.sum(ab**2+ac**2+(c-b)**2, axis=1)
        ratio = 2*np.sqrt(3)*abs(twice)/lengths
        require(ratio.min() > 0., "a changed triangle has zero projected area")
        return dict(roof=int((twice > 0.).sum()), base=int((twice < 0.).sum()),
                    min_area_mm2=float(abs(twice).min()/2), min_ratio=float(ratio.min()),
                    median_ratio=float(np.median(ratio)), inverse_sum=float(np.sum(1./ratio)))

    old, new = (set(map(tuple, f.tolist())) for f in (before, after))
    require(len(old) == len(new) == len(before) == len(after), "changed face count or duplicate")
    if old == new:
        return dict(changed=0)
    return dict(changed=len(old-new), previous=summarize(old-new), candidate=summarize(new-old))


def run(folder, output):
    digest = hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest()
    header = folder/"source.json"
    if output is None:
        folder.mkdir()
    else:
        baseline = json.loads(header.read_text())
        require(baseline["sha256"] != digest, "same extension")
        report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                      sha256=digest, previous=baseline, rows=[])
    for group, seed in (("dev", None), ("reserved", SEED), ("confirmation", CONFIRMATION), ("audit", AUDIT)):
        for i, x in enumerate(layouts(seed is not None, seed)):
            for reverse in (False, True):
                p = model(x, reverse=reverse, disk="both")
                for n in (24, 48):
                    key = f"{group}-{i}-{int(reverse)}-{n}"
                    path = folder/(key+".npz")
                    points, faces = capture(p, n)
                    if output is None:
                        np.savez(path, points=points, faces=faces, x=x)
                        continue
                    with np.load(path) as raw:
                        require(np.array_equal(raw["x"], x) and np.array_equal(points, raw["points"]), key)
                        result = difference(points, raw["faces"], faces, x[-2:])
                    report["rows"].append(dict(group=group, id=i, reverse=reverse, segments=n, x=x,
                                               vertices=len(points), triangles=len(faces), **result))
            print(group, i, flush=True)
            if output is not None:
                output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    if output is None:
        header.write_text(json.dumps(dict(sha256=digest), indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--compare", type=Path, help="write comparison JSON instead of saving the baseline")
    args = parser.parse_args()
    run(args.folder, args.compare)
