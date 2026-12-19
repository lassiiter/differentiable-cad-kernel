"""Audit both native f32 through-cut assemblers on rigidly rotated stock."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess

import numpy as np

from validate_roof_cuts import moments


SEED = 482193


def cases(reserved):
    if not reserved:
        for width in (8., 12., 20., 24., 30., 40., 60.):
            for gap in (3.1e-5, 1.1e-5):
                yield dict(width=width, depth=10., height=8., lifts=[2.]*4, rx=25., rz=-30.,
                           cx=width-2-gap, cy=5., radius=2., gap=gap, side="right")
        return
    rng = random.Random(SEED)
    for i in range(16):
        w, d, h = rng.uniform(8, 60), rng.uniform(8, 20), rng.uniform(6, 10)
        lifts = [rng.uniform(-2, 2) for _ in range(4)]
        rx, rz = rng.uniform(-55, 55), rng.uniform(-55, 55)
        r, offset = rng.uniform(1.3, 2.2), rng.uniform(-.8, .8)
        gap = math.exp(rng.uniform(math.log(1.1e-5), math.log(.003)))
        side = ("right", "top", "left", "bottom")[i % 4]
        cx = {"right": w-r-gap, "left": r+gap}.get(side, w/2+offset)
        cy = {"top": d-r-gap, "bottom": r+gap}.get(side, d/2+offset)
        yield dict(width=w, depth=d, height=h, lifts=lifts, rx=rx, rz=rz, cx=cx, cy=cy,
                   radius=r, gap=gap, side=side)


def call(binary, case, flag="--audit"):
    result = subprocess.run([binary, flag], input=json.dumps(case), text=True, capture_output=True)
    if result.returncode:
        raise ValueError(result.stderr[-500:])
    return json.loads(result.stdout)


def unpack(data):
    # serde prints the shortest decimal that round trips through f32.
    v = np.array(data["vertices"], np.float32).reshape(-1, 3).astype(float)
    f = np.array(data["indices"], np.int64).reshape(-1, 3)
    roof = np.array(data["owners"]) == data["roof"]
    boundary = np.intersect1d(f[roof], f[~roof])
    return v, f, roof, boundary


def measure(case, data, previous):
    v, f, roof, boundary = unpack(data)
    a, b, c = v[f].transpose(1, 0, 2)
    tri = np.cross(b-a, c-a)
    signed = tri[roof] @ data["axis"] / 2
    volume = (a*tri).sum()/6
    x = [case["height"], *case["lifts"], case["cx"], case["cy"], case["radius"],
         case["rx"], case["rz"]]
    exact = moments(x, case["circle"], case["width"], case["depth"])[0]
    longest2 = np.maximum.reduce([(e[roof]**2).sum(1) for e in (b-a, c-b, a-c)])
    twice_area = np.linalg.norm(tri, axis=1)
    aspect = None if (twice_area[roof] == 0).any() else float((longest2/twice_area[roof]).max())
    edges = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
    ids = edges[:, 0]*len(v)+edges[:, 1]
    rev = edges[:, 1]*len(v)+edges[:, 0]
    closed = len(np.unique(ids)) == len(ids) and np.array_equal(np.sort(ids), np.sort(rev))
    owners = np.array(data["owners"])
    complete = np.array_equal(np.unique(owners), np.arange(data["faces"]))
    same_boundary = len(boundary) == 4*case["segments"]+data["rim"]
    row = dict(same_buffers=data["same"], paired=closed, all_faces=complete,
               vertices=len(v), triangles=len(f), roof_triangles=int(roof.sum()),
               shared=len(boundary), complete_boundary=same_boundary,
               nonpositive=int((signed <= 0).sum()), degenerate=int((twice_area <= 0).sum()),
               min_projected_mm2=float(signed.min()), max_aspect=aspect,
               signed_mm3=float(volume), exact_mm3=float(exact), relative=float(abs(volume/exact-1)))
    ok = (closed and complete and same_boundary and data["same"] and row["nonpositive"] == 0
          and row["degenerate"] == 0 and volume > 0 and (case["segments"] < 48 or row["relative"] < .01))
    if previous:
        old, faces, top, shared = unpack(previous)
        protected = np.unique(faces[~top])
        preserved = (np.array_equal(boundary, shared) and data["owners"] == previous["owners"]
                     and np.array_equal(f[~roof], faces[~top]) and np.array_equal(v[protected], old[protected]))
        row.update(preserved=preserved, max_motion_mm=float(np.linalg.norm(old-v, axis=1).max()),
                   changed_triangles=int((f != faces).any(1).sum()))
        ok = ok and preserved
    return dict(row, ok=bool(ok))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_opening_mesh"))
    parser.add_argument("--previous", type=Path)
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--timing", action="store_true")
    args = parser.parse_args()
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    rows = []
    report = dict(revision=revision, sha256=sha(args.binary), seed=SEED if args.reserved else None,
                  previous=sha(args.previous) if args.previous else None, rows=rows)
    for i, stock in enumerate(cases(args.reserved)):
        for circle in (False, True):
            for n in (24, 48):
                case = dict(stock, circle=circle, segments=n)
                row = dict(id=i, case=case, ok=False)
                try:
                    if args.timing:
                        pair = [("after", args.binary), ("before", args.previous)]
                        for key, binary in (pair if len(rows) % 2 else pair[::-1]):
                            if binary:
                                row[key] = call(binary, case, "--time")
                        row["ok"] = True
                    else:
                        data = call(args.binary, case)
                        previous = call(args.previous, case) if args.previous else None
                        row.update(measure(case, data, previous))
                except Exception as exc:
                    row["error"] = repr(exc)[:600]
                rows.append(row)
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    passed = sum(r["ok"] for r in rows)
    print(passed, "/", len(rows))
    return int(passed != len(rows))


if __name__ == "__main__":
    raise SystemExit(main())
