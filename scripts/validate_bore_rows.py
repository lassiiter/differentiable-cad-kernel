"""Check moving cylinder generators through a flat bicubic roof."""

import argparse
import hashlib
import importlib.metadata
import itertools
import json
from pathlib import Path
import random
import subprocess
import tempfile

import numpy as np
import torch

import solidgrad._solidgrad
from validate_bicubic_block import roof
from validate_loft_motion import vectors
from validate_opening_replay import measure, replay, valid
from validate_roof_cuts import check, model

SEED = 842639


def cases(reserved):
    if not reserved:
        yield [8., 0., 0., 0., 0., 3., 5., 1.5, 0., 0.]
        yield [7.5, 0., 0., 0., 0., 6.1, 4.8, 1.8, 24., -37.]
        return
    rng = random.Random(SEED)
    for _ in range(12):
        yield [rng.uniform(6, 10), 0., 0., 0., 0., rng.uniform(4, 8), rng.uniform(3.5, 6.5),
               rng.uniform(.9, 2.1), rng.uniform(-55, 55), rng.uniform(-55, 55)]


def generators(x, rows):
    t = np.arange(96)/96
    q = (1-t)**2, np.sqrt(2)*t*(1-t), t*t
    a, b = (q[0]+q[1])/sum(q), (q[1]+q[2])/sum(q)
    px = x[5]+x[7]*np.concatenate([a, -b, -a, b])
    py = x[6]+x[7]*np.concatenate([b, a, -b, -a])
    height = roof([12., 10., *x[:5]], px/12, py/10)[0]
    pz = np.outer(np.linspace(0, 1, rows+1), height)
    c, d = np.cos(x[-2:]*(np.pi/180))
    s, w = np.sin(x[-2:]*(np.pi/180))
    py, pz = c*py-s*pz, s*py+c*pz
    return np.stack([d*px-w*py, w*px+d*py, pz], axis=-1).reshape(-1, 3)


def inspect(row, p, x, param):
    rows = row["rows"]
    t = torch.tensor(x, dtype=torch.float64)
    edit = t.clone()
    edit[param] += row["lift_mm"]

    def sample(u):
        return p.forward_with_normals(u, circle_segments=row["segments"], height_segments=rows,
                                      mesh_dtype=t.dtype, retain_handle=True)

    a, b = sample(t), sample(edit)
    row.update(flat=measure(*a[:4]), curved=measure(*b[:4]),
               forward=replay(a, b, edit, "control"), backward=replay(b, a, t, "control"))
    if not row["forward"]["same_indices"] or len(a[0]) != len(b[0]):
        row["error"] = "fresh wall layout changed"
        return False
    ref = generators(t.numpy(), rows)
    idx = np.concatenate([torch.cdist(torch.from_numpy(block), a[0]).argmin(1).numpy()
                          for block in np.array_split(ref, 16)])
    row["distinct"] = len(set(idx))
    if row["distinct"] != len(idx):
        return False
    position, velocity = [], []
    for u, mesh in ((t, a), (edit, b)):
        z = u.numpy()
        position.append(float(np.max(np.abs(mesh[0].numpy()[idx]-generators(z, rows)))))
        expected = generators(z + 1e-20j*np.eye(10)[param], rows).imag/1e-20
        actual = vectors(mesh[-1].handle.forward_velocities_bytes(param)).numpy()
        velocity.append(float(np.max(np.abs(actual[idx]-expected))))
    row.update(position_mm=max(position), velocity=max(velocity))
    return (row["position_mm"] < 1e-7 and row["velocity"] < 1e-7
            and all(valid(row[k]) for k in ("flat", "curved"))
            and all(row[k]["same_signature"] and row[k]["ok"] for k in ("forward", "backward")))


def run(output, reserved):
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                  occt=importlib.metadata.version("cadquery-ocp"), seed=SEED if reserved else None, rows=[])
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        for i, x in enumerate(cases(reserved)):
            param = 1+i%4
            case = dict(id=i, x=x, circle=True, param=param, tests=[], motion=False)
            p = model(x, True)
            for n, rows, h in itertools.product((24, 48), (1, 2, 4), (-1e-5, 1e-5)):
                row = dict(segments=n, rows=rows, lift_mm=h, ok=False)
                try:
                    row["ok"] = inspect(row, p, x, param)
                except Exception as exc:
                    row["error"] = repr(exc)[:400]
                case["tests"].append(row)
            try:
                case["motion"] = check(case, Path(tmp)/"row.step")
            except Exception as exc:
                case["error"] = repr(exc)[:400]
            case["ok"] = case["motion"] and all(t["ok"] for t in case["tests"])
            report["rows"].append(case)
            print(i, sum(t["ok"] for t in case["tests"]), case["motion"], case.get("error", ""), flush=True)
            output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    return all(r["ok"] for r in report["rows"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--reserved", action="store_true")
    args = parser.parse_args()
    raise SystemExit(int(not run(args.output, args.reserved)))
