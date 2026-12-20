"""Stress the ordinary f32 rim and cap mesh independently of frozen grid availability."""

import argparse
import hashlib
import json
from pathlib import Path
import random
import subprocess
import tempfile

import torch

import solidgrad._solidgrad
from probe_array_spacing import cases as original, model, screen
from validate_bore_arrays import motion, native, RESOLUTIONS
from validate_opening_replay import measure, valid

SEED = 716493
REFUSAL = "multiple openings require a conforming trimmed graph grid"


def cases(reserved):
    rng = random.Random(SEED) if reserved else None
    for row in original():
        if reserved:
            x = row["x"]
            x[:5] = [rng.uniform(7., 9.), *(rng.uniform(-1., 1.) for _ in range(4))]
            x[-2:] = [rng.uniform(-45., 45.) for _ in range(2)]
            rng.shuffle(row["order"])
        yield row


def check_mesh(r):
    data = r["result"]
    return (r["step"]["ok"] and data["loops"] == 2 and data["stations"] == 0
            and all(q["segments"] == n and q["faces"] == 10 and q["same_buffers"] and q["complete"]
                    and q["paired"] and q["shared"] == 4*(384+n) and q["min_cos"] > 0
                    and q["min_area_mm2"] > 0 and q["disagree"] == 0
                    for n, q in zip(RESOLUTIONS, data["rows"], strict=True)))


def run(row, path, binary, probe_motion):
    screen(row, path)
    p = model(row["x"], row["order"])
    native(row, p, binary)
    row["mesh_ok"] = check_mesh(row)
    for n, mesh in zip(RESOLUTIONS, row["result"]["rows"], strict=True):
        q = row[str(n)]
        if not q["ok"]:
            q["refused"] = REFUSAL in q.get("error", "") and REFUSAL in mesh.get("capture_error", "")
            continue
        t = p.initial_theta(dtype=torch.float64)
        v, f, m, a, *_ = p.forward_with_normals(t, circle_segments=n, mesh_dtype=t.dtype)
        q["rounded"] = measure(v.detach().float().double(), f, m.detach(), a)
        if probe_motion:
            q["motion"] = dict(x=row["x"], order=row["order"])
            q["motion"]["ok"] = motion(q["motion"], p, n)
    return row["mesh_ok"] and all(
        q.get("refused") or (q["ok"] and valid(q["rounded"]) and (not probe_motion or q["motion"]["ok"]))
        for q in (row["24"], row["48"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    parser.add_argument("--reserved", action="store_true")
    parser.add_argument("--motion", action="store_true")
    args = parser.parse_args()
    meta = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
                native_sha256=hashlib.sha256(args.binary.read_bytes()).hexdigest(), motion=args.motion,
                seed=SEED if args.reserved else None)
    rows = []
    if args.output.exists():
        report = json.loads(args.output.read_bytes())
        rows = report.pop("rows")
        if report != meta:
            raise ValueError("Use a new path for a different evaluation")
    with tempfile.TemporaryDirectory() as tmp:
        for i, case in enumerate(cases(args.reserved)):
            if i < len(rows):
                if any(rows[i][k] != v for k, v in case.items()):
                    raise ValueError("Inputs changed")
                continue
            row = dict(**case, ok=False)
            try:
                row["ok"] = run(row, Path(tmp)/f"{i}.step", args.binary, args.motion)
            except Exception as exc:
                row["error"] = repr(exc)[:500]
            rows.append(row)
            temp = args.output.with_suffix(".tmp")
            temp.write_text(json.dumps(dict(**meta, rows=rows), indent=2, allow_nan=False)+"\n")
            temp.replace(args.output)
            print(i, row.get("mesh_ok"), row["ok"], row.get("error", ""), flush=True)
    raise SystemExit(int(not all(r["ok"] for r in rows)))
