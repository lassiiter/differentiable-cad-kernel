"""Independent gaps on one bicubic roof. Coordinates in mm and rotations in degrees."""

import argparse
import hashlib
import json
from pathlib import Path
import random
import subprocess
import tempfile

import solidgrad._solidgrad
from probe_array_rows import cases as rows
from probe_bore_arrays import model
from validate_array_spacing import cases as four
from validate_bore_arrays import motion, native, parameters, reject, RESOLUTIONS, static

SEED = 285107
CONFIRMATION = 681229
VERIFICATION = 827403


def cases(reserved, seed=SEED):
    if not reserved:
        for key, group in (("four", four(False)), ("rotated", four(True)), ("six", rows())):
            for i, case in enumerate(group):
                yield dict(group=key, id=i, **case)
        return
    rng = random.Random(seed)
    for i, case in enumerate(rows()):
        axis = case["axis"]
        x = case["x"]
        x[:5] = [rng.uniform(7., 9.), *(rng.uniform(-1., 1.) for _ in range(4))]
        for j in (5, 11, 17):
            mid = (x[j+axis]+x[j+3+axis])/2 + rng.uniform(-.03, .03)
            for k, sign in ((j, -1), (j+3, 1)):
                x[k+2] = rng.uniform(.65, .8)
                x[k+axis] = mid + sign*(x[k+2]+case["gap"]/2)
        x[-2:] = [rng.uniform(-45., 45.) for _ in range(2)]
        case["order"] = list(range(6))
        rng.shuffle(case["order"])
        yield dict(group="reserved", id=i, **case)


def pairs(r):
    if len(r["order"]) == 4 and r["axis"] == 0:
        return [(0, 2), (1, 3)]
    return [(k, k+1) for k in range(0, len(r["order"]), 2)]


def directions(r):
    todo = list(parameters(r["order"]))
    for i in r["order"]:
        todo.extend((5+3*i+r["axis"], 7+3*i))
    return list(dict.fromkeys(todo))


def controls(row, path):
    row["contacts"] = []
    for pair in pairs(row):
        tool = max(pair, key=row["order"].index)
        node = 3*(row["order"].index(tool)+1)
        x = row["x"].copy()
        x[7+3*tool] += row["gap"]+.001
        q = dict(x=x, pair=pair, node=node)
        row["contacts"].append(q)
        q["ok"] = reject(q, model(x, row["order"]), path) and all(
            f"node {node} boolean Difference" in q[k] for k in ("step", "capture"))
    return all(q["ok"] for q in row["contacts"])


def evaluate(row, mode, binary, path):
    p = model(row["x"], row["order"])
    if mode == "motion":
        return motion(row, p, row["segments"], indices=directions(row), check_rounding=True)
    if mode == "controls":
        return controls(row, path)
    ordinary = native(row, p, binary)
    if mode == "screen":
        return ordinary
    captured = static(row, p, path, edit=-.01)
    return captured and ordinary


def inputs(mode, reserved, shard, seed=SEED):
    for j, r in enumerate(cases(reserved, seed)):
        if j % shard[1] == shard[0]:
            if mode == "motion":
                for n in RESOLUTIONS:
                    yield dict(**r, segments=n)
            else:
                yield r


def run(args):
    digest = lambda path: hashlib.sha256(Path(path).read_bytes()).hexdigest()
    seed = CONFIRMATION if args.confirmation else SEED
    if args.verification:
        seed = VERIFICATION
    independent = args.reserved or args.confirmation or args.verification
    header = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=digest(solidgrad._solidgrad.__file__), mode=args.mode, shard=args.shard,
                  seed=seed if independent else None)
    if args.mode in ("screen", "static"):
        header["native_sha256"] = digest(args.binary)
    rows = []
    if args.output.exists():
        old = json.loads(args.output.read_bytes())
        rows = old.pop("rows")
        if old != header:
            raise ValueError("use a new file for a different build or sample")
    with tempfile.TemporaryDirectory() as folder:
        for i, case in enumerate(inputs(args.mode, independent, args.shard, seed)):
            if i < len(rows):
                if any(rows[i][k] != v for k, v in case.items()):
                    raise ValueError("case changed")
                continue
            r = dict(**case, ok=False)
            try:
                r["ok"] = evaluate(r, args.mode, args.binary, Path(folder)/f"{i}.step")
            except Exception as exc:
                r["error"] = repr(exc)[:500]
            rows.append(r)
            temp = args.output.with_suffix(".tmp")
            temp.write_text(json.dumps(dict(**header, rows=rows), indent=2, allow_nan=False)+"\n")
            temp.replace(args.output)
            print(i, r["group"], r["id"], r.get("segments"), r["ok"],
                  sum(q["ok"] for q in r.get("probes", [])), r.get("error", ""), flush=True)
    return rows and all(q["ok"] for q in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("screen", "static", "controls", "motion"), default="static")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--reserved", action="store_true")
    group.add_argument("--confirmation", action="store_true")
    group.add_argument("--verification", action="store_true")
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/inspect_square_pair"))
    parser.add_argument("--shard", nargs=2, type=int, default=[0, 1])
    args = parser.parse_args()
    if not 0 <= args.shard[0] < args.shard[1]:
        parser.error("use --shard INDEX COUNT with zero-based INDEX")
    raise SystemExit(0 if run(args) else 1)
