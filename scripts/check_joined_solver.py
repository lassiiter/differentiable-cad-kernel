"""Verify recovery, handle reuse, fitted STEP and unchanged public controls."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
from statistics import median

import numpy as np

from check_bore_study import require
from check_joined_bores import check_shape
from check_joined_torch import controls
from time_joined_replay import inputs
from validate_joined_replay import load
from validate_joined_solver import (
    BACKTRACKS, BETAS, BOUNDS, MODES, RATIO, RES, STEPS, TOL, cases, plan, points, reference,
)


def baseline(folder):
    old, new = (load(folder, k) for k in ("before", "after"))
    require(old["extension"] == new["extension"], "build")
    for series in (old, new):
        timings = []
        for case, row in zip(inputs(), series["rows"], strict=True):
            require(all(row[k] == v for k, v in case.items()), case)
            for n in RES:
                r = row["result"][n]
                require("uncertified" in r["error"] and not r["fresh"] and r["retained"]
                        and r["signature"] and min(r["ordinary"], r["built"], r["trial"]) > 0, case)
                timings.append([r["ordinary"], r["built"], r["trial"]])
        print(series["revision"][:8], len(timings), "medians", list(map(median, zip(*timings))))
    return new


def review(data, mode, build):
    require(all(data[k] == build[k] for k in ("revision", "extension", "torch")), mode)
    require(data["mode"] == mode and data["betas"] == list(BETAS) and data["steps"] == STEPS
            and data["tol"] == TOL and data["ratio"] == RATIO and data["backtracks"] == BACKTRACKS,
            "solver settings")
    metrics, steps, slopes = [], [], []
    stats = Counter()
    for row, case in zip(data["rows"], cases(mode), strict=True):
        require(all(row[k] == v for k, v in case.items()), case)
        target, _, lr = plan(case, mode)
        r = row["result"]
        require(r["goal"] == target and data["lr"] == lr and min(r["peak_kib"], r["build"], r["seconds"]) > 0, case)
        history = r["history"]
        require(0 < len(history) <= STEPS and sum(h[1] for h in history) == r["backtracks"], case)
        require(r["stopped"] == (history[-1][4] is None)
                and (len(history) == STEPS or r["stopped"]), case)
        for i, (loss, rejects, layout, high, accepted, calls) in enumerate(history):
            require(loss >= 0 and 0 <= layout+high <= rejects <= BACKTRACKS
                    and calls == high+int(bool(accepted)), case)
            if accepted is None:
                require(i == len(history)-1 and loss < TOL and rejects == 0, case)
            else:
                require(loss >= TOL and accepted == (rejects < BACKTRACKS), case)
                next_loss = history[i+1][0] if i+1 < len(history) else r["final"]["loss"]
                require(next_loss <= loss*RATIO+1.1e-12 if accepted else abs(next_loss-loss) < 1e-12, case)
            stats.update(forwards=1, proposals=calls+rejects-high, shortened=int(bool(accepted and rejects)),
                         accepted=int(bool(accepted)), loss_rejections=high, layout_rejections=layout,
                         geometry_rejections=rejects-layout-high, rollbacks=int(accepted is False),
                         loss_calls=1+calls)
        goal = points(target, row["shift"])
        fitted = []
        for name, sample in (("initial", dict(x=row["x"], loss=history[0][0])),
                             ("best", r["best"]), ("final", r["final"])):
            x = sample["x"]
            for i, (a, b, c) in enumerate(zip(x, case["x"], target, strict=True)):
                require(a == b if b == c else BOUNDS[i][0] <= a <= BOUNDS[i][1], (case, name, i))
            loss = float(np.mean(np.sum((points(x, row["shift"])-goal)**2, axis=1)))
            require(abs(loss-sample["loss"]) < 1e-12 and sample.get("field", 0.) < 1e-7, (name, loss))
            fitted.append(max(abs(a-b) for a, b in zip(x, target)))
        require(r["error"] == fitted[1] and r["reached"] == (r["error"] < .001), case)
        require(abs(r["best"]["loss"]-min([h[0] for h in history]+[r["final"]["loss"]])) < 1e-12, case)
        x = r["best"]["x"]
        expected = reference(case["scope"], x, row["shift"])["mm3"]
        require(abs(r["expected"]-expected) < 1e-9, case)
        check_shape(r["step"], expected, False, True)
        stats.update(recovered=int(r["reached"]), stopped=int(r["stopped"]))
        steps.append(r["step"])
        metrics.append([len(history), r["backtracks"], r["seconds"], r["build"], r["peak_kib"],
                        r["best"]["field"], r["final"]["field"], fitted[1], fitted[2]])
        slopes.append([abs(x[i]-target[i]) for i in (2, 4, 8, 9)])
    require(len(steps) == 16, mode)
    print(mode, stats)
    print("metrics", [(min(v), median(v), max(v)) for v in zip(*metrics)])
    print("parameter max", list(map(max, zip(*slopes))))
    print("STEP", len(steps), {k: max(s[k] for s in steps) for k in ("volume_rel", "max_mm", "endpoint_mm")})


def order_pairs(folder):
    # Changing the first radius after reversing the cuts moves the opposite
    # physical wall. Pair that run with the other program's second radius.
    rows = load(folder, "second")["rows"]
    by_id = {(r["id"], r["segments"], r["reverse"]): r for r in rows}
    errors, iterations = [], []
    for row in load(folder, "coupled")["rows"]:
        other = by_id[row["id"], row["segments"], not row["reverse"]]
        a, b = row["result"], other["result"]
        def swap(x):
            return x[:4]+x[9:12]+x[7:9]+x[4:7]
        require(a["goal"] == swap(b["goal"]) and row["x"] == swap(other["x"]), row["id"])
        errors.append(max(abs(x-y) for x, y in zip(a["best"]["x"], swap(b["best"]["x"]))))
        iterations.append(abs(len(a["history"])-len(b["history"])))
    print("Order pairs", len(errors), "max delta", max(errors), "max step difference", max(iterations))


def replay(folder, root, write):
    previous = load(folder.parent/"joined-torch", "torch")

    def digest(data):
        rows = data["rows"]
        for r in rows:
            for q in r["result"].values():
                for state in q["states"]:
                    for k in ("capture_ms", "build_ms", "backward_ms"):
                        del state[k]
        return hashlib.sha256(json.dumps(rows, sort_keys=True, allow_nan=False).encode()).hexdigest()

    if write:
        current = load(root, "torch")
        info = dict(revision=current["revision"], worker=current["sha256"], sha256=digest(current))
        require(info["sha256"] == digest(load(folder.parent/"joined-torch", "torch")), "changed PyTorch results")
        (folder/"torch.json").write_text(json.dumps(info, indent=2)+"\n")
    info = load(folder, "torch")
    build = load(folder, "after")
    require(info["worker"] == previous["sha256"] and info["revision"] == build["revision"]
            and info["sha256"] == digest(previous), "rerun")
    controls(folder, previous, root, write)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--guards", type=Path)
    parser.add_argument("--write-guards", action="store_true")
    args = parser.parse_args()
    if args.write_guards and not args.guards:
        parser.error("--write-guards requires --guards")
    build = baseline(args.folder)
    for mode in MODES:
        review(load(args.folder, mode), mode, build)
    order_pairs(args.folder)
    replay(args.folder, args.guards, args.write_guards)
