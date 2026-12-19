"""Check the owned handle against native and independent motion and STEP data."""

import argparse
import hashlib
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_joined_bores import check_shape, records
from check_joined_caps import guards
from check_joined_placement import phase
from check_joined_replay import posed, replay
from check_joined_stock_motion import motion
from time_joined_replay import inputs
from validate_joined_replay import load
from validate_joined_stock import cohort, directions, mixed, reference, RES


def captures(folder, data, compare):
    current = load(folder, "capture")
    require(current["sha256"] == data["sha256"] and len(current["rows"]) == 232, "capture binary")
    counts, errors = [], []
    controls = load(folder.parent/"joined-stock", "step")["rows"]
    for row, stock, prev in zip(records(current, generate=cohort), data["rows"], controls, strict=True):
        x = mixed(row)
        vol = reference(row["scope"], x, row["shift"])["mm3"]
        require(row["ok"] and abs(vol-row["expected"]) < 1e-9 and prev["x"] == x, row["id"])
        check_shape(row["step"], vol, False, True)
        require(row["step"]["curves"] == prev["step"]["curves"], row["id"])
        if compare:
            require(row["step"] == prev["step"], row["id"])
        for n in RES:
            q = row["result"][n]
            require(q["checked"] and min(q["capture_us"], q["trial_us"], q["step_us"], q["bytes"]) > 0, row["id"])
            v, e, f, loops, digest = q["signature"]
            old = prev["native"]["shell"]
            require(q["signature"] == row["result"]["24"]["signature"]
                    and [v, e, f] == [old[k] for k in ("vertices", "edges", "faces")]
                    and v-e+f == 2 and loops == f+2 and digest, row["id"])
            for s, prior in zip(q["states"], stock[n]["states"], strict=True):
                dual = [r["pull"] for r in prior["profiles"]]
                require(s["pull"] == dual+[0.]*(4-len(dual)) and s["vertices"] == prior["vertices"]
                        and s["corners"] == 6*s["vertices"] and s["adjoint"] < 1e-6
                        and min(s["pull_us"], *s["push_us"]) > 0
                        and len(s["push_us"]) == 11+len(directions(row)), row["id"])
                counts.append(len(s["push_us"]))
                errors.append(s["adjoint"])
    require(len(counts) == 928 and sum(counts) == 13688, "basis coverage")
    print("States", len(counts), "basis", sum(counts), "adjoint median/max", median(errors), max(errors))
    print("Accepted STEP", len(current["rows"]), {k: max(r["step"][k] for r in current["rows"]) for k in
          ("volume_rel", "max_mm", "endpoint_mm", "center_mm", "angle_rad")})


def safety(folder, binary, root, write):
    for name in ("fresh", "fresh-confirm", "phase", "pose"):
        require(all(row["owned"] for row in load(folder, name)["rows"]), name)
    for name in ("fresh", "fresh-confirm"):
        replay(folder, name, binary)
    phase(folder, binary)
    posed(folder, binary)
    guards(folder, root, write)


def costs(folder, key, baseline):
    timed = load(folder, key)
    prior = (hashlib.sha256(baseline.read_bytes()).hexdigest() if baseline else
             load(folder.parent/"joined-stock", "suites")["example_sha256"])
    data = load(folder, "capture")
    require(timed["binaries"] == [prior, data["sha256"]], key)
    expected = {(r["id"], r["reverse"]): r["result"] for r in data["rows"] if r.get("angle") == 1.875}
    print(key, "peak KiB", [r["peak_kib"] for r in timed["rows"]])
    for n in RES:
        table = []
        for r, case in zip(timed["rows"], inputs(), strict=True):
            require(all(r[k] == v for k, v in case.items()) and len(r["blocks"]) == 8
                    and min(r["peak_kib"]) > 0, case)
            result = expected[r["id"], r["reverse"]][n]
            times, states = [], []
            for i, block in enumerate(r["blocks"]):
                a, b, c = (block[k][n] for k in ("old", "new", "owned"))
                values = [a["capture_us"], b["capture_us"], c["capture_us"], c["trial_us"], c["step_us"]]
                require(c["signature"] == result["signature"] and min(values) > 0, case)
                if i >= 2:
                    times.append(values)
                for u, v, w, ref in zip(a["states"], b["states"], c["states"], result["states"], strict=True):
                    for sample in (u, v, w):
                        require(all(sample[k] == ref[k] for k in ("pull", "shift", "angles", "tools")), case)
                    m = len(directions(case))
                    require(len(u["push_us"]) == len(v["push_us"]) == m and len(w["push_us"]) == m+11
                            and w["adjoint"] < 1e-6, case)
                    rates = [u["replay_us"], v["replay_us"], median(u["push_us"]), median(v["push_us"]),
                             median(w["push_us"][:m]), u["pull_us"], v["pull_us"], w["pull_us"]]
                    require(min(rates) > 0, case)
                    if i >= 2:
                        states.append(rates)
            a, b, capture, trial, step = map(median, zip(*times))
            e0, e, p0, p, push, r0, t, pull = map(median, zip(*states))
            table.append([a, b, capture, trial, step, e, push, pull, b/a, e/e0, p/p0, t/r0])
            print(n, case["scope"], case["reverse"], table[-1])
        print(n, "medians", [median(col) for col in zip(*table)], "worst ratios",
              [max(col) for col in list(zip(*table))[-4:]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--guards", type=Path)
    parser.add_argument("--write-guards", action="store_true")
    parser.add_argument("--compare-prior", action="store_true")
    parser.add_argument("--baseline", type=Path)
    args = parser.parse_args()
    if args.write_guards and not args.guards:
        parser.error("--write-guards requires --guards")
    data = load(args.folder, "motion")
    motion(data)
    captures(args.folder, data, args.compare_prior)
    safety(args.folder, data["sha256"], args.guards, args.write_guards)
    for name in ("time", "repeat", "third"):
        if name == "time" or (args.folder/(name+".json")).exists():
            costs(args.folder, name, args.baseline)
