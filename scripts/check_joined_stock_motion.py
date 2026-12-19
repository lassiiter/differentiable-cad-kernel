"""Replay the archived stock motion, safety, exchange and paired cost gates."""

import argparse
from collections import Counter
from functools import partial
import hashlib
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_joined_bores import records, static
from check_joined_caps import guards
from check_joined_placement import phase, placement
from check_joined_replay import posed, replay
from time_joined_replay import inputs
from validate_joined_replay import load
from validate_joined_stock import cohort, directions, mixed, reference, RES
from validate_joined_stock_motion import passes


def motion(data):
    require(len(data["rows"]) == 232 and data["mantissa"] >= 63, "cohort")
    for n in RES:
        for j in range(2):
            stats, columns, misses = [], [], Counter()
            for r in records(data, generate=cohort):
                q = r[n]
                require(q["capture_us"] > 0 and q["guards"] and len(q["states"]) == 2 and r["ok"], r["id"])
                s = q["states"][j]
                require(s["vertices"] == q["states"][0]["vertices"] and s["vertices"] > 384
                        and len(s["errors"]) == 7 and passes(s, n)
                        and len(s["push_us"]) == len(directions(r))
                        and min(s["pull_us"], s["replay_us"], *s["push_us"]) > 0, r["id"])
                x = mixed(r) if j else r["x"]
                g = reference(r["scope"], x, r["shift"])["gradient"]
                for i, p in zip(directions(r), s["profiles"], strict=True):
                    require(i == p["parameter"] and abs(p["exact"]-g[i]) < 1e-10
                            and len(p["fd"]) == 2 and all(len(a) == 2 and a[1] == 0 for a in p["fd"]), p)
                    if abs(p["slope"]-g[i]) >= .01*max(1., abs(g[i])):
                        misses[(r["scope"], i)] += 1
                    columns.append(p)
                stats.append(s)
            require(len(columns) == 870 and misses == ({("all", 3): 58} if n == "24" else {}), misses)
            print(n, j, "directions", len(columns), "field errors",
                  [max(a) for a in zip(*(s["errors"] for s in stats))])
            print("prior dual maxima", [max(s[k] for s in stats) for k in ("pose_error", "tool_error", "fresh_error")])
            print("velocity", max(p["velocity"] for p in columns),
                  "FD", [max(p["fd"][k][0] for p in columns) for k in range(2)],
                  "adjoint", max(abs(p["forward"]-p["pull"]) for p in columns),
                  "reference", max(abs(p["reference"]-p["pull"]) for p in columns))
            rel = [abs(p["slope"]-p["exact"])/max(1., abs(p["exact"])) for p in columns]
            print("slope", median(rel), max(rel), "misses", misses)


def unchanged(folder):
    """Compare control rows with the prior checkpoints, excluding timings."""
    def strip(value):
        if isinstance(value, dict):
            return {k: strip(v) for k, v in value.items() if k != "us" and not k.endswith("_us")}
        if isinstance(value, list):
            return [strip(v) for v in value]
        return value

    for name in ("placed", "step", "fresh", "fresh-confirm", "phase", "rotation", "pose"):
        prior = "joined-stock-screen" if name == "step" else "joined-placement"
        old = load(folder.parent/prior, name)["rows"]
        new = load(folder, name)["rows"]
        require(strip(old) == strip(new), name)
        print(name, "unchanged non-timing rows", len(new))


def controls(folder, data, rerun, write):
    binary = data["sha256"]
    placed = load(folder, "placed")
    require(placed["sha256"] == binary, "placed binary")
    placement(placed, False)
    phase(folder, binary)
    for k in ("fresh", "fresh-confirm"):
        replay(folder, k, binary)
    posed(folder, binary)
    step = load(folder, "step")
    require(step["sha256"] == binary, "step binary")
    static(step, "static", partial(cohort, edited=True))
    guards(folder, rerun, write)


def timing(folder, data, name, baseline=None):
    q = load(folder, name)
    old = (hashlib.sha256(baseline.read_bytes()).hexdigest() if baseline else
           load(folder.parent/"joined-placement", "suites")["example_sha256"])
    require(q["binaries"] == [old, data["sha256"]], "timed binaries")
    by_id = {(r["id"], r["reverse"]): r for r in data["rows"] if r.get("angle") == 1.875}
    print(name, "peak KiB", [r["peak_kib"] for r in q["rows"]])
    for n in RES:
        table = []
        for r, case in zip(q["rows"], inputs(), strict=True):
            require(all(r[k] == v for k, v in case.items()) and len(r["blocks"]) == 8
                    and min(r["peak_kib"]) > 0, case)
            ref = by_id[r["id"], r["reverse"]][n]["states"]
            capture, tool, rates = [], [], []
            for i, block in enumerate(r["blocks"]):
                a, b, g = (block[k][n] for k in ("old", "new", "gradient"))
                require(min(a["capture_us"], b["capture_us"], g["capture_us"]) > 0
                        and len(a["edits"]) == 2, case)
                if i >= 2:
                    capture.append((a["capture_us"], b["capture_us"], g["capture_us"]))
                for u, v in zip(a["edits"], b["edits"], strict=True):
                    require(u["vertices"] and u["layout"] and min(u["cos"], v["cos"], u["us"], v["us"]) > 0
                            and all(u[k] == v[k] for k in ("vertices", "layout", "fresh_changed", "stats")), case)
                    if i >= 2:
                        tool.append((u["us"], v["us"]))
                for x, s in zip(g["states"], ref, strict=True):
                    dual = [p["pull"] for p in s["profiles"]]
                    require(x["pull"] == dual+[0.]*(4-len(dual)) and len(x["push_us"]) == len(dual)
                            and min(x["replay_us"], x["pull_us"], *x["push_us"]) > 0, case)
                    if i >= 2:
                        rates.append((x["replay_us"], median(x["push_us"]), x["pull_us"]))
            old_c, c, stock = map(median, zip(*capture))
            old_t, t = map(median, zip(*tool))
            table.append([old_c, c, c/old_c, old_t, t, t/old_t, stock, *map(median, zip(*rates))])
            print(n, case["scope"], case["reverse"], table[-1])
        print(n, "medians", [median(v) for v in zip(*table)], "worst ratios",
              max(v[2] for v in table), max(v[5] for v in table))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--guards", type=Path)
    parser.add_argument("--write-guards", action="store_true")
    parser.add_argument("--compare-prior", action="store_true", help="check exact non-timing repeat on the archived platform")
    args = parser.parse_args()
    if args.write_guards and not args.guards:
        parser.error("--write-guards requires --guards")
    d = load(args.folder, "motion")
    motion(d)
    if args.compare_prior:
        unchanged(args.folder)
    controls(args.folder, d, args.guards, args.write_guards)
    for name in ("time", "repeat", "third"):
        if name == "time" or (args.folder/(name+".json")).exists():
            timing(args.folder, d, name, args.baseline)
