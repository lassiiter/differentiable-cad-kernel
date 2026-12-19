"""Audit graph identity, geometry, derivatives, rollback and paired timings."""

import argparse
from collections import Counter
import hashlib
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_joined_bores import check_shape, records
from check_joined_caps import guards
from time_joined_replay import inputs
from validate_joined_program import spec
from validate_joined_replay import load
from validate_joined_stock import cohort, directions, mixed, reference, RES


def gradient(row, state):
    return (state["pull"][:len(directions(row))]+state["tools"][0]+state["angles"]
            + state["tools"][1])


def programs(folder, data, compare):
    previous = load(folder.parent/"joined-capture", "capture")
    require(len(data["rows"]) == len(previous["rows"]) == 232, "cohort")
    counts, errors, adjoints = Counter(), [], []
    for r, old in zip(records(data, generate=cohort), records(previous, generate=cohort), strict=True):
        expected = reference(r["scope"], mixed(r), r["shift"])["mm3"]
        require(r["graph_sha256"] == hashlib.sha256(spec(r).encode()).hexdigest(), r["id"])
        require(r["ok"] and abs(r["expected"]-expected) < 1e-9, r["id"])
        check_shape(r["step"], expected, False, True)
        require(r["step"]["curves"] == old["step"]["curves"], r["id"])
        if compare:
            require(r["step"] == old["step"], r["id"])
        for n in RES:
            q, prior = r["result"][n], old["result"][n]
            require(q["signature"] == prior["signature"] and len(q["states"]) == 2 and
                    min(q["bind_us"], q["capture_us"], q["trial_us"]) > 0, r["id"])
            for state, ref in zip(q["states"], prior["states"], strict=True):
                require(state["gradient"] == gradient(r, ref) and state["pull_us"] > 0 and
                        0 <= state["adjoint"] < 1e-6, r["id"])
                adjoints.append(state["adjoint"])
                counts["fields"] += len(state["gradient"])
                counts["combined" if r["gap"] <= -.1 else "stock_pose"] += 1
                for check, h in zip(state["central"], [1e-4, 1e-5], strict=True):
                    require(check[0] == h and len(check) == 4 and
                            all(0 <= v < 1e-6 for v in check[1:]), (r["id"], check))
                    errors.append(check)
    require(counts["fields"] == 10904 and len(adjoints) == 928, counts)
    print("Directions", counts, "adjoint median/max", median(adjoints), max(adjoints))
    for h in [1e-4, 1e-5]:
        print("Central", h, [(median(v), max(v)) for v in zip(*(x[1:] for x in errors if x[0] == h))])
    print("STEP", len(data["rows"]), {k: max(r["step"][k] for r in data["rows"])
                                       for k in ("volume_rel", "max_mm", "endpoint_mm")})


def costs(folder, key, data, prior):
    timed = load(folder, key)
    require(timed["binaries"] == [prior, data["sha256"]] and timed["revision"] == data["revision"], key)
    expected = {(r["id"], r["reverse"]): r["result"] for r in data["rows"] if r.get("angle") == 1.875}
    print(key, "peak KiB", [max(x) for x in zip(*(r["peak_kib"] for r in timed["rows"]))])
    for n in RES:
        table = []
        for row, case in zip(timed["rows"], inputs(), strict=True):
            require(all(row[k] == v for k, v in case.items()) and len(row["blocks"]) == 8
                    and len(row["peak_kib"]) == 2 and min(row["peak_kib"]) > 0, case)
            ref = expected[row["id"], row["reverse"]][n]
            calls, pulls = [], []
            for i, block in enumerate(row["blocks"]):
                a, b = block["typed"][n], block["graph"][n]
                require(a["signature"] == b["signature"] == ref["signature"], case)
                values = [b["bind_us"], a["capture_us"], b["capture_us"], a["trial_us"], b["trial_us"]]
                require(min(values) > 0, case)
                if i >= 2:
                    calls.append(values)
                for u, v, r in zip(a["states"], b["states"], ref["states"], strict=True):
                    require(gradient(row, u) == v["gradient"] == r["gradient"] and
                            min(u["pull_us"], v["pull_us"]) > 0, case)
                    if i >= 2:
                        pulls.append((u["pull_us"], v["pull_us"]))
            bind, old, new, t0, t = map(median, zip(*calls))
            p0, p = map(median, zip(*pulls))
            table.append([bind, old, new, t0, t, p0, p, (new+bind)/old, t/t0, p/p0])
            print(n, row["scope"], row["reverse"], table[-1])
        print(n, "medians", list(map(median, zip(*table))), "max", list(map(max, zip(*table)))[-3:])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--guards", type=Path)
    parser.add_argument("--write-guards", action="store_true")
    parser.add_argument("--compare-prior", action="store_true")
    args = parser.parse_args()
    if args.write_guards and not args.guards:
        parser.error("--write-guards requires --guards")
    data = load(args.folder, "program")
    programs(args.folder, data, args.compare_prior)
    guards(args.folder, args.guards, args.write_guards)
    prior = load(args.folder.parent/"joined-capture", "suites")["example_sha256"]
    for key in ("time", "repeat", "third"):
        costs(args.folder, key, data, prior)
