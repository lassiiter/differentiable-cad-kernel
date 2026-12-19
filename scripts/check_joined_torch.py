"""Audit the opt-in joined-bore PyTorch measurements and default controls."""

import argparse
from collections import Counter
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_joined_bores import check_shape, records
from check_joined_caps import guards
from probe_joined_guard_pose import ANGLES, cases
from time_joined_replay import inputs
from validate_joined_replay import load
from validate_joined_stock import cohort, mixed, reference, RES


def check_data(folder, data, compare):
    previous = load(folder.parent/"joined-program", "program")
    require(len(data["rows"]) == len(previous["rows"]) == 232, "cohort")
    errors, volume, counts = [], [], Counter()
    for r, old in zip(records(data, generate=cohort), records(previous, generate=cohort), strict=True):
        require(r["ok"] and r["graph_sha256"] == old["graph_sha256"] and
                all(r[k] == data["rows"][0][k] for k in ("extension", "torch")), r["id"])
        expected = reference(r["scope"], mixed(r), r["shift"])["mm3"]
        require(abs(r["expected"]-expected) < 1e-9, r["id"])
        check_shape(r["step"], expected, False, True)
        require(r["step"]["curves"] == old["step"]["curves"], r["id"])
        if compare:
            require(r["step"] == old["step"], r["id"])
        k = dict(plain=0, one=1, vertical=4, all=12)[r["scope"]]
        census = dict(plane=6, cylinder=2+k, sphere=8*int(k == 12), cone=0, torus=0, bilinear=0, bspline=0)
        for n in RES:
            q, prior = r["result"][n], old["result"][n]
            require(q["signature"] == prior["signature"] and q["signature"][2] == sum(census.values()), r["id"])
            for s, ref in zip(q["states"], prior["states"], strict=True):
                e = s["errors"]
                require(s["census"] == census and len(s["sha256"]) == 64 and
                        s["corners"] == 6*s["vertices"] > 0 and s["volume"] > 0 and
                        min(s["build_ms"], s["capture_ms"], s["backward_ms"]["total_ms"]) > 0, r["id"])
                grad = max(abs(a-b) for a, b in zip(s["gradient"], ref["gradient"], strict=True))
                require(e[3] == grad and all(0 <= a < b for a, b in
                        zip(e, (1e-7, 1e-7, 1e-6, 1e-6), strict=True)), (r["id"], e))
                counts["parameters"] += len(s["gradient"])
                counts["vertices"] += s["vertices"]
                counts["corners"] += s["corners"]
                volume.append(abs(s["volume"]-s["volume_check"]))
                errors.append(e)
    require(len(errors) == 928 and counts["parameters"] == 10904 and max(volume) < 1e-8, counts)
    print("States", len(errors), counts, "median/max", [(median(x), max(x)) for x in zip(*errors)])
    print("Volume", median(volume), max(volume))
    print("STEP", len(data["rows"]), {k: max(r["step"][k] for r in data["rows"])
                                      for k in ("volume_rel", "max_mm", "endpoint_mm")})


def header(folder, name, data):
    q = load(folder, name)
    require(q["revision"] == data["revision"] and
            all(q[k] == data["rows"][0][k] for k in ("extension", "torch")), name)
    return q


def rotations(folder, data):
    pose = header(folder, "pose", data)
    prior = load(folder.parent/"joined-capture", "pose")
    for n in RES:
        stats = {True: [], False: []}
        for row, old, case in zip(pose["rows"], prior["rows"], cases(), strict=True):
            require(all(row[k] == old[k] == v for k, v in case.items()), case)
            for (a, result, t), ref, angle in zip(row["result"][n], old["result"][n]["edits"],
                                                  ANGLES+[0], strict=True):
                safe = ref["min_mm2"] > 0
                require(a == angle and t > 0 and result == ("accepted" if safe else ref["error"]), case)
                if a:
                    stats[safe].append(t)
        require([len(stats[k]) for k in (True, False)] == [56, 40], n)
        print(n, "rotation", [(len(v), median(v), max(v)) for v in stats.values()])


def timing(folder, name, data):
    run = header(folder, name, data)
    require(run["sha256"] == data["sha256"] and run["peak_kib"] > 0, name)
    print(name, "peak KiB", run["peak_kib"])
    expected = {(r["id"], r["reverse"]): r["result"] for r in data["rows"] if r.get("angle") == 1.875}
    for n in RES:
        table = []
        for row, case in zip(run["rows"], inputs(), strict=True):
            require(all(row[k] == v for k, v in case.items()) and len(row["blocks"]) == 8, case)
            ref = expected[row["id"], row["reverse"]][n]
            first, rest = [], []
            for i, block in enumerate(row["blocks"]):
                a, b = block["native"][n], block["torch"][n]
                q = [a["bind_us"]+a["capture_us"], b["build"], a["trial_us"], b["trial"], b["reject"]]
                require(a["signature"] == ref["signature"] and min(q) > 0, case)
                if i >= 2:
                    first.append(q)
                for u, v, r in zip(a["states"], b["states"], ref["states"], strict=True):
                    require(v["gradient"] == r["gradient"] and max(abs(x-y) for x, y in
                            zip(u["gradient"], v["gradient"], strict=True)) < 1e-6, case)
                    rates = [u["pull_us"], v["native"], v["copies"], v["forward"], v["backward"]]
                    require(min(rates) > 0, case)
                    if i >= 2:
                        rest.append(rates)
            a, b, c, d, e = map(median, zip(*first))
            table.append([a, b, c, d, e, *map(median, zip(*rest)), b/a, d/c])
            print(n, case["scope"], case["reverse"], table[-1])
        print(n, "medians", list(map(median, zip(*table))), "worst", list(map(max, zip(*table)))[-2:])


def controls(folder, data, root, write):
    if write:
        guards(folder, root/"default", True)
        (folder/"guards.json").replace(folder/"default.json")
    guards(folder, root, write)
    default = load(folder, "default")
    for k, opt in load(folder, "guards").items():
        baseline = default[k]
        require(opt["header"]["sha256"] == data["rows"][0]["extension"] and
                opt["sha256"] == baseline["sha256"] and
                len(opt["calls_ms"]) == len(baseline["calls_ms"]) and min(baseline["calls_ms"]) > 0, k)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--guards", type=Path)
    parser.add_argument("--write-guards", action="store_true")
    parser.add_argument("--compare-prior", action="store_true")
    args = parser.parse_args()
    if args.write_guards and not args.guards:
        parser.error("--write-guards requires --guards")
    data = load(args.folder, "torch")
    check_data(args.folder, data, args.compare_prior)
    rotations(args.folder, data)
    for name in ("time", "repeat", "third"):
        timing(args.folder, name, data)
    controls(args.folder, data, args.guards, args.write_guards)
