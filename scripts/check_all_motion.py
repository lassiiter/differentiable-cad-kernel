"""Audit all-edge chamfers, raw construction, signed motion and selector regressions."""

import argparse
from collections import Counter
import json
from pathlib import Path
from statistics import median

import numpy as np

from check_all_chamfers import baseline
from check_bore_study import require
from check_selective_chamfers import (audit_motion, controls, discrepancy, geometry,
                                      motion, reference_ok)
from probe_all_chamfers import cases, predicted, RESOLUTIONS
from validate_all_chamfers import inputs, SEED
from validate_bore_arrays import analytical
from validate_opening_replay import valid


def load(path):
    return json.loads(path.read_bytes())


def raw(folder):
    old, new = [load(folder/name) for name in ("all-raw-before.json", "all-raw.json")]
    for j, ((x, refuse), a, b) in enumerate(zip(cases(), old, new, strict=True)):
        for r in (a, b):
            require(r["size"] == x[:3] and r["d"] == x[3] and r["rotated"] == bool(x[4]), j)
        require(b["solid_accepted"] != refuse, j)
        if refuse:
            require(b.get("refusal") and "raw" not in b and not a["raw"]["supported"], j)
            require(a["solid_accepted"] == (j in (28, 29)), j)
            continue
        obj = b["raw"]
        require(discrepancy(a["raw"], obj) < 1e-10 and obj["counts"] == [24, 48, 26], j)
        require(obj["manifold"] and obj["duplicates"] == obj["inconsistent"] == 0
                and obj["outward"] and obj["supported"], j)
        require(abs(obj["expected"]-predicted(x)["mm3"]) < 1e-9
                and abs(obj["volume"]/obj["expected"]-1) < 1e-5, j)
        require(a["solid_accepted"] == (obj["fraction"] >= .5), j)
    print("Raw bodies", len(new))


def checked(r, case):
    require(all(r[k] == v for k, v in case.items()) and "error" not in r, case)


def static(rows, reserved):
    counts = Counter()
    maxima = Counter()
    for r, case in zip(rows, inputs("static", reserved), strict=True):
        checked(r, case)
        require(r["ok"], case)
        if r["refuse"]:
            for name in ("capture", "step"):
                require(r[name]["ok"] and r[name].get("error") and "accepted" not in r[name], case)
            counts["refusals"] += 1
            continue
        for label, shift in (("nominal", 0.), ("edited", -.01)):
            x = case["x"].copy()
            x[3] += shift
            expected = predicted(x)
            q = r[label]
            require(all(np.allclose(q["expected"][k], v, atol=1e-10, rtol=1e-11)
                        for k, v in expected.items()), case)
            for name in ("dcad", "occt"):
                step = q[name]
                require(step["ok"] and reference_ok(step, expected), case)
                counts[name] += 1
                for k in ("volume_rel", "vertex_mm", "center_mm"):
                    maxima[name+"_"+k] = max(maxima[name+"_"+k], step[k])
        expected = predicted(case["x"])
        target = np.array(expected["gradient"])
        for n in RESOLUTIONS:
            q = r[str(n)]
            require(q["ok"] and valid(q["mesh"]) and valid(q["rounded"]) and analytical(q["seeding"]), case)
            require(q["mesh"]["vertices"] == 24 and q["mesh"]["triangles"] == 44, case)
            err = abs(q["gradient"]-target)/np.maximum(1., abs(target))
            require(max(err) < 1e-6 and np.allclose(q["scaled"], err, rtol=1e-10, atol=1e-11)
                    and abs(q["mesh"]["signed_mm3"]/expected["mm3"]-1) < 1e-8, case)
            counts["gradients"] += 1
            maxima["scaled"] = max(maxima["scaled"], max(err))
    print("Static", dict(counts), "maxima", dict(maxima))


def timings(old, new):
    metrics = ("capture_ms", "replay_ms", "reverse_ms")
    q = {k: [] for k in metrics}
    for a, b, case in zip(old, new, inputs("cost", False), strict=True):
        for r in (a, b):
            checked(r, case)
            require(len(r["trials"]) == 6, case)
        require(b["ok"] and a["ok"] == (case["id"] not in (2, 7, 12, 17)), case)
        if not a["ok"]:
            require(all("invalid geometry" in t["error"] for t in a["trials"]), case)
        for k in q:
            new_ms = median(t[k] for t in b["trials"][1:])
            if a["ok"]:
                q[k].append((median(t[k] for t in a["trials"][1:]), new_ms))
    for k, values in q.items():
        ratios = [b/a for a, b in values]
        print(k, len(values), "medians", [median(x) for x in zip(*values)],
              "ratios", min(ratios), median(ratios), max(ratios), "slower", sum(v > 1 for v in ratios))


def check(folder):
    baseline(load(folder/"all-before.json"))
    raw(folder)
    head = load(folder/"all-static.json")
    previous = load(folder/"all-before.json")

    def report(name, old=False):
        data = load(folder/(name+".json"))
        require(data["sha256"] == (previous if old else head)["sha256"], name)
        if not old:
            require(data["revision"] == head["revision"], name)
        return data

    old = report("all-motion-before", True)
    for r, case in zip(old["rows"], inputs("motion", False), strict=True):
        require(all(r[k] == v for k, v in case.items()) and not r["ok"], case)
        if case["id"] in (2, 7, 12, 17):
            require("invalid geometry" in r["error"], case)
        else:
            require(r["seeding"]["local_probe_steps"] == 9 and len(r["probes"]) == 18
                    and all(e["ok"] for q in r["probes"] for e in q["ends"]), case)

    for reserved, suffix in ((False, ""), (True, "-reserved")):
        for mode in ("static", "motion"):
            data = report("all-"+mode+suffix)
            require(data["mode"] == mode and data["seed"] == (SEED if reserved else None), mode)
            if mode == "static":
                static(data["rows"], reserved)
            else:
                expected = ((r["id"], r, r["segments"]) for r in inputs(mode, reserved))
                audit_motion(data["rows"], expected)

    for reserved, suffix, n in ((False, "", 45), (True, "-reserved", 30)):
        require(geometry(report("all-controls/static"+suffix), reserved)["passed"] == n, n)
        motion(report("all-controls/motion"+suffix), reserved)
    controls(report("all-controls/limits"), False)
    before = load(folder/"after.json")
    screen = report("all-controls/after")
    for a, b in zip(before["rows"], screen["rows"], strict=True):
        if a["kind"] == "fillet" or a["scope"] != "all":
            require(discrepancy(a, b) < 1e-12, a["size_mm"])
        else:
            require(b["step"]["ok"] and all(b[str(n)]["ok"] and analytical(b[str(n)]["seeding"])
                                            for n in RESOLUTIONS), a["size_mm"])
    steps = report("all-controls/steps-after")
    require(len(steps["rows"]) == 9 and all(len(r["trials"]) == 5 and all(t["ok"] for t in r["trials"])
                                             for r in steps["rows"]), "unseeded trials")
    return report


def verify_cost(report):
    timings(report("all-cost-before", True)["rows"], report("all-cost")["rows"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    verify_cost(check(parser.parse_args().folder))
