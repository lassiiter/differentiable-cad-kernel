"""Audit compactness, mass, gradients and endpoint behavior separately for box bevels."""

import argparse
from collections import Counter
import json
from pathlib import Path
from statistics import median

import numpy as np

from check_bore_study import require
from probe_chamfer_limits import cases
from validate_bore_arrays import analytical, RESOLUTIONS, STEPS
from validate_opening_replay import valid
from validate_selective_chamfers import fixtures, predicted, SEED


def reference_ok(q, expected):
    vertices = len(expected["vertices_mm"])
    return (q.get("valid") and q["faces"] == expected["faces"] and q["vertices"] == vertices
            and q["edges"] == vertices+q["faces"]-2 and q["planar"] and q["straight"]
            and q["center_mm"] < 1e-6 and q["vertex_mm"] < 1e-6 and q["volume_rel"] < 1e-8)


def geometry(data, reserved=False):
    require(data["mode"] == "static" and data["seed"] == (SEED if reserved else None)
            and data["shard"] == [0, 1], "selection header")
    totals = Counter()
    sizes = {1: [], 4: []}
    for j, (r, case) in enumerate(zip(data["rows"], fixtures(reserved), strict=True)):
        require(r["id"] == j and all(r[k] == v for k, v in case.items()) and "error" not in r, j)
        ok = True
        for label, shift in (("nominal", 0.), ("edited", -.01)):
            y = r["x"].copy()
            y[3] += shift
            expected = predicted(y, r["axis"], r["side"])
            q = r[label]
            for field in expected:
                require(np.allclose(q["expected"][field], expected[field], atol=1e-10, rtol=1e-11), (j, field))
            require(q["occt"]["ok"] and reference_ok(q["occt"], expected), (j, label))
            step = q["dcad"]
            require(step["ok"] == bool(reference_ok(step, expected)), (j, label))
            totals["compact"] += step["ok"]
            ok = ok and step["ok"]
            if "error" not in step:
                totals["import"] += 1
                totals["valid_mass"] += (step["valid"] and step["center_mm"] < 1e-6
                                         and step["volume_rel"] < 1e-8)
                totals["faces_"+str(step["faces"])] += 1
                sizes[expected["faces"]-6].append(step["bytes"])
        for n in RESOLUTIONS:
            q = r[str(n)]
            ok = ok and q["ok"]
            if "error" in q:
                require(not q["ok"], (j, n))
                totals["gradient_errors"] += 1
                continue
            target = np.array(r["nominal"]["expected"]["gradient"])
            scaled = np.abs(q["gradient"]-target)/np.maximum(1., abs(target))
            require(np.allclose(q["scaled"], scaled, rtol=1e-10, atol=1e-11), (j, n))
            rel = abs(q["mesh"]["signed_mm3"]/r["nominal"]["expected"]["mm3"]-1)
            require(abs(q["volume_rel"]-rel) < 1e-11, (j, n))
            accurate = (valid(q["mesh"]) and valid(q["rounded"]) and rel < 1e-8 and max(scaled) < 1e-6)
            native = analytical(q["seeding"])
            totals["accurate"] += int(accurate)
            totals["native"] += native
            totals["local_probes"] += q["seeding"]["local_probe_steps"]
            require(q["ok"] == (native and accurate), (j, n))
        require(r["ok"] == ok, j)
        totals["programs"] += 1
        totals["passed"] += r["ok"]
    print(dict(totals))
    print("STEP bytes by number of bevels", {k: median(v) for k, v in sizes.items() if v})
    return totals


def controls(data, baseline):
    failures = Counter()
    for q, case in zip(data["rows"], cases(), strict=True):
        require(all(q[k] == v for k, v in case.items()), case)
        if q["ok"]:
            require(all(not q[k]["accepted"] and q[k]["ok"] and q[k]["error"]
                        for k in ("capture", "step")), case)
        else:
            require(baseline and all(q[k]["accepted"] for k in ("capture", "step")), case)
            failed = q["reason"]
            if failed == "collapse":
                require(not q["step"]["valid"], case)
            else:
                require(failed == "overcut" and q["step"]["valid"]
                        and all(abs(q[k]["outside_stock_mm"]-.001) < 1e-8 for k in ("capture", "step")), case)
            failures[failed] += 1
    print("Limit controls", len(data["rows"]), "unexpected acceptances", dict(failures))
    if baseline:
        require(failures == Counter(collapse=5, overcut=2), failures)


def motion(data, reserved=False, before=False):
    require(data["mode"] == "motion" and data["seed"] == (SEED if reserved else None)
            and data["shard"] == [0, 1], "motion header")
    rows = ((j, case, n) for j, case in enumerate(fixtures(reserved)) for n in RESOLUTIONS)
    audit_motion(data["rows"], rows, before)


def audit_motion(observed, rows, before=False):
    errors = {"adjoint", "fresh_velocity", "fresh_position", "fresh_normal",
              "frozen_velocity", "frozen_position", "frozen_normal"}
    maxima = Counter()
    total = Counter()
    for r, (j, case, n) in zip(observed, rows, strict=True):
        require(r["id"] == j and r["segments"] == n and all(r[k] == v for k, v in case.items())
                and valid(r["base"]) and analytical(r["seeding"]), (j, n))
        probes = ((i, h) for i in range(len(case["x"])) for h in STEPS)
        failed = False
        for q, (i, h) in zip(r["probes"], probes, strict=True):
            require(q["parameter"] == i and q["h"] == h and "error" not in q, (j, n, i, h))
            layout = True
            for b, sign in zip(q["ends"], (1, -1), strict=True):
                require(b["sign"] == sign and b["signature"] and valid(b["mesh"]) and valid(b["replay"])
                        and min(b["rounded_cos"], b["rounded_replay_cos"]) > 0, (j, n, i, h, sign))
                require(b["ok"] == b["same_layout"], (j, n, i))
                total["edits"] += 1
                if not b["same_layout"]:
                    require(before and case["side"] is None, j)
                    layout = False
                    total["changed"] += 1
                    total["moved"] += b["position_mm"] >= 1e-7
                    continue
                for key in ("position_mm", "normal"):
                    require(0 <= b[key] < 1e-7, (j, key))
                    maxima[key] = max(maxima[key], b[key])
            require(q["ok"] == layout, (j, n, i))
            if not layout:
                failed = True
                continue
            require(set(q["errors"]) == errors, (j, i))
            for key, value in q["errors"].items():
                require(0 <= value < 1e-6, (j, key))
                maxima[key] = max(maxima[key], value)
            total["pairs"] += 1
        require(r["ok"] == (not failed), (j, n))
    if before:
        require(total["changed"] == 130 and total["moved"] == 52, total)
    print("Motion", dict(total), "maxima", dict(maxima))


def discrepancy(a, b):
    """Allow floating-point roundoff only, keeping all discrete outcomes exact."""
    require(type(a) is type(b), (a, b))
    if isinstance(a, float):
        return abs(a-b)
    if isinstance(a, dict):
        require(a.keys() == b.keys(), (a.keys(), b.keys()))
        return max((discrepancy(v, b[k]) for k, v in a.items()), default=0.)
    if isinstance(a, list):
        return max((discrepancy(x, y) for x, y in zip(a, b, strict=True)), default=0.)
    require(a == b, (a, b))
    return 0.


def comparisons(folder, build):
    baseline, repeat, candidate, again, original = [
        json.loads((folder/(k+".json")).read_bytes())
        for k in ("before", "baseline-repeat", "after", "candidate-repeat", "selection-before")]
    require(repeat["sha256"] == original["sha256"] and again["sha256"] == build, "repeat builds")
    for a, b in ((baseline, repeat), (candidate, again), (repeat, candidate)):
        gap = max(discrepancy(x, y) for x, y in zip(a["rows"], b["rows"], strict=True)
                  if x["kind"] == "fillet" or x["scope"] == "all")
        print("Maximum control difference", gap)
        require(gap < 1e-12, gap)
    for name in ("", "steps-"):
        old, new = [json.loads((folder/(name+k+".json")).read_bytes()) for k in ("before", "after")]
        require(new["sha256"] == build, name)
        for a, b in zip(old["rows"], new["rows"], strict=True):
            if a["scope"] == "all" or a.get("kind") == "fillet":
                require(discrepancy(a, b) < 1e-12, (name, a["scope"], a["size_mm"]))
            elif name:
                require(len(b["trials"]) == 5 and all(q["ok"] for q in b["trials"]), b)
            else:
                require(b["step"]["ok"] and all(b[str(n)]["ok"] and analytical(b[str(n)]["seeding"])
                                                for n in RESOLUTIONS), b["size_mm"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--baseline", action="store_true")
    args = parser.parse_args()
    suffix = "-before" if args.baseline else ""
    data, limits = [json.loads((args.folder/(name+suffix+".json")).read_bytes())
                    for name in ("selection", "limits")]
    require(data["sha256"] == limits["sha256"] and data["revision"] == limits["revision"], "build")
    controls(limits, args.baseline)
    results = geometry(data)
    if args.baseline:
        require(results == Counter(programs=45, passed=0, compact=0, native=0,
                                   **{"import": 90}, valid_mass=90, faces_1542=72, faces_6150=18,
                                   accurate=20, gradient_errors=70, local_probes=180), results)
    else:
        require(results["passed"] == 45, results)
        held = json.loads((args.folder/"selection-reserved.json").read_bytes())
        require(held["sha256"] == data["sha256"] and geometry(held, True)["passed"] == 30, "reserved")
        require(data["revision"] == held["revision"], "reserved build")
        intermediate = geometry(json.loads((args.folder/"planes.json").read_bytes()))
        require(intermediate["compact"] == intermediate["accurate"] == 90
                and intermediate["local_probes"] == 810 and intermediate["native"] == 0, intermediate)
        motion(json.loads((args.folder/"motion-fan.json").read_bytes()), before=True)
        for reserved, suffix in ((False, ""), (True, "-reserved")):
            report = json.loads((args.folder/("motion"+suffix+".json")).read_bytes())
            require(all(report[k] == data[k] for k in ("sha256", "revision")), "motion build")
            motion(report, reserved)
        comparisons(args.folder, data["sha256"])
