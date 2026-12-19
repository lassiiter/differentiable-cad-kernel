"""Audit the recorded selective fillets, including paired failures and drilling."""

import argparse
from collections import Counter
import json
from pathlib import Path
from statistics import median

import numpy as np

from check_all_motion import static as all_bevels
from check_bore_study import require
from check_box_fillets import static as all_rounds
from check_selective_chamfers import audit_motion, discrepancy, geometry, motion
from probe_box_blends import analytic
from probe_selective_fillets import fixtures
from validate_all_chamfers import inputs as bevel_inputs
from validate_bore_arrays import analytical, RESOLUTIONS
from validate_box_fillets import inputs as round_inputs
from validate_opening_replay import valid
from validate_selective_fillets import inputs, SEED, target


def rows(data, mode, reserved):
    require(data["mode"] == mode and data["seed"] == (SEED if reserved else None), mode)
    for row, spec in zip(data["rows"], inputs(mode, reserved), strict=True):
        require(all(row[k] == v for k, v in spec.items()) and "error" not in row, spec)
        yield row


def static(data, reserved=False, old=False):
    totals = Counter()
    maxima = Counter()
    sizes = {1: [], 4: []}
    for r in rows(data, "static", reserved):
        k = r["count"]
        require(r["ok"] != old, r["id"])
        for key, shift in (("nominal", 0.), ("edited", -.01)):
            y = r["x"].copy()
            y[3] += shift
            q = r[key]
            ref = target(y, r["axis"], r["side"])
            require(discrepancy(ref, q["expected"]) < 1e-10, (r["id"], key))
            for name in ("occt", "dcad"):
                body = q[name]
                require(body["ok"] and body["valid"] and body["vertices"] == 8+2*k
                        and body["faces"] == 6+k and body["edges"] == 12+3*k
                        and body["surfaces"] == {"PLANE": 6, "CYLINDER": k}
                        and body["curves"] == {"LINE": 12+k, "CIRCLE": 2*k}
                        and body["tangencies"] == 2*k, (r["id"], key, name))
                for field in ("vertex_mm", "center_mm", "arc_center_mm", "arc_length_mm",
                              "axis", "radius_mm", "normal", "volume_rel"):
                    value = body[field]
                    require(0 <= value < (1e-8 if field == "volume_rel" else 1e-6), field)
                    maxima[field] = max(maxima[field], value)
                totals[name] += 1
        sizes[k].append(r["nominal"]["dcad"]["bytes"])
        for n in RESOLUTIONS:
            mesh = r[str(n)]
            require(valid(mesh["mesh"]) and valid(mesh["rounded"]) and mesh["ok"] != old, (r["id"], n))
            if "error" in mesh:
                require(old and "TopologyChangedError" in mesh["error"] and "local_probe" in mesh["error"], mesh)
                totals["unavailable"] += 1
                continue
            require(analytical(mesh["seeding"]) != old
                    and mesh["seeding"]["local_probe_steps"] == (9 if old else 0), mesh["seeding"])
            target_grad = np.array(r["nominal"]["expected"]["gradient"])
            slope = np.abs(mesh["gradient"]-target_grad)/np.maximum(np.abs(target_grad), 1.)
            vol = abs(mesh["mesh"]["signed_mm3"]/r["nominal"]["expected"]["mm3"]-1)
            require(abs(vol-mesh["volume_rel"]) < 1e-11 and max(abs(slope-mesh["scaled"])) < 1e-10, n)
            for name, v in zip(("volume", "sides", "radius", "pose"),
                               (vol, max(slope[:3]), slope[3], max(slope[4:]))):
                maxima[f"{n}_{name}"] = max(maxima[f"{n}_{name}"], float(v))
            require((max(vol, max(slope)) < .01) == (old or n == 48), (r["id"], n))
            totals[f"gradient_{n}"] += 1
    if old:
        require(totals["unavailable"] == 70 and totals["gradient_48"] == 10, totals)
    print("Static", dict(totals), dict(maxima), "median STEP", {k: median(v) for k, v in sizes.items()})


def limits(data, reserved=False, old=False):
    totals = Counter()
    for row in rows(data, "limits", reserved):
        unsafe = old and row["reason"] in ("collapse", "overcut")
        require(row["ok"] != unsafe, row["id"])
        for key in ("capture", "step"):
            q = row[key]
            require(q["accepted"] == unsafe and (unsafe or q["reason"]), row["id"])
        totals["accepted" if unsafe else "refused"] += 1
    print("Limits", dict(totals))


def timing(a, b):
    durations = {}
    for r, q in zip(rows(a, "cost", False), rows(b, "cost", False), strict=True):
        k = q["count"]
        require(not r["ok"] and q["ok"] and len(r["trials"]) == len(q["trials"]) == 6, k)
        require(r["topology"] == ([264, 269, 7, 7] if k == 1 else [1032, 1040, 10, 10])
                and q["topology"] == [8+2*k, 12+3*k, 6+k, 6+k], k)
        require(all("TopologyChangedError" in t["error"] and "reverse_ms" not in t for t in r["trials"]), k)
        for key in ("capture_ms", "replay_ms", "reverse_ms"):
            builds = (q,) if key == "reverse_ms" else (r, q)
            times = [median(t[key] for t in row["trials"][1:]) for row in builds]
            durations.setdefault(key, []).append(times)
        print("Samples", k, r["samples"], q["samples"])
    for key, times in durations.items():
        print(key, "median", [median(g) for g in zip(*times)], "range", min(t[-1] for t in times),
              max(t[-1] for t in times))
        if len(times[0]) == 2:
            ratio = [y/x for x, y in times]
            print(key, "ratios", min(ratio), median(ratio), max(ratio))


def drilled(data, intermediate=False):
    for r, (scope, size) in zip(data["rows"], ((s, t) for s in ("one", "vertical", "all")
                                             for t in (.25, 1.25, 2.5)), strict=True):
        require(r["scope"] == scope and r["x"] == [size, 1.5, 6.2], r)
        ref = analytic("fillet", scope, size)-8*np.pi*1.5**2
        q = r["exchange"]
        good = not intermediate or scope == "all"
        require(abs(r["expected"]-ref) < 1e-10 and q["valid"] and q["solids"] == 1
                and q["ok"] == good and (abs(q["volume"]/ref-1) < 1e-8) == good
                and q["circles"] == ({"one": 4, "vertical": 10, "all": 26}[scope] if good else 2), r)
        cap = r["capture"]
        require(valid(cap["mesh"]) and cap["relative"] < .01 and cap["ok"] == (max(cap["scaled"]) < .01)
                and cap["ok"] == (scope != "all" or size > .25), cap)


def drilled_motion(data, old):
    outcomes = []
    for row, scope in zip(data["rows"], ("one", "vertical", "all"), strict=True):
        require(row["scope"] == scope and row["x"] == [12., 10., 8., 1.25, 1.5, 6.2, 5., 0., 0.]
                and row["segments"] == 48 and valid(row["base"]) and len(row["probes"]) == 18, scope)
        require(row["seeding"]["local_probe_steps"] == (4 if old and scope != "all" else 0), scope)
        ends = [b for p in row["probes"] for b in p["ends"]]
        require(len(ends) == 36 and all(b["signature"] for b in ends), scope)
        errors = [max(p["errors"].values()) for p in row["probes"] if "errors" in p]
        outcomes.append((sum(not p["ok"] for p in row["probes"]), sum(not b["same_layout"] for b in ends),
                         sum(not b["ok"] for b in ends)))
        print("Drill", scope, outcomes[-1], "worst derivative comparison", max(errors, default=None))
    require(outcomes == ([(2, 0, 0), (18, 35, 36), (4, 0, 4)] if old else
                         [(0, 0, 0), (4, 8, 8), (4, 0, 4)]), outcomes)


def verify(folder, include_cost=True):
    read = lambda name: json.loads((folder/(name+".json")).read_bytes())
    new, old = read("select-static"), read("select-static-before")

    def report(name, previous=False):
        data = read(name)
        require(data["sha256"] == (old if previous else new)["sha256"], name)
        if not previous:
            require(data["revision"] == new["revision"], name)
        return data

    static(old, old=True)
    limits(report("select-limits-before", True), old=True)
    for reserved, suffix in ((False, ""), (True, "-reserved")):
        static(report("select-static"+suffix), reserved)
        limits(report("select-limits"+suffix), reserved)
        data = report("select-motion"+suffix)
        require(data["seed"] == (SEED if reserved else None) and data["mode"] == "motion", suffix)
        audit_motion(data["rows"], ((r["id"], r, r["segments"]) for r in inputs("motion", reserved)))
    for row, spec in zip(report("select-controls/pilot")["rows"], fixtures(), strict=True):
        require(row["ok"] and all(row[k] == v for k, v in spec.items()), spec)
        if spec["reason"] == "regular":
            require(row["step_ok"] and valid(row["capture"]["mesh"]) and analytical(row["seeding"]), spec)
        else:
            require(not row["capture"]["accepted"] and not row["step"]["accepted"], spec)
    for a, b in zip(read("round-controls/blends")["rows"], report("select-controls/blends")["rows"], strict=True):
        require(b["ok"] and b["step"]["ok"] and b["48"]["ok"], b)
        if a["kind"] != "fillet" or a["scope"] == "all":
            require(discrepancy(a, b) < 1e-12, (a["kind"], a["scope"]))
    require(geometry(report("select-controls/selective-static"))["passed"] == 45, "selective chamfers")
    motion(report("select-controls/selective-motion"))
    all_rounds(report("select-controls/round-static"))
    all_bevels(report("select-controls/all-static")["rows"], False)
    for name, cases in (("round", round_inputs), ("all", bevel_inputs)):
        audit_motion(report("select-controls/"+name+"-motion")["rows"],
                     ((r["id"], r, r["segments"]) for r in cases("motion", False)))
    drilled(report("drilled-fillet-before", True))
    drilled(read("drilled-fillet-intermediate"), True)
    drilled(report("drilled-fillet"))
    drilled_motion(report("drilled-motion-original", True), True)
    drilled_motion(report("drilled-motion-before"), False)
    if include_cost:
        timing(report("select-cost-before", True), report("select-cost"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    verify(parser.parse_args().folder)
