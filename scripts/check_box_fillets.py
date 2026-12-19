"""Audit the archived whole-box fillet runs without regenerating geometry."""

import argparse
from collections import Counter
import itertools
import json
from pathlib import Path
from statistics import median

import numpy as np

from check_all_motion import static as chamfers
from check_bore_study import require
from check_fillet_refinement import baseline as refinement_baseline
from check_selective_chamfers import audit_motion, discrepancy, geometry, motion
from probe_selective_fillets import fixtures as pilot_inputs
from probe_fillet_refinement import GRIDS, PARAMETERS, reference
from validate_bore_arrays import analytical, STEPS
from validate_box_fillets import expected, inputs, RESOLUTIONS, SEED
from validate_opening_replay import valid


def rows(data, mode, reserved=False):
    require(data["mode"] == mode and data["seed"] == (SEED if reserved else None), mode)
    for q, case in zip(data["rows"], inputs(mode, reserved), strict=True):
        require("error" not in q and all(q[k] == v for k, v in case.items()), case)
        yield q


def static(data, reserved=False, old=False):
    totals = Counter()
    worst = Counter()
    for r in rows(data, "static", reserved):
        require(r["ok"] == (r["refuse"] or not old), r["id"])
        if r["refuse"]:
            for name in ("capture", "step"):
                require(r[name]["ok"] and r[name].get("error") and "accepted" not in r[name], r["id"])
            totals["refused"] += 1
            continue
        for label, shift in (("nominal", 0.), ("edited", -.01)):
            x = r["x"].copy()
            x[3] += shift
            target = expected(x)
            q = r[label]
            for k, v in target.items():
                require(np.allclose(q["expected"][k], v, rtol=1e-11, atol=1e-10), (label, k))
            for name in ("dcad", "occt"):
                body = q[name]
                require(body["ok"] and body["valid"] and body["kinds"] == {"SPHERE": 8, "CYLINDER": 12, "PLANE": 6}
                        and (body["faces"], body["edges"], body["vertices"]) == (26, 48, 24), (name, r["id"]))
                for field in ("vertex_mm", "center_mm", "volume_rel"):
                    require(0 <= body[field] < (1e-8 if field == "volume_rel" else 1e-6), field)
                    worst[field] = max(worst[field], body[field])
                totals[name] += 1
        target = expected(r["x"])
        grad = np.array(target["gradient"])
        for n in RESOLUTIONS:
            q = r[str(n)]
            mesh = q["mesh"]
            require(valid(mesh) and valid(q["rounded"]) and q["ok"] != old, r["id"])
            require(analytical(q["seeding"]) != old and q["seeding"]["local_probe_steps"] == (9 if old else 0),
                    q["seeding"])
            rel = abs(mesh["signed_mm3"]/target["mm3"]-1)
            scaled = abs(q["gradient"]-grad)/np.maximum(abs(grad), 1.)
            require(abs(rel-q["volume_rel"]) < 1e-11 and np.allclose(q["scaled"], scaled, rtol=1e-10, atol=1e-11),
                    (r["id"], n))
            totals["gradients"] += 1
            if n == 48:
                totals["fine"] += int(max(rel, max(scaled)) < .01)
                worst["fine_mass"] = max(worst["fine_mass"], rel)
                worst["fine_dimension"] = max(worst["fine_dimension"], float(max(scaled[:3])))
                worst["fine_radius"] = max(worst["fine_radius"], float(scaled[3]))
                worst["fine_pose"] = max(worst["fine_pose"], float(max(scaled[4:])))
                if not old:
                    require(max(rel, max(scaled)) < .01, (r["id"], scaled))
    if old:
        require(totals["fine"] == 24, totals)
    print("Static", dict(totals), "maxima", dict(worst))


def prior_motion(data):
    bad = Counter()
    for r in rows(data, "motion"):
        require(not r["ok"] and valid(r["base"]) and r["seeding"]["local_probe_steps"] == 9, r["id"])
        for p, (i, h) in zip(r["probes"], itertools.product(range(9), STEPS), strict=True):
            require((p["parameter"], p["h"]) == (i, h) and p["ok"] == (i not in (4, 5)), (r["id"], i))
            for b, sign in zip(p["ends"], (1, -1), strict=True):
                require(b["sign"] == sign and b["same_layout"] and b["signature"]
                        and valid(b["mesh"]) and valid(b["replay"]) and min(b["rounded_cos"], b["rounded_replay_cos"]) > 0, i)
                bad["endpoints"] += max(b["position_mm"], b["normal"]) >= 1e-7
            if "errors" in p:
                err = p["errors"]
                require((max(err.values()) < 1e-6) == p["ok"], i)
                bad["pairs"] += not p["ok"]
            else:
                require(any(not b["ok"] for b in p["ends"]), i)
                bad["unavailable"] += 1
    print("Baseline motion", dict(bad))
    require(bad == Counter(endpoints=192, pairs=192, unavailable=96), bad)


def refinement(data, old):
    refinement_baseline(old)
    for q, prev, (r, n) in zip(data["rows"], old["rows"], itertools.product(PARAMETERS, GRIDS), strict=True):
        mass, slope = reference(r)
        require((q["x"], q["segments"]) == ([r], n) and q["discrete"] and analytical(q["seeding"])
                and valid(q["base"]) and valid(q["rounded"]), (r, n))
        passed = max(abs(q["mm3"]/mass-1), abs(q["slope"]/slope-1)) < .01
        require(q["ok"] == q["continuous"] == passed == (n >= 48), (r, n))
        require(q["base"]["vertices"] == prev["base"]["vertices"]+12
                and q["base"]["triangles"] == prev["base"]["triangles"]+24, (r, n))
        for p, b, h in zip(q["slopes"], q["probes"], STEPS, strict=True):
            require(p["h"] == b["h"] == h and b["ok"] and max(b["errors"].values()) < 1e-6
                    and max(abs(p[k]/q["slope"]-1) for k in ("fresh", "replay")) < 1e-6, (r, n, h))
        print("Radius", r, n, q["relative_slope"], q["relative_volume"])


def timing(old, candidate):
    for k in ("capture_ms", "replay_ms", "reverse_ms"):
        paired = []
        for a, b in zip(rows(old, "cost"), rows(candidate, "cost"), strict=True):
            require(a["ok"] and b["ok"] and len(a["trials"]) == len(b["trials"]) == 6, a["id"])
            paired.append([median(q[k] for q in r["trials"][1:]) for r in (a, b)])
        ratio = [y/x for x, y in paired]
        print(k, [median(x) for x in zip(*paired)], median(ratio), max(ratio), sum(x > 1 for x in ratio))


def repeat_timing(d):
    for suffix in ("-before", ""):
        sample, main = [json.loads((d/("round-"+k+suffix+".json")).read_bytes()) for k in ("repeat", "cost")]
        require(sample["sha256"] == main["sha256"], suffix)
        specs = [q for q in inputs("cost", False) if q["id"] in (5, 12) and q["method"] == "fillet"]
        durations = {}
        for r, (block, spec) in zip(sample["rows"], itertools.product(range(4), specs), strict=True):
            require(r["block"] == block and all(r[k] == v for k, v in spec.items())
                    and r["ok"] and len(r["trials"]) == 6, (block, spec))
            key = "capture_ms" if r["id"] == 12 else "replay_ms"
            durations.setdefault(key, []).extend(t[key] for t in r["trials"][1:])
        print("Repeated"+suffix, {k: median(v) for k, v in durations.items()})


def selective_baseline(data):
    for row, spec in zip(data["rows"], pilot_inputs(), strict=True):
        require(all(row[k] == v for k, v in spec.items()) and not row["ok"], spec)
        capture, step = row["capture"], row["step"]
        require(capture["accepted"] and step["accepted"] and step["solids"] == 1, spec)
        mesh = capture["mesh"]
        if row["reason"] == "regular":
            require(row["step_ok"] and step["valid"] and valid(mesh)
                    and abs(step["mm3"]/row["reference_mm3"]-1) < 1e-8
                    and "TopologyChangedError" in row["error"] and "local_probe" in row["error"], spec)
        elif row["reason"] == "collapse":
            require(not step["valid"], spec)
        elif row["count"] == 1:
            require(abs(step["outside_mm"]-.001) < 1e-10, spec)
        else:
            require(not mesh["closed"] and mesh["disagree"] == 4, spec)
    print("Selective pilot reproduced six probe failures and twelve accepted limit cases")


def verify(d):
    read = lambda name: json.loads((d/(name+".json")).read_bytes())
    new = read("round-static")
    old = read("round-static-before")

    def report(name, before=False):
        q = read(name)
        require(q["sha256"] == (old if before else new)["sha256"], name)
        if not before:
            require(q["revision"] == new["revision"], name)
        return q

    static(old, old=True)
    prior_motion(report("round-motion-before", True))
    for reserved, suffix in ((False, ""), (True, "-reserved")):
        static(report("round-static"+suffix), reserved)
        data = report("round-motion"+suffix)
        require(data["mode"] == "motion" and data["seed"] == (SEED if reserved else None), suffix)
        audit_motion(data["rows"], ((r["id"], r, r["segments"]) for r in inputs("motion", reserved)))
    refinement(report("fillet"), report("fillet-before", True))
    before = read("all-controls/after")
    for a, b in zip(before["rows"], report("round-controls/blends")["rows"], strict=True):
        require(b["ok"] and b["step"]["ok"] and b["48"]["ok"], (b["kind"], b["size_mm"]))
        if a["kind"] != "fillet" or a["scope"] != "all":
            require(discrepancy(a, b) < 1e-12, (a["kind"], a["size_mm"]))
    require(geometry(report("round-controls/selective-static"))["passed"] == 45, "selective")
    motion(report("round-controls/selective-motion"))
    chamfers(report("round-controls/all-static")["rows"], False)
    data = report("round-controls/all-motion")
    from validate_all_chamfers import inputs as bevel_inputs
    audit_motion(data["rows"], ((r["id"], r, r["segments"]) for r in bevel_inputs("motion", False)))
    selective_baseline(report("selection-fillet-before"))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    report = verify(folder)
    repeat_timing(folder)
    timing(report("round-cost-before", True), report("round-cost"))
