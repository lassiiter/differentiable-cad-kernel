"""Audit native drilled fillet runs, including the earlier cap and spin failures."""

import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
from statistics import median

import numpy as np

from check_all_motion import static as all_chamfers
from check_bore_study import require
from check_box_fillets import static as all_fillets
from check_selective_chamfers import audit_motion, discrepancy, geometry, motion
from check_selective_fillets import static as selective_fillets
from probe_double_drilled_rounds import mass
from validate_all_chamfers import inputs as bevel_inputs
from validate_bore_arrays import analytical, inputs as bore_inputs, RESOLUTIONS, STEPS
from validate_box_fillets import inputs as round_inputs
from validate_drilled_rounds import inputs, reference, SEED, SCOPES
from validate_opening_replay import valid
from validate_selective_fillets import inputs as fillet_inputs


def rows(data, mode, reserved=False):
    require(data["mode"] == mode and data["seed"] == (SEED if reserved else None), mode)
    for q, template in zip(data["rows"], inputs(mode, reserved), strict=True):
        require("error" not in q and all(q[k] == v for k, v in template.items()), template)
        yield q


def static(data, reserved=False, old=False):
    maxima, counts = Counter(), Counter()
    slopes = []
    for r in rows(data, "static", reserved):
        scope = r["scope"]
        k = dict(one=1, vertical=4, all=12)[scope]
        missed = old and k == 12 and r["x"][3] == .25
        require(r["ok"] != missed, r["id"])
        for key, edit in (("nominal", 0.), ("edited", .01)):
            x = r["x"].copy()
            x[4] += edit
            q = r[key]
            # Compare JSON scalars, including NumPy's double precision results.
            ref = json.loads(json.dumps(reference(scope, x, r["shift"])))
            require(discrepancy(q["expected"], ref) < 1e-10, key)
            for name in ("occt", "dcad"):
                p = q[name]
                require(p["ok"] and p["valid"] and p["contacts"] == (4*k if k == 12 else 2*k)
                        and p["surfaces"] == dict(PLANE=6, CYLINDER=k+1, **({"SPHERE": 8} if k == 12 else {}))
                        and p["curves"] == dict(LINE=13+k, CIRCLE=2*k+2), (r["id"], key, name))
                counts[name] += 1
                for field in ("center_mm", "bounds_mm", "vertex_mm", "rim_mm", "arc_mm",
                              "radius_mm", "axis", "normal", "volume_rel"):
                    require(0 <= p[field] < (1e-8 if field == "volume_rel" else 1e-6), field)
                    maxima[field] = max(maxima[field], p[field])
        ref = r["nominal"]["expected"]
        g = np.array(ref["gradient"])
        for n in RESOLUTIONS:
            q = r[str(n)]
            require(valid(q["mesh"]) and valid(q["rounded"]) and analytical(q["seeding"]), (n, scope))
            err = np.abs(q["gradient"]-g)/np.maximum(1., np.abs(g))
            vol = abs(q["mesh"]["signed_mm3"]/ref["mm3"]-1)
            require(max(abs(q["scaled"]-err)) < 1e-10 and abs(q["volume_rel"]-vol) < 1e-10, scope)
            passed = max(*err, vol) < .01
            require(q["ok"] == (n < 48 or passed) and (n != 48 or passed != missed), (n, r["id"]))
            counts["native"] += 1
            counts[f"{n}_continuous"] += int(passed)
            for key, v in (("volume", vol), ("dimension", max(err[:3])), ("round", err[3]),
                           ("drill", err[4]), ("position", max(err[5:7])), ("pose", max(err[7:]))):
                maxima[f"{n}_{key}"] = max(maxima[f"{n}_{key}"], float(v))
            if n == 48:
                slopes.append(float(max(err)))
    print("Static", dict(counts), "median maximum slope", median(slopes), dict(maxima))


def baseline(data):
    bad, cases, worst = Counter(), Counter(), Counter()
    for r in rows(data, "motion"):
        scope = r["scope"]
        require(r["ok"] == (scope == "one") and valid(r["base"]) and analytical(r["seeding"]), r["id"])
        cases[scope] += 1
        for q, (i, h) in zip(r["probes"], product(range(9), STEPS), strict=True):
            fail = (scope == "vertical" and i in (1, 6)) or (scope == "all" and i in (7, 8))
            require(q["ok"] != fail and (i, h) == (q["parameter"], q["h"]), (scope, i, h))
            bad["pairs"] += fail
            for b, sign in zip(q["ends"], (1, -1), strict=True):
                require(b["sign"] == sign and b["signature"] and valid(b["mesh"]) and valid(b["replay"])
                        and min(b["rounded_cos"], b["rounded_replay_cos"]) > 0, b)
                require(b["same_layout"] == (scope != "vertical" or not fail), b)
                require(b["ok"] == (b["same_layout"] and max(b["position_mm"], b["normal"]) < 1e-7), b)
                bad["layout"] += not b["same_layout"]
                bad["replay"] += max(b["position_mm"], b["normal"]) >= 1e-7
                worst["position"] = max(worst["position"], b["position_mm"])
            if "errors" in q:
                error = max(q["errors"].values())
                require((error < 1e-6) == q["ok"], q)
                bad["derivatives"] += not q["ok"]
                worst["derivatives"] = max(worst["derivatives"], error)
            else:
                require(any(not b["ok"] for b in q["ends"]) and fail, q)
    require(cases == Counter(dict.fromkeys(SCOPES, 12))
            and bad == Counter(pairs=96, layout=96, replay=32, derivatives=32), bad)
    print("Old motion", dict(bad), dict(worst))


def controls(report):
    drilled = report("controls/drilled")["rows"]
    require(len(drilled) == 9, "drilled")
    for q in drilled:
        require(q["capture"]["ok"] and q["exchange"]["ok"] and analytical(q["capture"]["seeding"]), q)
    for r, scope in zip(report("controls/motion")["rows"], SCOPES, strict=True):
        require(r["scope"] == scope and r["ok"] and len(r["probes"]) == 18, scope)
    blends = report("controls/blends")["rows"]
    require(len(blends) == 18 and all(r["ok"] and r["48"]["ok"] and r["step"]["ok"] for r in blends), "blends")
    require(geometry(report("controls/selective-static"))["passed"] == 45, "selective chamfers")
    motion(report("controls/selective-motion"))
    all_chamfers(report("controls/all-static")["rows"], False)
    all_fillets(report("controls/round-static"))
    selective_fillets(report("controls/fillet-static"))
    for name, specs in (("all", bevel_inputs), ("fillet", fillet_inputs), ("round", round_inputs)):
        audit_motion(report("controls/"+name+"-motion")["rows"],
                     ((q["id"], q, q["segments"]) for q in specs("motion", False)))
    for mode, name in (("static", "arrays"), ("controls", "refusals")):
        data = report("controls/"+name)
        require(data["mode"] == mode, name)
        for r, case in zip(data["rows"], bore_inputs(mode, False, [0, 1], None), strict=True):
            require(r["ok"] and all(r[k] == v for k, v in case.items()), case)
        print(name, len(data["rows"]))


def double(old, new):
    require(old["rows"] == new["rows"], "second cut changed")
    for r, scope, passed, flips, moved in zip(new["rows"], SCOPES, (24, 20, 6), (0, 8, 23), (0, 0, 4), strict=True):
        x = [12., 10., 8., 1.25, 1., 4., 5., 23., -31., 1., 8., 5.]
        require(r["scope"] == scope and r["x"] == x and r["shift"] == [2., -7., 4.]
                and r["segments"] == 48 and r["ok"] == (scope == "one"), scope)
        ref = mass(scope, x, r["shift"])
        m = r["mesh"]
        g = np.asarray(ref["gradient"])
        require(r["step"]["ok"] and r["step"]["volume_rel"] < 1e-8 and m["ok"]
                and max(abs(m["gradient"]-g)/np.maximum(1., abs(g))) < .01
                and abs(m["mesh"]["signed_mm3"]/ref["mm3"]-1) < .01
                and valid(m["mesh"]) and valid(m["rounded"]) and analytical(m["seeding"])
                and analytical(r["seeding"]) and valid(r["base"]), scope)
        counts = Counter()
        for q, (i, h) in zip(r["probes"], product(range(12), STEPS), strict=True):
            require((q["parameter"], q["h"]) == (i, h) and "error" not in q, scope)
            for b, sign in zip(q["ends"], (1, -1), strict=True):
                require(b["sign"] == sign and valid(b["mesh"]) and valid(b["replay"])
                        and min(b["rounded_cos"], b["rounded_replay_cos"]) > 0 and b["signature"]
                        and b["normal"] < 1e-7 and b["ok"] == (b["same_layout"] and b["position_mm"] < 1e-7), scope)
                counts["layout"] += not b["same_layout"]
                counts["moved"] += b["position_mm"] >= 1e-7
            require(q["ok"] == all(b["ok"] for b in q["ends"]), scope)
            if q["ok"]:
                require(len(q["errors"]) == 7 and max(q["errors"].values()) < 1e-6, scope)
                counts["passed"] += 1
        require(counts == Counter(passed=passed, layout=flips, moved=moved), counts)
        print("Second cut", scope, dict(counts))


def cost(a, b):
    pairs = list(zip(rows(a, "cost"), rows(b, "cost"), strict=True))
    for key in ("vertices", "triangles", "build_ms", "plan_ms", "capture_ms", "replay_ms", "reverse_ms"):
        values = []
        for pair in pairs:
            for row in pair:
                require(row["ok"] and len(row["trials"]) == 6, row["id"])
                require(all(0 < t[key] < float("inf") for t in row["trials"]), key)
            values.append([median(t[key] for t in row["trials"][1:]) for row in pair])
            if key in {"vertices", "triangles"}:
                k = dict(one=1, vertical=4, all=12)[pair[0]["scope"]]
                require(values[-1][1]-values[-1][0] == k * (1 if key == "vertices" else 2), key)
        ratios = [y/x for x, y in values]
        print(key, [median(t) for t in zip(*values)], "ratio", median(ratios), "max", max(ratios),
              "slower", sum(v > 1 for v in ratios), "worst pair", values[ratios.index(max(ratios))])


def verify(folder, timing=True):
    read = lambda key: json.loads((folder/(key+".json")).read_bytes())
    old, new = read("static-before"), read("static")

    def report(key):
        data = read(key)
        source = old if key.endswith("-before") else new
        require(data["sha256"] == source["sha256"] and data["revision"] == source["revision"], key)
        return data

    static(old, old=True)
    baseline(report("motion-before"))
    for reserved, suffix in ((False, ""), (True, "-reserved")):
        static(report("static"+suffix), reserved)
        data = report("motion"+suffix)
        require(data["mode"] == "motion" and data["seed"] == (SEED if reserved else None), suffix)
        audit_motion(data["rows"], ((q["id"], q, q["segments"]) for q in inputs("motion", reserved)))
    controls(report)
    def saved(key):
        data = read(key)
        require(data["sha256"] == old["sha256"] and data["revision"] == new["revision"], key)
        return data

    double(saved("double-before"), report("double"))
    if timing:
        cost(report("cost-before"), report("cost"))
        cost(saved("repeat-before"), report("repeat"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    verify(parser.parse_args().folder)
