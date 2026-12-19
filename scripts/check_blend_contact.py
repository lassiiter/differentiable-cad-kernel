"""Audit blend contact, motion and timing evidence, including the original failures."""

import argparse
from collections import Counter, defaultdict
import hashlib
from itertools import product
import json
from pathlib import Path
from statistics import median

import numpy as np

from check_bore_study import require
from check_two_drilled_rounds import clearance
from probe_rounded_clearance import target
from validate_blend_contact import cases, steps, SEED
from validate_bore_arrays import analytical, RESOLUTIONS
from validate_drilled_rounds import reference
from validate_opening_replay import valid


def read(path):
    return json.loads(path.read_bytes())


def records(data, mode, reserved):
    require(data["mode"] == mode and data["seed"] == (SEED if reserved else None), mode)
    for row, case in zip(data["rows"], cases(mode, reserved), strict=True):
        require(all(row[k] == v for k, v in case.items()), case)
        yield row


def calls(observed, gap, old, miss):
    for key in ("capture", "step"):
        q = observed[key]
        require(0 < q["ms"] < float("inf") and q["accepted"] == (gap > 0 or miss), q)
        if not q["accepted"]:
            require(("uncertified surface-surface intersection" in q["reason"] or
                     old and "degraded" in q["reason"]) and
                    (old or "Cylinder × Cylinder" in q["reason"]), q)
        elif key == "capture":
            require(q["vertices"] > 0, q)


def geometry(q, gap, expected, miss):
    curves = dict(LINE=25, CIRCLE=26) if gap > 0 else dict(LINE=27, CIRCLE=28)
    if gap < 0:
        if miss:
            curves["LINE"] += 2
        else:
            curves["BSPLINE"] = 2
    require(q["valid"] and q["faces"] == 27 and q["curves"] == curves
            and q["edges"] == sum(curves.values()) and q["ok"] != miss, gap)
    require(Counter(e["curve"] for e in q["trims"]) == curves, gap)
    pairs = Counter(tuple(sorted(k for k, _ in e["support"])) for e in q["trims"])
    require(pairs == Counter({("CYLINDER",): 1, ("CYLINDER", "PLANE"): 26 if gap > 0 else 30,
                              ("CYLINDER", "SPHERE"): 24, ("CYLINDER", "CYLINDER"): 2 if gap < 0 else 0}), gap)
    residuals = [v for e in q["trims"] for _, v in e["support"]]
    require(min(residuals) >= 0 and max(residuals) == q["max_mm"], gap)
    error = abs(q["volume"]/expected-1)
    require(abs(error-q["volume_rel"]) < 1e-12 and (error >= 1e-8) == (miss and gap == -.001), gap)
    if miss:
        bad = [e for e in q["trims"] if any(v >= 1e-6 for _, v in e["support"])]
        require(len(bad) == 2 and all(e["curve"] == "LINE" and
                abs(max(v for _, v in e["support"])+gap) < 1e-10 for e in bad), gap)
    else:
        require(q["max_mm"] < 1e-6, gap)
    if gap > 0:
        c = q["clear"]
        require(c["valid"] and c["ok"] and c["contacts"] == 48 and c["curves"] == curves
                and c["surfaces"] == dict(PLANE=6, CYLINDER=13, SPHERE=8) and c["volume_rel"] < 1e-8, gap)
        for key in ("center_mm", "bounds_mm", "vertex_mm", "rim_mm", "arc_mm", "radius_mm", "axis", "normal"):
            require(0 <= c[key] < 1e-6, (gap, key))


def static(data, old, reserved):
    total, worst = Counter(), Counter()
    for row in records(data, "static", reserved):
        x, g = row["x"], row["gap"]
        miss = old and row["id"] in (22, 23)
        expected = target(g, x[1], x[3], x[4])
        require(abs(expected-row["expected"]) < 1e-10 and row["ok"] != miss, row["id"])
        calls(row["calls"], g, old, miss)
        require(("dcad" in row) == (g > 0 or miss), row["id"])
        total["clear" if g > 0 else "miss" if miss else "cross" if g < 0 else "touch"] += 1
        for key in ("occt", "dcad"):
            if key in row:
                q = row[key]
                geometry(q, g, expected, miss and key == "dcad")
                for k in ("max_mm", "volume_rel"):
                    worst[key+"_"+k] = max(worst[key+"_"+k], q[k])
        if g <= 0:
            continue
        ref = reference("all", x, row["shift"])
        require(abs(ref["mm3"]-expected) < 1e-9, g)
        for n in RESOLUTIONS:
            q = row[str(n)]
            require(q["ok"] and valid(q["mesh"]) and valid(q["rounded"]) and analytical(q["seeding"]), g)
            ref_g = np.array(ref["gradient"])
            e = abs(q["gradient"]-ref_g)/np.maximum(1., abs(ref_g))
            volume = abs(q["mesh"]["signed_mm3"]/expected-1)
            require(max(abs(e-q["scaled"])) < 1e-10 and abs(volume-q["volume_rel"]) < 1e-10, g)
            passed = max(volume, *e) < .01
            total[str(n)] += int(passed)
            require(n < 48 or passed, g)
            worst[f"slope_{n}"] = max(worst[f"slope_{n}"], float(max(e)))
            worst[f"volume_{n}"] = max(worst[f"volume_{n}"], volume)
    print("Static", dict(total), dict(worst))


def motion(data, old, reserved):
    total, worst = Counter(), Counter()
    fields = {"adjoint", "fresh_velocity", "fresh_position", "fresh_normal",
              "frozen_velocity", "frozen_position", "frozen_normal"}
    for r in records(data, "motion", reserved):
        fail = old and r["id"] in (2, 3, 18, 19)
        require(valid(r["base"]) and analytical(r["seeding"]) and r["ok"] != fail, r["id"])
        for q, (i, h) in zip(r["probes"], product(range(9), steps(r["gap"])), strict=True):
            require((q["parameter"], q["h"]) == (i, h) and "error" not in q, (r["id"], i))
            for b, sign in zip(q["ends"], (1, -1), strict=True):
                require(b["ok"] and b["sign"] == sign and b["signature"] and b["same_layout"]
                        and valid(b["mesh"]) and valid(b["replay"])
                        and min(b["rounded_cos"], b["rounded_replay_cos"]) > 0, b)
                for key in ("normal", "position_mm"):
                    require(0 <= b[key] < 1e-7, b)
                    worst[key] = max(worst[key], b[key])
                total["edits"] += 1
            require(set(q["errors"]) == fields and min(q["errors"].values()) >= 0, i)
            require(q["ok"] == (max(q["errors"].values()) < 1e-6)
                    and q["ok"] != (fail and i in (3, 4, 5)), (r["id"], i))
            for key, value in q["errors"].items():
                worst[key] = max(worst[key], value)
            total["pass" if q["ok"] else "fail"] += 1
    print("Motion", dict(total), dict(worst))


def earlier(folder):
    past = folder.parent/"two-drilled-rounds"
    for key, original in (("wide", "wide"), ("edges", "wide-edges"), ("short", "clearance")):
        before = read(folder/(key+"-before.json"))
        after = read(folder/(key+".json"))
        require(before["rows"] == read(past/(original+".json"))["rows"], key)
        if key != "edges":
            clearance(before, "wide" if key == "wide" else "final")
            clearance(after, "final")
        else:
            for first, last in zip(before["rows"], after["rows"], strict=True):
                require(first["offset"] == last["offset"] and first["occt"] == last["occt"]
                        and "uncertified" in last["dcad"]["refused"], key)
    for gap, a, b in zip((.001, .00001, 0., -.0001, -.001, -.01),
                         read(folder/"trim-before.json"), read(folder/"trim.json"), strict=True):
        require(gap == a["gap"] == b["gap"], gap)
        if gap > 0:
            require(a == b and not b["degraded"] and b["edges"] == [], gap)
        else:
            require("uncertified" in b["refused"], gap)
            if gap in (-.0001, -.001):
                require(not a["degraded"] and len(a["edges"]) == 2, gap)
                require(sorted(e["a"][2] for e in a["edges"]) == [0., 8.], gap)
                for edge in a["edges"]:
                    sides = {s["radius"]: s["chord_errors"] for s in edge["supports"]}
                    require(set(sides) == {1., 2.5} and all(len(v) == 17 for v in sides.values())
                            and max(sides[2.5]) < 1e-9 and abs(max(sides[1.])+gap) < 1e-10, gap)
            else:
                require(a["degraded"], gap)


def costs(data, old=False, reserved=False):
    groups = defaultdict(dict)
    for row in records(data, "cost", reserved):
        g = row["gap"]
        missed = not reserved and row["id"] in (22, 23)
        require(len(row["trials"]) == 6 and row["ok"] != (old and missed), row["id"])
        for t in row["trials"]:
            calls(t, g, old, old and missed)
        label = "clear" if g > 0 else "changed" if missed else "refused"
        for name in ("capture", "step"):
            groups[label, name][row["id"]] = median(t[name]["ms"] for t in row["trials"][1:])
    return groups


def timings(folder):
    for stem in ("cost", "repeat", "reverse"):
        old = costs(read(folder/(stem+"-before.json")), old=True)
        new = costs(read(folder/(stem+".json")))
        for key, values in old.items():
            ratios = [new[key][i]/v for i, v in values.items()]
            print(stem, key, len(values), median(values.values()), median(new[key].values()),
                  "paired", median(ratios), "max", max(ratios))
    for key, values in costs(read(folder/"cost-reserved.json"), reserved=True).items():
        print("Reserved", key, median(values.values()))


def controls(folder, rerun=None):
    sources = {}
    for prefix in ("round", "fillet", "selective", "all"):
        for mode in ("static", "motion"):
            name = f"{prefix}-{mode}.json"
            sources[name] = "two-drilled-rounds/controls/"+name
    sources["blends.json"] = "two-drilled-rounds/controls/blends.json"
    for prefix, source in (("single", "drilled-rounds"), ("double", "two-drilled-rounds")):
        for suffix, mode in product(("", "-reserved"), ("static", "motion")):
            sources[f"{prefix}{suffix}-{mode}.json"] = f"{source}/{mode}{suffix}.json"
    recorded = read(folder/"controls.json")
    builds = set()
    baseline = read(folder/"static.json")
    for name, source in sources.items():
        data = read(folder.parent/source)
        rows = data.pop("rows")
        digest = hashlib.sha256(json.dumps(rows, sort_keys=True, allow_nan=False).encode()).hexdigest()
        if rerun is not None:
            fresh = read(rerun/name)
            require(fresh.pop("rows") == rows, name)
            builds.add((fresh.pop("revision"), fresh.pop("sha256")))
            require(fresh == {k: v for k, v in data.items() if k not in ("revision", "sha256")}, name)
        q = recorded[name]
        for key in ("revision", "sha256"):
            data[key] = baseline[key]
        require(q == dict(header=data, source=source, count=len(rows), rows_sha256=digest), name)
    require(set(recorded) == set(sources), "control runs")
    if rerun is not None:
        require(len(builds) == 1, "multiple control builds")
        print("Rerun build", builds.pop())
    print("Identical control series", len(recorded))


def web(data):
    from math import acos, pi, sqrt
    from probe_bore_web import cases as web_cases, mass
    for r, (scope, g) in zip(data["rows"], web_cases(), strict=True):
        x = [12., 10., 8., 1.25, 1., 5., 5., 0., 0., 1., 7.+g, 5.]
        d = 2+g
        area = 2*acos(d/2)-.5*d*sqrt(4-d*d) if d < 2 else 0.
        ref = (mass(scope, x, [0., 0., 0.])["mm3"] if scope != "plain" else 960-16*pi)+8*area
        require(r["scope"] == scope, g)
        if scope != "plain":
            require(r["occt"]["valid"] and abs(r["occt"]["volume"]/ref-1) < 1e-8, g)
        if g <= 0:
            m = r["display"]
            require(valid(m) == (g not in (-.001, -.1)), g)
            if g in (0., -.00001, -.0001):
                require(m["triangles"] == 2*m["vertices"]+4, g)
        require(r["x"] == x and g == r["gap"] and abs(ref-r["expected"]) < 1e-10, g)
        require(r["calls"]["capture"]["accepted"], g)
        if g in (-.001, -.1):
            q = r["calls"]["step"]
            require(not q["accepted"] and "CLOSED_SHELL" in q["reason"], g)
            continue
        s = r["step"]
        require(r["calls"]["step"]["accepted"] and s["valid"] == (g > 0 or g in (-.01, -.5)), g)
        err = abs(s["volume"]/ref-1)
        require(abs(err-s["volume_rel"]) < 1e-12 and (err >= 1e-8) == (g in (-.0001, -.5)), g)
        if g > 0:
            require(r["mesh"]["ok"] and r["motion"] and len(r["probes"]) == 8
                    and all(q["ok"] for q in r["probes"]), g)
    print("Web pilot reproduced four stocks with six failing cases each")


def verify(folder, rerun=None):
    info = read(folder/"suites.json")
    for path in folder.glob("*.json"):
        if path.stem in ("suites", "controls", "trim", "trim-before"):
            continue
        data = read(path)
        old = path.stem.endswith("-before")
        saved = path.stem in ("repeat-before", "reverse-before")
        require(data["revision"] == info["previous" if old and not saved else "revision"]
                and data["sha256"] == info["previous_sha256" if old else "sha256"], path.name)
    earlier(folder)
    for suffix in ("-before", "", "-reserved"):
        for name, audit in (("static", static), ("motion", motion)):
            audit(read(folder/(name+suffix+".json")), suffix == "-before", suffix == "-reserved")
    web(read(folder/"web.json"))
    timings(folder)
    controls(folder, rerun)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--rerun-controls", type=Path,
                        help="compare fresh control rows and settings to archived runs")
    args = parser.parse_args()
    verify(args.folder, args.rerun_controls)
