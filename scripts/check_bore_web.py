"""Audit the parallel bore study, including failures and unsupported cases."""

import argparse
from collections import Counter, defaultdict
import hashlib
from itertools import product
import json
from math import pi
from pathlib import Path
from statistics import median

import numpy as np

from check_bore_study import require
from probe_bore_junctions import cases as crossings
from probe_joined_arcs import COUNTS, PARAMS, RULES, values
from validate_bore_web import active, cases, reference, SEED, CONFIRM, steps
from validate_bore_arrays import analytical, RESOLUTIONS
from validate_opening_replay import valid


def read(path):
    return json.loads(path.read_bytes())


def records(data, mode, reserved, generate=cases):
    seed = CONFIRM if reserved == "confirm" else SEED
    require(data["mode"] == mode and data["seed"] == (seed if reserved else None), mode)
    for r, case in zip(data["rows"], generate(mode, reserved, seed), strict=True):
        require(all(r[k] == v for k, v in case.items()), case)
        yield r


def check_calls(q, g, old):
    for key in ("capture", "step"):
        a = q[key]
        accepted = g > 0 or old and (key == "capture" or g not in (-.001, -.1))
        require(a["accepted"] == accepted and 0 < a["ms"] < float("inf"), (key, g))
        if not accepted:
            reason = "CLOSED_SHELL" if old else "uncertified surface-surface intersection for Cylinder × Cylinder"
            require(reason in a["reason"], a)
        elif key == "capture":
            require(a["vertices"] > 0, a)


def check_solid(q, scope, g, expected, before):
    k = dict(plain=0, one=1, vertical=4, all=12)[scope]
    cylinders = k+2
    require(Counter(e["curve"] for e in q["trims"]) == q["curves"]
            and q["edges"] == len(q["trims"]), g)
    residuals = [v for e in q["trims"] for _, v in e["support"]]
    require(min(residuals) >= 0 and max(residuals) == q["max_mm"], g)
    error = abs(q["volume"]/expected-1)
    require(abs(error-q["volume_rel"]) < 1e-12, g)
    if before and g <= 0:
        require(q["valid"] == (g in (-.01, -.5)) and q["ok"] == (g == -.01), g)
        require((error >= 1e-8) == (g in (-.0001, -.5)), g)
        require((max(residuals) >= 1e-6) == (g == -.5), g)
        return
    require(q["valid"] and q["ok"] and error < 1e-8 and max(residuals) < 1e-6, g)
    if g > 0:
        require(q["faces"] == 6+cylinders+(8 if k == 12 else 0)
                and q["curves"] == dict(LINE=14+k, CIRCLE=4+2*k), g)
        pairs = Counter(tuple(sorted(key for key, _ in e["support"])) for e in q["trims"])
        require(pairs == Counter({("CYLINDER",): 2, ("PLANE", "PLANE"): 12-k,
                                  ("CYLINDER", "SPHERE"): 24 if k == 12 else 0,
                                  ("CYLINDER", "PLANE"): 28 if k == 12 else 4+4*k}), g)
    elif g < 0:
        generators = [e for e in q["trims"] if sorted(k for k, _ in e["support"]) == ["CYLINDER"]*2]
        # An exposed seam can divide a cylinder into two adjacent faces.
        extra = q["faces"] - (6+cylinders+(8 if k == 12 else 0))
        require(0 <= extra <= 2 and len(generators) == 2+extra
                and all(e["curve"] == "LINE" for e in generators), g)
    else:
        require(any(len(e["support"]) == 3 for e in q["trims"]), g)


def static(data, old=False, reserved=False):
    total, worst = Counter(), Counter()
    slopes = []
    for r in records(data, "static", reserved):
        g, scope = r["gap"], r["scope"]
        ref = reference(scope, r["x"], r["shift"])
        require(abs(r["expected"]-ref["mm3"]) < 1e-10, r["id"])
        check_calls(r["calls"], g, old)
        require(("dcad" in r) == r["calls"]["step"]["accepted"], r["id"])
        for key in ("occt", "dcad"):
            if key in r:
                q = r[key]
                check_solid(q, scope, g, ref["mm3"], old and key == "dcad")
                for field in ("max_mm", "volume_rel"):
                    worst[key+"_"+field] = max(worst[key+"_"+field], q[field])
        diff_error = old and scope == "plain" and g in (.0001, .00001)
        require(r["ok"] == (not old or g > 0 and not diff_error), r["id"])
        total["clear" if g > 0 else "tangent" if g == 0 else "crossing"] += 1
        if g <= 0 and not old:
            require(r["outcome"] == "unsupported" and "24" not in r and "48" not in r, g)
            continue
        for n in RESOLUTIONS:
            q = r[str(n)]
            if g <= 0:
                if g == -.01 and n == 48:
                    require(not q["ok"] and .087 < max(q["scaled"]) < .088, g)
                continue
            m = q["mesh"]
            require(q["genus_ok"] and m["triangles"] == 2*m["vertices"]+4 and valid(m)
                    and valid(q["rounded"]) and analytical(q["seeding"]), r["id"])
            if diff_error:
                require(not q["ok"] and "inconsistent" in q["error"], g)
                continue
            exact = np.array(ref["gradient"])
            scaled = abs(q["gradient"]-exact)/np.maximum(abs(exact), 1.)
            volume = abs(m["signed_mm3"]/ref["mm3"]-1)
            require(max(abs(scaled-q["scaled"])) < 1e-10 and abs(volume-q["volume_rel"]) < 1e-10, g)
            passed = max(*scaled, volume) < .01
            require(q["ok"] and (n == 24 or passed), (n, g))
            total[str(n)] += int(passed)
            worst[f"slope_{n}"] = max(worst[f"slope_{n}"], float(max(scaled)))
            worst[f"volume_{n}"] = max(worst[f"volume_{n}"], float(volume))
            if n == 48:
                slopes.append(float(max(scaled)))
    print("Static", dict(total), "median fine slope", median(slopes), "worst", dict(worst))


def placement(data, reserved):
    worst = Counter()
    fields = ("center_mm", "vertex_mm", "bounds_mm", "rim_mm", "arc_mm", "radius_mm", "axis", "normal")
    for r in records(data, "placement", reserved):
        k = dict(plain=0, one=1, vertical=4, all=12)[r["scope"]]
        surfaces = dict(PLANE=6, CYLINDER=k+2)
        if k == 12:
            surfaces["SPHERE"] = 8
        for source in ("dcad", "occt"):
            q = r[source]
            require(r["ok"] and q["valid"] and q["ok"] and q["surfaces"] == surfaces
                    and q["curves"] == dict(LINE=14+k, CIRCLE=4+2*k)
                    and q["contacts"] == k*(4 if k == 12 else 2), (source, r["id"]))
            require(0 <= q["volume_rel"] < 1e-8 and all(0 <= q[key] < 1e-6 for key in fields), q)
            for key in (*fields, "volume_rel"):
                worst[key] = max(worst[key], q[key])
    print("Placement", len(data["rows"]), dict(worst))


def junctions(data, reserved):
    worst = Counter()
    for r in records(data, "junctions", reserved, crossings):
        require(r["ok"] and r["matches"] == [1, 1], r["id"])
        for key in ("endpoint_mm", "arc_mm", "center_mm"):
            require(0 <= r[key] < 1e-6, r["id"])
            worst[key] = max(worst[key], r[key])
    print("OCCT junctions", len(data["rows"]), dict(worst))


def motion(data, old=False, reserved=False):
    worst, count = Counter(), Counter()
    for r in records(data, "motion", reserved):
        g = r["gap"]
        if g < 0:
            check_calls(r["calls"], g, old)
            if old:
                require(not r.get("unsupported"), g)
                count["overlap_motion_pass"] += int(r["ok"])
            else:
                require(r["ok"] and r["unsupported"] and "probes" not in r, g)
                count["unsupported"] += 1
            continue
        failed = old and r["scope"] == "plain"
        require(r["ok"] != failed, r["id"])
        if failed and g in (.0001, .00001):
            require("inconsistent" in r["error"], g)
            count["diff_error"] += 1
            continue
        require(valid(r["base"]) and analytical(r["seeding"]), g)
        axes = range(len(active(r["scope"], r["x"])))
        changed = False
        for q, (i, h) in zip(r["probes"], product(axes, steps(g)), strict=True):
            require(q["parameter"] == i and q["h"] == h and "error" not in q, (g, i))
            for b, sign in zip(q["ends"], (1, -1), strict=True):
                require(b["sign"] == sign and b["signature"] and valid(b["mesh"]) and valid(b["replay"])
                        and min(b["rounded_cos"], b["rounded_replay_cos"]) > 0, (g, i, h))
                require(b["ok"] == b["same_layout"], g)
                for key in ("normal", "position_mm"):
                    require(0 <= b[key] < 1e-7, g)
                    worst[key] = max(worst[key], b[key])
                count["edits"] += 1
                count["changed"] += not b["same_layout"]
            if not all(b["ok"] for b in q["ends"]):
                require(failed and not q["ok"] and "errors" not in q, g)
                changed = True
                count["lost_pairs"] += 1
                continue
            require(q["ok"] and set(q["errors"]) == {"adjoint", "fresh_velocity", "fresh_position",
                    "fresh_normal", "frozen_velocity", "frozen_position", "frozen_normal"}, (g, i))
            for key, v in q["errors"].items():
                require(0 <= v < 1e-6, (key, v))
                worst[key] = max(worst[key], v)
            count["pairs"] += 1
        require(changed == failed, g)
    print("Motion", dict(count), dict(worst))


def cost(data, old=False, reserved=False):
    groups = defaultdict(dict)
    for r in records(data, "cost", reserved):
        g = r["gap"]
        require(len(r["trials"]) == 6, g)
        # Baseline accepted calls are timed even for geometrically wrong bodies.
        require(r["ok"] == (not old or g not in (0., -.001, -.1)), g)
        for q in r["trials"]:
            check_calls(q, g, old)
        for key in ("capture", "step"):
            group = "clear" if g > 0 else "old_export_failure" if g in (-.001, -.1) else "contact"
            groups[group, key][r["id"]] = median(q[key]["ms"] for q in r["trials"][1:])
    return groups


def interleaved(data, info):
    require(data["hashes"] == dict(old=info["previous_sha256"], new=info["sha256"]), "timing builds")
    controls = [r for r in cases("cost", False) if r["scope"] == "one" and r["gap"] > 0]
    ratios = defaultdict(list)
    require(len(data["rows"]) == 4*len(controls), "interleaved controls")
    for i, row in enumerate(data["rows"]):
        sweep, j = divmod(i, len(controls))
        case = controls[j if sweep < 2 else -j-1]
        require(all(row[k] == v for k, v in case.items()) and row["sweep"] == sweep
                and row["order"] == (["new", "old"] if sweep % 2 else ["old", "new"]), i)
        for key in row["order"]:
            require(len(row[key]) == 6, i)
            for trial in row[key]:
                check_calls(trial, row["gap"], key == "old")
        for fn in ("capture", "step"):
            a, b = [median(q[fn]["ms"] for q in row[k][1:]) for k in ("old", "new")]
            ratios[fn].append(b/a)
    for fn, group in ratios.items():
        print("Interleaved", fn, median(group), min(group), max(group),
              [median(group[i:i+len(controls)]) for i in range(0, len(group), len(controls))])


def timings(folder):
    for stem in ("cost", "repeat", "reverse", "idle", "idle-reverse"):
        old = cost(read(folder/(stem+"-before.json")), old=True)
        new = cost(read(folder/(stem+".json")))
        for key, values in old.items():
            ratios = [new[key][i]/v for i, v in values.items()]
            print(stem, key, len(values), median(values.values()), median(new[key].values()),
                  "paired", median(ratios), "max", max(ratios))
    for key, values in cost(read(folder/"cost-reserved.json"), reserved=True).items():
        print("Reserved", key, median(values.values()))


def trim(data):
    for row, g in zip(data, (.00001, 0., -.00001, -.0001, -.001, -.01, -.1, -.5), strict=True):
        require(row["gap"] == g, g)
        if g > 0:
            require(row["exact_error"] is None, g)
        else:
            require("uncertified" in row["exact_error"], g)
        q = row["best_effort"]
        require(not q["degraded"] and (q["unpaired"] > 0) == (g in (-.001, -.1)), g)
        require(q["inner_loops"] == ([2, 2] if g >= -.001 else [1, 1]), g)
        require(len(row["crossings"]) == (2 if g < 0 else 0), g)
        for item in row["crossings"]:
            a, b = np.array(item["root"]), np.array(item["chord"])
            for x in (5., 7.+g):
                require(abs(np.linalg.norm(a-[x, 5.])-1.) < 1e-12, g)
            require(abs(np.linalg.norm(b-[7.+g, 5.])-1.) < 1e-12
                    and abs(np.linalg.norm(b-[5., 5.])-1.+item["off_wall"]) < 1e-12
                    and abs(np.linalg.norm(a-b)-item["delta"]) < 1e-12, g)


def arcs(data):
    require(data["cases"] == list(values()) and data["params"] == list(PARAMS), "arc cases")
    groups = defaultdict(list)
    for r, (n, rule, case) in zip(data["rows"], product(COUNTS, RULES, values()), strict=True):
        require((n, rule, case["id"]) == (r["n"], r["rule"], r["id"]), case["id"])
        err = r["scaled"]
        require(len(err) == 6 and min(err) >= 0 and min(r["sag_mm"], r["min_radians"], r["loss_mm3"]) > 0, n)
        if rule == "fixed_deficit":
            x = case["x"]
            # Area deficit and both radius derivatives have closed forms.
            c = 1.03*n*(pi/n-np.sin(pi/n))
            require(abs(r["loss_mm3"]-x[2]*(x[4]**2+x[9]**2)*c) < 1e-9, n)
            grad = reference("all", x, case["shift"])["gradient"]
            expected = [2*x[2]*x[i]*c/max(1., abs(grad[i])) if i in (4, 9) else 0. for i in PARAMS]
            require(max(abs(np.array(expected)-err)) < 1e-8 and max(err) < .01, n)
        groups[n, rule].append(max(err))
    print("Arc pilot at n=48", [(k, sum(v < .01 for v in group), max(group))
                                for (n, k), group in groups.items() if n == 48])


def rates(data):
    require(data["n"] == 48 and data["mantissa"] >= 63, "arc motion precision")
    misses = 0
    for row, case in zip(data["rows"], values(), strict=True):
        require((row["id"], row["gap"]) == (case["id"], case["gap"]), case["id"])
        pairs = product(PARAMS, steps(abs(row["gap"])))
        for q, (i, h) in zip(row["probes"], pairs, strict=True):
            require(q["parameter"] == i and q["h"] == h and q["max_speed"] > 0, i)
            require(0 <= q["complex_step"] < 1e-6 and 0 <= q["extended"] < 1e-6, i)
            misses += int(q["central"] >= 1e-6)
    require(misses == 114, misses)
    print("Ordinary two-sided misses on isolated arc motion", misses)


def controls(folder, rerun=None, write=False):
    manifest = {} if write else read(folder/"controls.json")
    if write:
        require(rerun is not None, "supply fresh control rows")
    sources = {"single": "drilled-rounds", "double": "two-drilled-rounds", "side": "blend-contact"}
    info = read(folder/"static.json")
    builds = set()
    for key, suffix, mode in product(sources, ("", "-reserved"), ("static", "motion")):
        name = f"{key}{suffix}-{mode}.json"
        path = f"{sources[key]}/{mode}{suffix}.json"
        prev = read(folder.parent/path)
        rows = prev.pop("rows")
        current = read(rerun/name) if rerun else None
        times = []
        if key == "side" and mode == "static":
            for i, row in enumerate(rows):
                for call in ("capture", "step"):
                    row["calls"][call].pop("ms")
                    if current:
                        times.append(current["rows"][i]["calls"][call].pop("ms"))
        if current:
            require(rows == current.pop("rows"), name)
            builds.add((current.pop("revision"), current.pop("sha256")))
            require(current == {k: v for k, v in prev.items() if k not in ("revision", "sha256")}, name)
        digest = hashlib.sha256(json.dumps(rows, sort_keys=True, allow_nan=False).encode()).hexdigest()
        prev.update(revision=info["revision"], sha256=info["sha256"])
        entry = dict(header=prev, source=path, count=len(rows), rows_sha256=digest)
        if write:
            manifest[name] = dict(**entry, call_ms=times)
        q = manifest[name]
        ms = q.pop("call_ms")
        require(q == entry and len(ms) == (2*len(rows) if key == "side" and mode == "static" else 0)
                and all(v > 0 for v in ms), name)
        q["call_ms"] = ms
    require(len(manifest) == 12, "series count")
    if rerun:
        require(len(builds) == 1, "multiple builds")
        print("Control build", builds)
    if write:
        require(builds == {(info["revision"], info["sha256"])}, "candidate build")
        (folder/"controls.json").write_text(json.dumps(manifest, sort_keys=True, indent=2)+"\n")
    print("Identical controls excluding elapsed time", len(manifest))


def previous(folder, info):
    """Retain the first reserved outcome and distinguish ordering from geometry."""
    start = folder/"initial"

    def initial(name):
        data = read(start/(name+".json"))
        require(data["revision"] == info["candidate"] and data["sha256"] == info["candidate_sha256"], name)
        return data

    for name, audit in (("static", static), ("static-reserved", static), ("motion", motion)):
        audit(initial(name), reserved=name.endswith("-reserved"))
    before = initial("motion-reserved")
    failed = {}
    for r in records(before, "motion", True):
        changed = {(q["parameter"], q["h"], b["sign"]) for q in r.get("probes", [])
                   for b in q.get("ends", []) if not b["same_layout"]}
        if r["id"] in (1, 3):
            require(not r["ok"] and len(changed) == (8 if r["id"] == 1 else 6), r["id"])
            failed[r["id"], r["segments"]] = changed
        else:
            require(r["ok"] and not changed, r["id"])
    for old, probe in [(True, initial("order")), (False, read(folder/"order.json"))]:
        group = (r for r in cases("motion", True) if r["id"] in (1, 3))
        for row, case in zip(probe["rows"], group, strict=True):
            require(all(row[k] == v for k, v in case.items()) and row["edits"] == 48, case)
            changes = row["changes"]
            expected = failed[case["id"], case["segments"]] if old else set()
            require(len(changes) == len(expected) and
                    {(b["parameter"], b["h"], b["sign"]) for b in changes} == expected, case)
            require(all(b["same_oriented_faces"] and b["changed_rows"] == (70 if row["id"] == 1 else 140)
                        for b in changes), case)
    print("Initial permutations", sum(map(len, failed.values())), "final", 0)


def verify(folder, rerun=None, write=False):
    info = read(folder/"suites.json")
    for path in folder.glob("*.json"):
        if path.stem in ("suites", "controls", "arcs", "arc-motion", "trim", "interleaved"):
            continue
        data = read(path)
        old = path.stem.endswith("-before")
        saved = path.stem in ("repeat-before", "reverse-before", "idle-before", "idle-reverse-before")
        require(data["revision"] == info["previous" if old and not saved else "revision"]
                and data["sha256"] == info["previous_sha256" if old else "sha256"], path.name)
    previous(folder, info)
    for suffix in ("-before", "", "-reserved", "-confirm"):
        reserve = "confirm" if suffix == "-confirm" else suffix == "-reserved"
        for name, audit in (("static", static), ("motion", motion)):
            audit(read(folder/(name+suffix+".json")), suffix == "-before", reserve)
        if suffix != "-before":
            placement(read(folder/("placement"+suffix+".json")), reserve)
            junctions(read(folder/("junctions"+suffix+".json")), reserve)
    trim(read(folder/"trim.json"))
    arcs(read(folder/"arcs.json"))
    rates(read(folder/"arc-motion.json"))
    timings(folder)
    interleaved(read(folder/"interleaved.json"), info)
    controls(folder, rerun, write)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--rerun-controls", type=Path)
    parser.add_argument("--write-manifest", action="store_true")
    args = parser.parse_args()
    verify(args.folder, args.rerun_controls, args.write_manifest)
