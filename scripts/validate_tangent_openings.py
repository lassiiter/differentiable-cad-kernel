"""Check the slot, rounded rectangle, clearance and paired timing records."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import math
from pathlib import Path

import numpy as np

from probe_tangent_openings import cases, NAMES
from validate_arc_phase import tilted
from validate_arc_seeding import geometry, motion, pairs, read, require, slots
from validate_slot_incidence import specs

PRIOR = Path(__file__).resolve().parents[1]/"docs/results/depth-slopes/after"


def rows(folder, name):
    return read(folder, name)["rows"]


def summary(label, values):
    print(label, len(values), "median p95 max", *np.quantile(values, [.5, .95, 1.]))


def native(record):
    require(record["analytical_steps"] > 0 and record["local_probe_steps"] == 0
            and record["full_fallback_params"] == 0, record)


def transitions(root):
    for key in ("smotion", "pose", "rectangle"):
        old, new = [rows(root/k, key) for k in ("before", "after")]
        counts = Counter()
        for i, (x, y) in enumerate(zip(old, new, strict=True)):
            require(x["spec"] == y["spec"], i)
            for p, q in zip(x["probes"], y["probes"], strict=True):
                require((p["name"], p["step"]) == (q["name"], q["step"]), i)
                require(not p["ok"] or q["ok"], (i, q["name"]))
                for name, z in (("before", p), ("after", q)):
                    counts[name] += z["ok"]
                    counts[name, "measured failures"] += max(z["errors"].values()) >= 1e-6
                    counts[name, "layout changes"] += not all(e["layout"] for e in z["ends"])
        print(key, counts)
        expected = {"smotion": (52, 52, 0), "pose": (85, 85, 12), "rectangle": (188, 204, 48)}
        require((counts["before"], counts["after"], counts["before", "measured failures"])
                == expected[key] and not counts["after", "measured failures"], key)


def correspondence(folder, *, stable_caps=False):
    after = folder.name == "after"
    for key in ("index", "detached"):
        changes = Counter()
        misses = Counter()
        errors = []
        for i, (s, r, pose) in enumerate(zip(slots.cases(), rows(folder, key), rows(folder, "pose"), strict=True)):
            require(r["spec"] == pose["spec"] == dict(s, shift=0.) and r["rim"] > 8, i)
            grid = product((*NAMES, "mixed"), (1e-5, -1e-5, 5e-6, -5e-6))
            for (name, step), e in zip(grid, r["edits"], strict=True):
                require((name, step) == (e["name"], e["step"]) and e["signature"], i)
                require(e["distance"] < 1e-7 and e["layout"] == (e["rows"] == 0), i)
                require(e["removed"] == e["caps"] and e["layout"] == (e["removed"] == 0), i)
                changes[s["cut"]] += not e["layout"]
                if name == "angle":
                    errors.append(e["worst"])
                    require(len(e["outliers"]) == e["misses"], i)
                    if e["misses"]:
                        misses[i] += 1
                        for z in e["outliers"]:
                            require(math.dist(z["native"], z["side"]) > 1e-6, i)
            if after:
                require(r["rigid"] < 1e-7, i)
        require(changes == ({False: 0, True: 0} if stable_caps else {False: 100, True: 32}), changes)
        print(folder.name, key, "signed cap switches", changes, "angle misses by program", misses)
        summary("one-sided norm error", errors)
        if after:
            require(not misses and max(errors) < 1e-7, key)
        elif key == "index":
            require(misses == {9: 2, 12: 2, 13: 2}, key)
        else:
            require(sum(misses.values()) == (34 if folder.name == "before" else 32), key)
    angular = rows(folder, "angular")
    require(len(angular) == 16, folder)
    affected = {r["index"]: r["velocity"] for r in angular if r["velocity"]}
    require(affected == ({} if after else {9: 4, 12: 2, 13: 8}), affected)
    require(all(r["off"] == 0 for r in angular), folder)
    if after:
        require(all(r["material"] == r["replay"] == 0 for r in angular), folder)


def rectangles(folder):
    stats = defaultdict(list)
    for s, r in zip(cases(), rows(folder, "rectangle"), strict=True):
        require(s == r["spec"] and slots.valid(r["mesh"]), s)
        native(r["seeding"])
        radius, length, _, shift = s["q"]
        area = (length+2*radius)*(2+2*radius)-(4-math.pi)*radius**2
        volume = 3000-10*area
        center = [10.-10*area*shift/volume, 7.5, 5.]
        rates = [-20*(length+2+math.pi*radius), -20*(1+radius)]
        stats["volume"].append(abs(r["volume"]/volume-1))
        stats["shape"].extend(abs(np.array(r["rates"][:2])/rates-1))
        stats["angle"].append(abs(r["rates"][2]))
        require(abs(r["rates"][3]) < 1e-7, s)
        for path in ("direct", "retained"):
            step = r[path]
            require(step["valid"] and step["solids"] == 1 and step["kinds"] == dict(PLANE=10, CYLINDER=4), s)
            require(abs(step["volume"]/volume-1) < 1e-6 and math.dist(center, step["centroid"]) < 1e-5, s)
            require(len(step["walls"]) == 4, s)
            for wall in step["walls"]:
                require(abs(wall["radius"]-radius) < 1e-7 and abs(wall["height"]-10) < 1e-7, s)
                stats["wall angle"].append(abs(wall["angle"]-math.pi/2))
                stats["wall area"].append(abs(wall["area"]-radius*math.pi*5))
        for spec, p in zip(product((*NAMES, "mixed"), (1e-5, 5e-6)), r["probes"], strict=True):
            require(spec == (p["name"], p["step"]), spec)
            for sign, e in zip((1, -1), p["ends"], strict=True):
                require(e["sign"] == sign and e["fresh"] and e["replay"] and e["signature"], s)
                mismatch = max(e["position"], e["normal"]) >= 1e-7
                if mismatch:
                    require(folder.name == "before" and not e["layout"], s)
                stats["replay misses"].append(int(mismatch))
            stable = all(e["layout"] for e in p["ends"])
            require(len(p["errors"]) == (7 if stable else 4), s)
            error = max(p["errors"].values())
            stats["derivative"].append(error)
            require(p["ok"] == (stable and error < 1e-6), s)
    for key, values in stats.items():
        summary((folder.name, key), values)
    require(sum(e >= 1e-7 for e in stats["wall angle"]) == (0 if folder.name == "after" else 16), folder)
    if folder.name == "after":
        require(max(stats["wall area"]) < 1e-6, folder)
    require(sum(stats["replay misses"]) == (0 if folder.name == "after" else 26), folder)
    require(max(stats["volume"]+stats["shape"]) < .01, folder)
    require(sum(e >= 1e-7 for e in stats["angle"]) == (0 if folder.name == "after" else 12), folder)


def clearance(folder):
    inputs = product((5e-7, 8e-7, 1.2e-6, 1.5e-6), (False, True), (1., 2.))
    changes = refused = 0
    for case, r, first in zip(inputs, rows(folder, "clearance"), rows(folder, "limits_tangent"), strict=True):
        gap, split, radius = case
        require((r["gap"], r["split"], r["radius"]) == case, case)
        require(slots.valid(r["mesh"]) and r["replay"] < 1e-7, case)
        if gap < 1e-6:
            require("implicit vertex system inconsistent" in r["gradient_error"] == first["error"], case)
        else:
            require(max(abs(np.array(r["rates"][:2])/r["expected"]-1)) < .01, case)
            require(first["rates"] == r["rates"], case)
        for key in ("direct", "retained"):
            step = r[key]
            require(step["valid"] and step["solids"] == 1 and step["error"] < 1e-6, case)
        for j, e in enumerate(r["edits"]):
            require(e["valid"] and e["delta"] == (.05*gap, -.05*gap, 2*(gap-1e-6))[j], case)
            if j == 2:
                require(not e["layout"] and not e["signature"] and "TopologyChangedError" in e["refused"], case)
                refused += 1
            else:
                require(e["signature"] and e["replay"] and (not e["layout"] or e["error"] < 1e-7), case)
                changes += not e["layout"]
    require((refused, changes) == (16, 11), folder)
    print(folder.name, "narrow clearance gradient refusals 8/16, rejected switches", refused,
          "other changes", changes)


def controls(root):
    transitions(root)
    for name in ("before", "after"):
        folder = root/name
        for g in ("sweep", "local", "near", "micro"):
            require(motion(folder, g) == (0, 4 if name == "before" and g == "micro" else 0), g)
        for g in ("pose", "smotion"):
            pairs(folder, g)
            for x in rows(folder, g):
                native(x["seeding"])
        for g in ("slot", "edited"):
            inputs = slots.cases() if g == "slot" else specs("edited")
            for s, r in zip(inputs, rows(folder, g), strict=True):
                require(r["spec"] == s and slots.valid(r["mesh"]) and r["oriented"], s)
                native(r["seeds"])
                volume, rates = slots.target(s, s["q"])
                require(abs(r["mesh"]["signed_mm3"]/volume-1) < .01, s)
                require(max(abs(np.array(r["rates"])/rates-1)) < .01, s)
                for path in ("direct", "retained"):
                    z = r[path]
                    require(z["valid"] and z["solids"] == 1 and abs(z["volume"]/volume-1) < 1e-8, s)
                    require(math.dist(z["centroid"], r["reference"]["centroid"]) < 1e-7, s)
                    require(z["kinds"] == dict(PLANE=8 if s["cut"] else 4, CYLINDER=4 if s["split"] else 2), s)
        geometry(folder)
        angle = []
        for x in rows(folder, "edits"):
            native(x["seeding"] if "seeding" in x else x["seeds"])
            angle.append(abs(x["rates"][2]))
        summary("angle", angle)
        require(sum(e >= 1e-7 for e in angle) == (13 if name == "before" else 0), folder)
        correspondence(folder)
        rectangles(folder)
        clearance(folder)
    for g in ("depth", "chord_end", "geometry_deep", "bands", "limits"):
        require(rows(root/"after", g) == rows(PRIOR, g), g)
    print("Depth regressions match the 900 cuts and 96 transition records")
    tilted(root/"after")
    require(rows(root/"after", "tilt") == rows(root/"before", "tilt"), "tilt")
    first = root/"first"
    require(rows(first, "index") == rows(root/"after", "index"), "first native results")
    bad = sum(e["misses"] > 0 for r in rows(first, "detached") for e in r["edits"] if e["name"] == "angle")
    require(bad == 32, "first detached results")


def timing(root, study):
    source = [rows(root/k, "pose") for k in ("before", "after")]
    times = [rows(root/k, study) for k in ("before", "after")]
    remaining = set(product(range(16), range(17)))
    samples = defaultdict(list)
    for x, y in zip(*times, strict=True):
        i, j = x["case"], x["iteration"]
        remaining.remove((i, j))
        require((i, j) == (y["case"], y["iteration"]) and x["order"]+y["order"] == 1, i)
        for rec, ref in zip((x, y), source):
            require(rec["error"] < 1e-7 and rec["rates"] == ref[i]["rates"], i)
        if j:
            for key in ("capture", "backward", "replay"):
                samples["cut" if i >= 8 else "tool", key].append([x[key], y[key]])
    require(not remaining, "timing")
    print("Peak RSS KiB", [max(r["rss"] for r in group) for group in times])
    for key, values in sorted(samples.items()):
        a = np.array(values)
        print(key, len(values), "median", np.median(a, axis=0), "p95", np.quantile(a, .95, axis=0),
              "median ratio", np.median(a[:, 1]/a[:, 0]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    root = parser.parse_args().root
    controls(root)
    for study in ("paired", "repeat"):
        print(study)
        timing(root, study)
