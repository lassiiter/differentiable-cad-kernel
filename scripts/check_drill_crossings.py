"""Recompute the v1.76 gates from raw crossing results and protected histories."""

import argparse
from collections import defaultdict
from itertools import product
import math
from pathlib import Path

from check_bore_study import require
from check_oblique_motion import distribution
from check_separated_motion import read
from probe_crossing_motion import NAMES, slope
from probe_drill_crossings import angled_cases, cases, reference, seams
from probe_separated_drills import analytical, valid


def contact(spec):
    a, b = spec["radii"]
    return spec["distance"] in (a-b, a+b)


def static(row, spec, stats):
    d, (a, b) = spec["distance"], spec["radii"]
    key = d, spec["order"]
    require(all(row[k] == v for k, v in spec.items()), key)
    goal = reference(d, a, b, spec.get("angle", 90.))
    require(row["target"] == goal and goal["error"] < 1e-7, key)
    require(row["occt"]["ok"], key)
    for name in ("direct", "24", "48"):
        q = row[name]
        if contact(spec):
            require("uncertified" in q["refusal"] and "step" not in q, key)
            continue
        s = q["step"]
        err = abs(s["volume"]/goal["volume"]-1.)
        require(q["shared"] and s["ok"] and s["valid"] and err == s["volume_rel"] < 1e-8, key)
        require(s["kinds"]["PLANE"] == 2 and s["edges"] == len(s["trims"]), key)
        require(sum(len(t["support"]) == 1 for t in s["trims"]) == seams(spec), key)
        require(all(len(t["support"]) == 2 or (t["curve"] == "LINE" and len(t["support"]) == 1)
                    for t in s["trims"]), key)
        require(max(e for t in s["trims"] for _, e in t["support"]) == s["max_mm"] < 1e-6, key)
        stats["support"].append(s["max_mm"])
        stats["step volume"].append(err)
        if name != "direct":
            err = abs(q["mesh"]["signed_mm3"]/goal["volume"]-1.)
            require(q["native"] and analytical(q["seeding"]) and q["valid_mesh"] and
                    valid(q["mesh"]) and err == q["mesh_error"] < .01, key)
            stats["mesh volume"].append(err)


def motion(row, spec, n, stats, *, switches=()):
    d, (a, b), (u, w) = spec["distance"], spec["radii"], spec["spins"]
    key = d, spec["order"], n
    require(row["segments"] == n and all(row[k] == v for k, v in spec.items()), key)
    if contact(spec):
        require("uncertified" in row["error"] and not row["ok"], key)
        return
    angle = spec.get("angle", 90.)
    extra = [angle] if "angle" in spec else []
    require(row["x"] == [a, 8.-d/2, u, b, 8.+d/2, w]+extra, key)
    if extra:
        target = -math.radians(reference(d, a, b, angle)["overlap"])/math.tan(math.radians(angle))
        require(target == row["angle_target"], key)
        require(abs(row["rates"][6]-target) == row["angle_error"] < .001, key)
        stats["angle"].append(row["angle_error"])
    require(row["ok"] == (not switches) and row["shared"] == [seams(spec)] and valid(row["mesh"])
            and analytical(row["seeding"]), key)
    for j, target in enumerate([slope(a, b, d, angle), slope(b, a, d, angle)]):
        err = abs(row["rates"][3*j]/target-1.)
        require(row["target"][j] == target and err == row["slope_errors"][j] < .01, key)
        stats["slope"].append(err)
    names = NAMES+("angle",) if extra else NAMES
    seq = product((*names, "mixed"), (5e-6, 1e-6))
    for q, (name, h) in zip(row["probes"], seq, strict=True):
        changed = (name, h) in switches
        require((q["name"], q["h"], q["ok"]) == (name, h, not changed), key)
        ref = q["reference"]
        require((ref["mutual"] > 0) == (d < a+b) and ref["seams"] == 4, key)
        require(all(f["seams"] == 2 for f in ref["features"]), key)
        worst = max(ref["phase_error"], ref["support_error"], *(f["error"] for f in ref["features"]))
        require(worst == ref["error"] < 1e-6, key)
        stats["material"].append(worst)
        for e, sign in zip(q["ends"], (1, -1), strict=True):
            if changed and sign == -1:
                require(e == dict(side=-1, ok=False, mesh=True, layout=False,
                                  signature=True, replay=True), key)
                continue
            require(e["side"] == sign and all(e[k] for k in ("ok", "mesh", "layout", "signature", "replay")), key)
            delta = max(e["position"], e["normal"])
            require(delta < 1e-7, key)
            stats["replay"].append(delta)
        if changed:
            require("errors" not in q, key)
            continue
        require(len(q["errors"]) == 7 and max(q["errors"].values()) < 1e-6, key)
        for field, value in q["errors"].items():
            stats[field].append(value)


def cohort(folder, sample):
    stats = defaultdict(list)
    rows = read(folder, "draw" if sample else "static")["rows"]
    probes = [read(folder, ("sample" if sample else "motion")+str(n))["rows"] for n in (24, 48)]
    for spec, row, low, high in zip(cases(sample), rows, *probes, strict=True):
        static(row, spec, stats)
        for n, q in ((24, low), (48, high)):
            motion(q, spec, n, stats)
    print("sample" if sample else "original", len(rows), "contacts", sum(map(contact, rows)))
    for key, values in stats.items():
        distribution(key, values)


def boundary(folder):
    # Record conservative refusals explicitly. These regular overlaps
    # earn zero coverage, even where OCCT meets all the same gates.
    rows = read(folder, "angles")["rows"]
    for spec, row in zip(angled_cases(), rows, strict=True):
        require(all(row[k] == v for k, v in spec.items()), spec)
        goal = reference(spec["distance"], *spec["radii"], spec["angle"])
        require(row["target"] == goal and row["occt"]["ok"], spec)
        for key in ("direct", "24", "48"):
            q = row[key]
            if spec["distance"] < 2.25:
                require("uncertified" in q["refusal"] and "step" not in q, spec)
            else:
                require(q["step"]["ok"] and q["shared"], spec)
                if key != "direct":
                    require(q["valid_mesh"] and q["mesh_error"] < .01 and q["native"], spec)
    print("angle screen", len(rows), "orders", sum("refusal" in r["direct"] for r in rows), "refused")


def costs(data, old):
    print(data["extension"][:10], "peak RSS KiB", data["peak_rss_kib"])
    for rows, count in [(data["first"], 1), (data["rows"], 5)]:
        groups = defaultdict(list)
        for row, (i, spec) in zip(rows, product(range(count), cases()), strict=True):
            require(row.get("repeat", 0) == i and all(row[k] == v for k, v in spec.items()), spec)
            d = spec["distance"]
            label = "contact" if contact(spec) else "two" if d < .25 else "one" if d < 2.25 else "clear"
            if contact(spec) or (old and label == "one"):
                require("uncertified" in row["reason"], spec)
                groups[label+" refusal"].append(row["refusal_ms"])
            else:
                for name in ("forward", "build", "capture", "reverse", "step", "replay"):
                    groups[label+" "+name].append(row[name+"_ms"])
        for key, values in groups.items():
            distribution(key, values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--geometry-only", action="store_true")
    args = parser.parse_args()
    for draw in (False, True):
        cohort(args.folder, draw)
    if not args.geometry_only:
        boundary(args.folder)
        for name in ("paired", "limits", "orders24", "orders48"):
            current = read(args.folder, name)["rows"]
            previous = read(Path("docs/results/drill-frames"), name)["rows"]
            require(current == previous, name)
            print(name, len(current), "unchanged")
        for name in ("old-time", "time", "repeat"):
            costs(read(args.folder, name), name == "old-time")
