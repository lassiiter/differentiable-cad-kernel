"""Recheck inclined STEP trims, volume, indexed edits and both derivative directions."""

import argparse
import gzip
from itertools import product
import json
import math
from pathlib import Path
import statistics

from check_bore_study import require
from check_cross_diagonals import inspect
from probe_cross_drill_motion import analytical, valid
from probe_oblique_drill import cases
from validate_oblique_motion import configurations, CONFIRM, DIRECTION, PARAMS, SEED, target


def distribution(label, values):
    vals = sorted(values)
    print(label, len(vals), "median / p95 / max", statistics.median(vals),
          vals[math.ceil(.95*len(vals))-1], vals[-1])


def solid(step, label):
    require(step["ok"] and step["shared"] and step["valid"], label)
    require(set(step["kinds"]) == {"CYLINDER", "PLANE"} and step["max_mm"] < 1e-6
            and step["volume_rel"] < 1e-8 and len(step["trims"]) == step["edges"], label)
    for edge in step["trims"]:
        require(edge["support"] and all(err < 1e-6 for _, err in edge["support"]), label)


def diagnostics(load):
    first = load("first-motion")
    mid = load("mid-inclined")
    held = load("mid-held")
    require(len(first["rows"]) == len(mid["rows"]) == 60 and len(held["rows"]) == 32,
            "diagnostic counts")
    require(mid["extension"] == held["extension"] == load("tie-mid")["extension"], "intermediate build")
    changes = 0
    for a, b in zip(first["rows"], mid["rows"], strict=True):
        label = a["id"], a["segments"]
        require(all(a[k] == b[k] for k in ("id", "segments", "x", "sign")), label)
        centered = a["x"][2] == 0.
        require(a["ok"] != centered and b["ok"], label)
        for q, later in zip(a["probes"], b["probes"], strict=True):
            require(q["name"] == later["name"] and q["h"] == later["h"] and later["ok"], label)
            affected = centered and q["name"] in ("offset", "mixed")
            require(q["ok"] != affected, label)
            for e in q["ends"]:
                require(e["mesh"] and e["replay"] and e["signature"] and e["layout"] != affected, label)
                changes += int(affected)
    require(changes == 160 and all(r["ok"] for r in held["rows"]), "first diagnostic")
    failed, outer = load("failed-anchor"), load("outer-anchor")
    require(len(failed["rows"]) == 12, "edge trial")
    for a, b in zip(failed["rows"], outer["rows"], strict=True):
        require(a["x"] == b["x"] and a["sign"] == b["sign"], a["x"])
        require(a["mesh"]["closed"] == (a["x"][-1] == 0.) and valid(b["mesh"]), a["x"])
        require(len(b["edits"]) == 8 and all(e["layout"] and e["mesh"] and e["replay"]
                                           for e in b["edits"]), b["x"])
    print("first centered edits with layout change", changes)


def check(folder):
    def load(key):
        p = folder/f"{key}.json"
        return json.loads(p.read_bytes() if p.exists() else gzip.decompress(p.with_suffix(".json.gz").read_bytes()))

    inspect(folder)
    diagnostics(load)
    tilt = load("tilt")
    require(len(tilt["rows"]) == 13, "tilt sweep")
    for row in tilt["rows"]:
        require("direct_bytes" in row and "retained_bytes" in row and row["oriented"], row)
        require(max(row["stock_mm"], row["drill_mm"]) < 1e-8, row)
    static = load("oblique")
    solids = []
    for conf, row in zip(cases(), static["rows"], strict=True):
        require(conf.items() <= row.items() and row["occt"]["ok"], conf)
        direct = row["step"]
        for step in (direct, row["24"]["step"], row["48"]["step"]):
            solid(step, conf)
            require(step["sha256"] == direct["sha256"], conf)
            rings = step["rings"]
            require(rings["ok"] and set(rings["turns"]) == {"1", "-1"}
                    and all(abs(x-1.) < 1e-8 for x in rings["turns"].values())
                    and rings["max_mm"] < 1e-6, conf)
            solids.append(step)
    require(len(solids) == 90, "static imports")
    distribution("STEP supports", [r["max_mm"] for r in solids])
    distribution("STEP volume", [r["volume_rel"] for r in solids])
    distribution("ring support", [r["rings"]["max_mm"] for r in solids])

    from probe_oblique_diagonal import configurations as ties
    for key, perpendicular, expect in (("tie-old", True, True), ("tie-mid", False, False),
                                       ("tie", False, True)):
        result = load(key)
        if key == "tie":
            require(all(result[k] == tilt[k] for k in ("revision", "extension")), key)
        count = 0
        for (x, sign), row in zip(ties(perpendicular), result["rows"], strict=True):
            label = key, x, sign
            require(row["x"] == x and row["sign"] == sign and valid(row["mesh"]), label)
            edits = product((1, 2), (5e-6, -5e-6, 1e-6, -1e-6))
            for (i, h), e in zip(edits, row["edits"], strict=True):
                require(e["parameter"] == i and e["delta"] == h and e["mesh"] and e["replay"], label)
                require(e["signature"] and e["position"] < 1e-7 and e["layout"] == expect, label)
                require(e["changed_triangles"] == (0 if expect else 4), label)
                count += 1
        print(key, count, "stable" if expect else "changed")


    chords = load("chords")
    require(all(chords[k] == tilt[k] for k in ("revision", "extension")), "chord provenance")
    rings = []
    samples = iter(chords["rows"])
    for name, seed in (("inclined", None), ("held", SEED), ("confirm", CONFIRM)):
        reserved, confirm = seed == SEED, seed == CONFIRM
        data = load(name)
        require(data["seed"] == seed, name)
        require(all(data[k] == tilt[k] for k in ("revision", "extension")), name)
        inputs = product(enumerate(configurations(reserved, confirm=confirm)), (24, 48))
        steps, checks, rates, zero, trims = [], [], [], [], []
        for ((i, (x, sign)), n), row in zip(inputs, data["rows"], strict=True):
            label = (name, i, n)
            require((i, x, sign, n) == (row["id"], row["x"], row["sign"], row["segments"]), label)
            require("error" not in row and valid(row["mesh"]) and analytical(row["seeding"]), label)
            sample = next(samples)
            require(sample["confirm"] == confirm, label)
            require((sample["reserved"], sample["id"], sample["x"], sample["sign"], sample["segments"])
                    == (reserved, i, x, sign, n), label)
            for branch, ring in zip((-1, 1), sample["rings"], strict=True):
                require(ring["sign"] == branch and ring["shared"] and abs(ring["turns"]-1.) < 1e-8, label)
                require(0. < ring["min_step"] <= ring["max_step"] < math.pi, label)
                require(max(ring["stock"], ring["drill"]) < 1e-8, label)
                require(max(ring["stock_sag"], ring["drill_sag"]) <= .001, label)
                rings.append(ring)
            reference = target(x)
            require(row["target"] == reference and set(row["rates"]) == set(PARAMS), label)
            error = abs(row["mesh"]["signed_mm3"]/reference["volume"]-1.)
            require(error < .01, label)
            for key in ("radius", "tilt"):
                if reference[key] == 0.:
                    zero.append(abs(row["rates"][key]))
                else:
                    rates.append((key, abs(row["rates"][key]/reference[key]-1.)))
                    require(rates[-1][1] < .01, (label, rates[-1]))
            edit = [a+b*1e-4 for a, b in zip(x, DIRECTION, strict=True)]
            for step, u in zip(row["steps"], (x, edit), strict=True):
                solid(step, label)
                require(abs(step["volume"]/target(u)["volume"]-1.) < 1e-8, label)
                steps.append(step)
            sequence = product((*PARAMS, "mixed"), (5e-6, 1e-6))
            for (k, h), q in zip(sequence, row["probes"], strict=True):
                require((k, h) == (q["name"], q["h"]), label)
                oracle = q["reference"]
                require(oracle["seams"] == 2 and oracle["trim"] >= 128
                        and oracle["trim"] == 2*oracle["positive"] and oracle["error"] < 1e-6, label)
                require(oracle["positive"] == rings[-1]["count"] == rings[-2]["count"], label)
                trims.append(oracle["error"])
                for side, e in zip((1, -1), q["ends"], strict=True):
                    require(e["side"] == side and "error" not in e and e["signature"] and e["layout"]
                            and e["mesh"] and e["replay"] and max(e["position"], e["normal"]) < 1e-7,
                            (label, k, h, e))
                require(q["ok"] and len(q["errors"]) == 7 and max(q["errors"].values()) < 1e-6, label)
                checks.append(q["errors"])
            require(row["ok"], label)
        require(len(data["rows"]) == (32 if seed else 60), name)
        print(name, "meshes", len(data["rows"]), "STEP", len(steps), "probes", len(checks))
        distribution("trim velocity", trims)
        for k in checks[0]:
            distribution(k, [q[k] for q in checks])
        for k in ("radius", "tilt"):
            distribution(k+" slope", [e for label, e in rates if label == k])
        if zero:
            distribution("zero tilt absolute rate", zero)
    require(next(samples, None) is None and len(rings) == 248, "both rims")
    for key in ("stock", "drill", "stock_sag", "drill_sag", "midpoint"):
        distribution(key, [r[key] for r in rings])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    check(args.folder)
