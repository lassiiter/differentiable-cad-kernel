"""Audit paired drill histories, all directional checks and the boundary sweep."""

import argparse
from collections import Counter, defaultdict
import gzip
from itertools import product
import json
from pathlib import Path

from check_bore_study import require
from check_oblique_motion import distribution
from check_separated_drills import check as static
from probe_drill_bands import cases
from probe_separated_drills import analytical, valid
from validate_separated_motion import CONFIRM, MIX, NAMES, SEED, inputs, target, tool


def read(folder, name):
    path = folder/(name+".json")
    return json.loads(path.read_bytes() if path.exists() else gzip.decompress(path.with_suffix(".json.gz").read_bytes()))


def step(rec, x, key, native=True):
    goal = target(x)
    require(rec["ok"] and rec["valid"] and abs(rec["volume"]/goal["volume"]-1) < 1e-8, key)
    require(rec["edges"] == len(rec["trims"]) and set(rec["kinds"]) == {"PLANE", "CYLINDER"}, key)
    require(all(t["support"] for t in rec["trims"]) and
            max(e for t in rec["trims"] for _, e in t["support"]) == rec["max_mm"] < 1e-6, key)
    blind = [tool(x, i)[5] < x[0] for i in range(2)]
    require(rec["kinds"]["PLANE"] == 2+sum(blind), key)
    if not native:
        return
    require(rec["shared"] and len(rec["planes"]) == 2+sum(blind), key)
    require(all(p["circles"] and max(p["area"], p["normal"], p["center"]) < 1e-7 for p in rec["planes"]), key)
    require(rec["radii"] == sorted(round(r, 8) for r in [x[0], x[4], x[12]]), key)
    for q, single in zip(rec["openings"], blind, strict=True):
        require(q["ok"] and q["max_mm"] < 1e-6 and set(q["turns"]) == ({"-1"} if single else {"-1", "1"})
                and all(abs(v-1.) < 1e-8 for v in q["turns"].values()), key)


def motion(data, seed):
    require(data["seed"] == seed, seed)
    stats, counts = defaultdict(list), Counter()
    sequence = product(enumerate(inputs(seed == SEED, seed == CONFIRM)), (24, 48))
    for ((j, (x, order)), n), r in zip(sequence, data["rows"], strict=True):
        key = seed, j, n
        require((j, n, x, order) == (r["id"], r["segments"], r["x"], r["order"]), key)
        goal = target(x)
        require(r["target"] == goal and r["ok"] and valid(r["mesh"]) and analytical(r["seeding"]), key)
        dv = abs(r["mesh"]["signed_mm3"]/goal["volume"]-1)
        require(dv < .01 and set(r["rates"]) == set(NAMES), key)
        stats["mesh volume"].append(dv)
        counts["captures"] += 1
        for k, expected in goal["rates"].items():
            error = abs(r["rates"][k]/expected-1.) if expected else abs(r["rates"][k])
            require(error < (.01 if expected else 1e-4), (key, k, error))
            stats[k[:-1] if k[-1].isdigit() and expected else k if expected else k[:-1]+" abs"].append(error)
        blind = [tool(x, i)[5] < x[0] for i in range(2)]
        clear = {"entry0", "entry1"} | {f"end{i}" for i in range(2) if not blind[i]}
        require(set(r["clear"]) == clear and max(r["clear"].values()) < 1e-10, key)
        if n == 24:
            step(r["occt"], x, key, False)
            step(r["direct"], x, key)
            counts["external"] += 1
        xs = (x, [u+1e-4*d for u, d in zip(x, MIX, strict=True)])
        for rec, state in zip(r["steps"], xs, strict=True):
            step(rec, state, key)
        for rec in r["steps"]+([r["direct"]] if n == 24 else []):
            stats["STEP support"].append(rec["max_mm"])
            stats["STEP volume"].append(rec["volume_rel"])
            counts["imports"] += 1
        for (name, h), q in zip(product((*NAMES, "mixed"), (5e-6, 1e-6)), r["probes"], strict=True):
            loc = key, name, h
            require(q["ok"] and (q["name"], q["h"]) == (name, h), loc)
            ref = q["reference"]
            require(ref["divider"] is not None and ref["divider"] < 1e-6 and ref["error"] < 1e-6, loc)
            for item, single in zip(ref["features"], blind, strict=True):
                require(item["seams"] == (1 if single else 2) and item["error"] < 1e-6, loc)
                if single:
                    require(item["positive"] == 0 and item["disk"] > 0 and item["disk_error"] < 1e-6, loc)
                else:
                    require(item["trim"] == 2*item["positive"] > 0, loc)
            counts["directions"] += 1
            stats["analytical"].append(ref["error"])
            require(len(q["errors"]) == 7 and max(q["errors"].values()) < 1e-6, loc)
            for k, v in q["errors"].items():
                stats[k].append(v)
            for sign, e in zip((1, -1), q["ends"], strict=True):
                require(e["side"] == sign and e["ok"] and e["mesh"] and e["replay"] and e["signature"]
                        and e["layout"] and max(e["position"], e["normal"]) < 1e-7, loc)
                counts["edits"] += 1
    print(seed, dict(counts))
    for k, values in sorted(stats.items()):
        distribution(k, values)


def sweep(data, current):
    tally = Counter()
    seq = product(cases(), ([0, 1], [1, 0]))
    for ((kind, value, x, disjoint), order), row in zip(seq, data["rows"], strict=True):
        loc = kind, value, order
        require((x, kind, value, order, disjoint) ==
                tuple(row[k] for k in ("x", "kind", "value", "order", "separated")), loc)
        outcome = row["outcome"]
        tally[kind, outcome] += 1
        if outcome == "pass":
            require(disjoint and row["step"]["ok"] and row["shared"] and valid(row["mesh"]), loc)
            require(row["step"]["max_mm"] < 1e-6 and row["step"]["volume_rel"] < 1e-8, loc)
            require(analytical(row["seeding"]) and abs(row["mesh"]["signed_mm3"]/row["target"]-1.) < .01, loc)
        elif outcome == "capture refused":
            require("reason" in row and "mesh" not in row, loc)
        else:
            require(not current and outcome == "failed checks", loc)
        if current:
            supported = (kind == "angle" or kind == "clearance" and value > .00002
                         or kind == "cap" and value > 0 or kind == "station" and value > 9.00001)
            if supported:
                require(outcome == "pass" and row["mid"] > 48, loc)
            if not disjoint:
                require(outcome == "capture refused", loc)
    print("boundary", current, dict(tally))


def orientation(folder):
    checks = read(folder, "supports")
    expected = {}
    for name in ("motion", "draws", "confirmation"):
        data = read(folder, name)
        require(data["extension"] == checks["extension"] and data["revision"] == checks["revision"], name)
        for row in data["rows"]:
            for i, step_data in enumerate(row["steps"]):
                key = name, row["id"], i
                require(expected.setdefault(key, step_data["sha256"]) == step_data["sha256"], key)
                if i == 0 and "direct" in row:
                    require(row["direct"]["sha256"] == expected[key], key)
    error = defaultdict(list)
    for row in checks["rows"]:
        key = row["name"], row["id"], row["edit"]
        require(row["sha256"] == expected.pop(key), key)
        require({s["i"] for s in row["supports"]} == {0, 1, 2}, key)
        for item in row["supports"]:
            for k in ("radius", "origin", "axis", "normal"):
                require(item[k] < 1e-7, (key, k))
                error[k].append(item[k])
    require(not expected, "missing supports")
    for k, values in error.items():
        distribution(k, values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    root = parser.parse_args().folder
    old, new = read(root, "old-pairs"), read(root, "final")
    require(old["extension"] != new["extension"], "different binaries")
    static(old)
    static(new, paired_fix=True)
    before = read(root, "prior-sweep")
    require(before["extension"] == old["extension"], "prior sweep")
    sweep(before, False)
    for name, seed in (("motion", None), ("draws", SEED), ("confirmation", CONFIRM), ("limits", None)):
        data = read(root, name)
        require(all(data[k] == new[k] for k in ("extension", "revision")), name)
        if name == "limits":
            sweep(data, True)
        else:
            motion(data, seed)
    orientation(root)
