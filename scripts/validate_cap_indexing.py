"""Audit deterministic end caps and replay the predeclared obround reserve."""
import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import random

import numpy as np

import probe_slot_pose
from validate_arc_seeding import collect
from validate_tangent_openings import (
    PRIOR, clearance, correspondence, geometry, motion, native, pairs, read,
    rectangles, require, rows, slots, specs, tilted, timing,
)


def reserve():
    rng = random.Random(973417)
    for s in slots.cases():
        yield dict(s, q=[rng.uniform(.9, 2.1), rng.uniform(4., 7.)],
                   angle=rng.uniform(-55., 55.), shift=rng.uniform(-1., 1.))


def evaluate(folder):
    folder.mkdir(parents=True, exist_ok=False)
    data = dict(**slots.header(), rows=[])
    for s in reserve():
        row = dict(spec=s, ok=False)
        data["rows"].append(row)
        try:
            probe_slot_pose.run(row)
        except Exception as exc:
            row.update(error=repr(exc), ok=False)
        (folder/"pose.json").write_text(json.dumps(data, allow_nan=False)+"\n")
    collect(folder, reserve)


def shapes(folder, programs):
    geometry(folder, programs)
    pairs(folder, "pose", programs)
    for key in ("edits", "pose"):
        for r in rows(folder, key):
            native(r["seeds" if key == "edits" else "seeding"])
            require(max(map(abs, r["rates"][2:])) < 1e-7, r["spec"])
    if folder.name != "before":
        for r in rows(folder, "pose"):
            require(r["ok"] and all(q["ok"] for q in r["probes"]), r["spec"])


def inventory(root):
    for name, expected in [("pose", 85), ("smotion", 52), ("rectangle", 204)]:
        total = old = 0
        for a, b in zip(rows(root/"before", name), rows(root/"after", name), strict=True):
            require(a["spec"] == b["spec"], name)
            for p, q in zip(a["probes"], b["probes"], strict=True):
                require((p["name"], p["step"]) == (q["name"], q["step"]), name)
                require(q["ok"] and len(q["errors"]) == 7 and max(q["errors"].values()) < 1e-6, name)
                total += 1
                old += p["ok"]
        require(old == expected, name)
        print(name, old, "to", total)
    for stage in ("before", "after"):
        folder = root/stage
        shapes(folder, slots.cases)
        pairs(folder, "smotion")
        for r in rows(folder, "smotion"):
            native(r["seeding"])
        for key in ("sweep", "near", "micro", "local"):
            require(motion(folder, key) == (0, 0), key)
        for key in ("slot", "edited"):
            inputs = slots.cases() if key == "slot" else specs("edited")
            for s, r in zip(inputs, rows(folder, key), strict=True):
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
        clearance(folder)
    after = root/"after"
    correspondence(after, stable_caps=True)
    rectangles(after)
    tilted(after)
    for name in ("depth", "chord_end", "geometry_deep", "bands", "limits"):
        require(rows(after, name) == rows(PRIOR, name), name)
    polygon = rows(after, "polygon")
    require([r["id"] for r in polygon] == list(range(24)) and all(r["ok"] for r in polygon), "polygon")
    print("24 polygons and prior cut and transition data passed")


def quality(root):
    minima = defaultdict(list)
    changes = Counter()
    ratios = defaultdict(list)
    signed = Counter()
    for a, b in zip(*(rows(root/k, "quality") for k in ("before", "after")), strict=True):
        kind = a["kind"]
        for field in ("kind", "spec", "segments"):
            require(a[field] == b[field], field)
        for e, f in zip(a["edits"], b["edits"], strict=True):
            require(e["points"] == f["points"], kind)
            signed[kind] += 1
            for stage, record, nominal in (("before", e, a), ("after", f, b)):
                ix = record["torch.float64_indices"]
                require(ix == record["torch.float32_indices"], kind)
                require(record["layout"] == (ix == nominal["edits"][0]["torch.float64_indices"]), kind)
                changes[kind, stage] += not record["layout"]
                for dtype in ("torch.float32", "torch.float64"):
                    require(min(record[dtype]) > 0, kind)
                    minima[kind, stage, dtype].append(record[dtype])
            for dtype in ("torch.float32", "torch.float64"):
                ratios[dtype].append(np.array(f[dtype])/e[dtype])
            if not f["layout"]:
                s = b["spec"]
                boundary = math.degrees(math.asin(1e-4))
                require(kind == "extra" and s["cut"] and abs(abs(s["angle"])-boundary) < 1e-5, s)
    require(signed == dict(slot=336, rect=504, extra=576), signed)
    for kind, count in zip(("slot", "rect", "extra"), (132, 68, 187), strict=True):
        require(changes[kind, "before"] == count, kind)
        require(changes[kind, "after"] == (36 if kind == "extra" else 0), kind)
    print("Layout changes", changes)
    for key, values in sorted(minima.items()):
        print(key, "minimum count, area, shape", np.min(values, axis=0))
    for dtype, values in ratios.items():
        print(dtype, "minimum ratios", np.min(values, axis=0))
    for stage in ("before", "after"):
        traces = defaultdict(set)
        spread = []
        for r in rows(root/stage, "trace"):
            caps = []
            for c in r["caps"]:
                if r["case"] < 8:
                    scores, indices = zip(*c["best"])
                    require(c["chosen"] in indices, c)
                    spread.append(max(scores)/min(scores)-1)
                    caps.append(c["chosen"])
                else:
                    require(all(e["chosen"] in [j for _, j in e["nearest"]] for e in c), c)
                    caps.append(tuple(e["chosen"] for e in c))
            traces[r["case"]].add(tuple(caps))
        require(set(traces) == {0, 4, 8, 12} and max(spread) < 1e-10, stage)
        require(all((len(v) == 1) == (stage == "after") for v in traces.values()), stage)
        print(stage, "support counts", {k: len(v) for k, v in traces.items()}, "spread", max(spread))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--development", action="store_true")
    group.add_argument("--collect-reserve", action="store_true")
    args = parser.parse_args()
    inventory(args.root)
    quality(args.root)
    if not args.development:
        for study in ("paired", "repeat"):
            print(study)
            timing(args.root, study)
        if args.collect_reserve:
            evaluate(args.root/"reserve")
        shapes(args.root/"reserve", reserve)
