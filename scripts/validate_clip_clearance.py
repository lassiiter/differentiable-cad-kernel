"""Verify near-contact mesh motion and checked exchange against the stored data."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from validate_arc_contact import corpus, moments, near, require, rows, slots, stats


PRIOR = Path(__file__).resolve().parents[1]/"docs/results/arc-contact"


def edits(root, name):
    return [e for r in rows(root, name) for e in r["edits"]]


def mesh(r, metrics):
    require(slots.valid(r["mesh"]) and r["mesh"]["min_area_mm2"] > 0., r)
    for j, (actual, target) in enumerate(zip(r["gradient"], r["exact"], strict=True)):
        err = abs(actual/target-1.) if target else abs(actual)
        require(err < (.01 if target else 1e-8), r)
        metrics["slope", j, bool(target)].append(err)


def exported(obj):
    if "failure" in obj:
        require("clipped sketch edge" in obj["failure"] and "1e-7 mm" in obj["failure"], obj)
        return False
    require(obj["valid"] and obj["solids"] == 1 and obj["error"] < 1e-6, obj)
    return True


def original(root):
    require(rows(PRIOR/"after", "micro") == rows(root/"before", "micro"), "baseline")
    old = edits(root/"before", "micro")
    new = edits(root/"verified", "micro")
    require(len(old) == len(new) == 280, "edits")
    opens = [r for r in old if not r["mesh"]["closed"]]
    require(len(opens) == 26 and sum("gradient" in r for r in opens) == 6, "open edges")
    require(sum(r["step"].get("error", 1.) < 1e-6 for r in old) == 192, "old volumes")
    metrics = defaultdict(list)
    counts = Counter()
    for a, b in zip(old, new, strict=True):
        require(all(a[k] == b[k] for k in ("j", "delta", "target", "exact", "section")), b)
        mesh(b, metrics)
        require(all(b[k].startswith("TopologyChangedError") for k in ("reuse", "reuse_normals", "reverse_reuse")), b)
        counts[b["section"], exported(b["step"])] += 1
    require(counts == {("whole", True): 80, ("chord", True): 128, ("chord", False): 12,
                       ("segment", True): 48, ("segment", False): 12}, counts)
    print("Fine edits and STEP", counts)
    for k, values in metrics.items():
        stats(k, values)


def expanded(root, name):
    data = rows(root/"verified", name)
    if name == "stations134":
        require(len(data) == 1120 and len({(r["index"], r["j"], r["delta"]) for r in data}) == 1120, name)
        expected = {("whole", True): 320, ("chord", True): 512, ("chord", False): 48,
                    ("segment", True): 192, ("segment", False): 48}
    elif name == "threshold134":
        require(len(data) == 120, name)
        expected = {(kind, ok): 36 if ok else 24 for kind in ("chord", "segment") for ok in (True, False)}
    else:
        source = rows(root/"verified", "stations134")
        require(len(data) == 96 and [r["source"] for r in data] ==
                [i for i, r in enumerate(source) if "failure" in r["direct"]], name)
        expected = {("chord", True): 48, ("segment", True): 48}
    counts = Counter()
    metrics = defaultdict(list)
    for i, r in enumerate(data):
        require(r["distinct"], i)
        if name == "stations134":
            require(r["index"] == i//20, i)
        elif name == "threshold134":
            require(r["index"] == i and abs(min(r["CIRCLE"]+r["LINE"])-r["intended"]) < 1e-12, i)
        else:
            require(all(x == 1000.*y for x, y in zip(r["theta"], source[r["source"]]["theta"], strict=True)), i)
        require(r["seeds"]["local_probe_steps"] == r["seeds"]["full_fallback_params"] == 0, i)
        mesh(r, metrics)
        for k in ("velocity", "vjp", "position", "replay"):
            x = max(r[k]) if k == "replay" else r[k]
            require(x < 1e-8, (i, k, x))
            metrics[k].append(x)
        obj = r["direct"]
        require(obj == r["retained"], i)
        ok = exported(obj)
        counts[r["section"], ok] += 1
        shortest = min(r["LINE"]+r["CIRCLE"])
        require(ok == (shortest > 1e-7), (i, shortest))
        metrics["length", ok].append(shortest)
        if not ok:
            continue
        require(r["same"], i)
        n = len(r["points"])
        require(obj["incidence"] == [3]*n, i)
        require(obj["edges"] == dict(CIRCLE=len(r["CIRCLE"]), LINE=len(r["LINE"])), i)
        require(obj["kinds"] == dict(PLANE=3+int(r["section"] != "whole"),
                                     CYLINDER=2+int(r["section"] == "segment")), i)
        for k, limit in (("distance", 1e-5), ("endpoint", 1e-8), ("LINE", 1e-8),
                         ("CIRCLE", 1e-8), ("error", 1e-6)):
            require(obj[k] < limit, (i, k))
            metrics[k].append(obj[k])
    print(name, "STEP", counts)
    require(counts == expected, counts)
    for k, values in metrics.items():
        stats(k, values)


def below(root):
    metrics = defaultdict(list)
    counts = Counter()
    for e in edits(root/"verified", "sub"):
        if "failure" in e:
            require("uncertified surface-surface" in e["failure"] and "mesh" not in e, e)
            require("gradient" not in e and "uncertified" in e["step"]["failure"], e)
            require(e["reuse"].startswith("CadBuildError"), e)
            counts["unresolved"] += 1
            continue
        mesh(e, metrics)
        require(e["reuse"].startswith("TopologyChangedError"), e)
        counts["accepted" if exported(e["step"]) else "short"] += 1
    require(counts == dict(unresolved=464, accepted=72, short=24), counts)
    print("Resolution probes", counts)


def crossings(root):
    a = rows(root/"before", "cross134")
    b = rows(root/"verified", "cross134")
    require(len(a) == len(b) == 156 and sum(r["step"]["error"] >= 1e-6 for r in a) == 12, "cross")
    metrics = defaultdict(list)
    for x, y in zip(a, b, strict=True):
        require(x["spec"] == y["spec"] and y["reuse"].startswith("TopologyChangedError"), y)
        require(exported(y["step"]), y)
        k, c = y["spec"]["k"], y["spec"]["c"]
        mesh(dict(y, exact=[34.*k*k*(np.arccos(c)-c*np.sqrt(1.-c*c)), 0.]), metrics)
        metrics["volume"].append(y["step"]["error"])
    for key, values in metrics.items():
        stats(("large", key), values)


def motion(root):
    old, small, adaptive = (rows(root/"verified", k) for k in ("motion134", "bounded134", "adaptive134"))
    require(len(old) == len(small) == len(adaptive) == 560, "velocity checks")
    for a, b, c in zip(old, small, adaptive, strict=True):
        require(a["index"] == b["index"] == c["index"] and a["j"] == b["j"] == c["j"], a)
        for z in (a, b):
            if "failure" in z:
                require("split arc sampling changed" in z["failure"], z)
        require(len(c["refused"]) == int("failure" in b), c)
        if c["refused"]:
            require(c["refused"][0]["reason"] == b["failure"] and c["step"] == .1*b["step"], c)
        else:
            require(dict(b, refused=[]) == c, c)
        require(c["layout"] == [True, True] and c["deltas"][0] < 0. < c["deltas"][1], c)
        require(max(c["fresh"], c["frozen"]) < 1e-4, c)
    for label, group, count, misses in (("first", old, 504, 8), ("bounded", small, 512, 0),
                                       ("adaptive", adaptive, 560, 0)):
        for key in ("fresh", "frozen"):
            arr = [r[key] for r in group if key in r]
            require(len(arr) == count and sum(x >= 1e-4 for x in arr) == misses, label)
            stats((label, key), arr)


def integrals(root):
    base = root/"verified"
    records = rows(base, "integrals134")
    require(len(records) == 1288, "unsupported continuous references")
    refs = {k: rows(base, k) for k in ("contact", "stations134")}
    for item in records:
        group = item["group"]
        ref = refs[group][item["index"]]
        require(ref["spec"] == item["spec"] and item["target"] == ref["target"], item)
        require(item["rate"] == ref.get("exact", ref.get("rate")) and ref["center"] == item["center"], item)
        require("plate_moments requires" in item["failure"] and "jacobian" not in item, item)
    print("Continuous moments unsupported", len(records))


def trials(root):
    trial = edits(root/"after", "micro")
    require(len(trial) == 280 and sum(not r["mesh"]["closed"] for r in trial) == 4, "trial mesh")
    lost = [r for r in trial if r["step"]["solids"] == 0]
    require(len(lost) == 24, "trial shells")
    variants = rows(root/"after", "precision134")
    require(len(variants) == 24, "precision")
    for r in variants:
        require(len(r["variants"]) == 3 and all(obj["solids"] == 0 for obj in r["variants"]), r)
    flat = rows(root/"fine", "stations134")
    require(len(flat) == 1120 and sum(r["section"] == "segment" and
            r["direct"].get("edges", {}).get("CIRCLE") == 4 for r in flat) == 176, "flattened")
    larger = rows(root/"final", "cross134")
    require(len(larger) == 156 and sum("failure" in r for r in larger) == 24, "large edits")
    print("Intermediate failures reproduced")


def controls(root):
    files = ("imports", "offsets", "double", "audit", "near", "randomized", "frames",
             "motion", "raw", "rails", "randomized_rails", "study", "refined", "stations", "segments",
             "chord", "uncoupled", "sections", "motion132", "intervals132", "boundary132",
             "contact", "limits", "station133")
    for name in files:
        require(rows(root/"verified", name) == rows(PRIOR/"after", name), name)
    old = edits(PRIOR/"after", "sides")
    new = edits(root/"verified", "sides")
    require(len(new) == len(old) == 336, "earlier one-sided edits")
    changes = 0
    for a, b in zip(old, new, strict=True):
        if a != b:
            changes += 1
            require(b["section"] == "segment" and dict(a, step=b["step"], step_rate=b["step_rate"]) == b, b)
        require(exported(b["step"]) and a["step"]["kinds"] == b["step"]["kinds"], b)
        require(abs(b["step_rate"]-b["rate"]) < 1e-4, b)
    require(changes == 72, "earlier segment integrals")
    for group, probes in (("before", old), ("after", new)):
        stats(("earlier", group), [abs(z["step_rate"]-z["rate"]) for z in probes])
    folder = root/"verified-controls"
    ref = PRIOR/"controls/after"
    stock = {q.name.split(".")[0] for q in ref.glob("*.json.gz")}
    require(len(stock) == 56, "control count")
    for name in sorted(stock):
        require(rows(folder/"after", name) == rows(ref, name), name)
    near(folder/"after")
    moments(folder, previous=ref, expected=188)
    corpus(folder, previous=ref, captures=654, chord_wall=True)
    print("24 profile studies and 56 stock controls matched by row, 336 one-sided edits passed")


def timing(root):
    a, b = (rows(root/k, "paired") for k in ("before", "verified"))
    require(len(a) == len(b) == 1400, "timing")
    eligible = {i for i, e in enumerate(edits(root/"before", "micro")) if
                e["mesh"]["closed"] and e["step"].get("error", 1.) < 1e-6 and "gradient" in e}
    records = defaultdict(list)
    for x, y in zip(a, b, strict=True):
        require((x["case"], x["iteration"]) == (y["case"], y["iteration"]) and x["order"] != y["order"], y)
        if "failure" in y:
            require("clipped sketch edge" in y["failure"], y)
            continue
        require(y["reason"] == "accepted", y)
        if y["iteration"] and x["case"] in eligible:
            require(x["reason"] == "accepted", x)
            for key in ("capture", "forward", "direct", "retained", "backward", "size"):
                records[key].append((x[key], y[key]))
    for key, values in records.items():
        require(len(values) == 736, key)
        print(key, len(values), "median", np.median(values, axis=0), "p95", np.quantile(values, .95, axis=0))
    print("Peak RSS in KiB", max(x["rss"] for x in a), max(y["rss"] for y in b))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--focus", action="store_true")
    args = parser.parse_args()
    original(args.root)
    for group in ("stations134", "threshold134", "scale134"):
        expanded(args.root, group)
    motion(args.root)
    below(args.root)
    crossings(args.root)
    integrals(args.root)
    if not args.focus:
        trials(args.root)
        controls(args.root)
        timing(args.root)
