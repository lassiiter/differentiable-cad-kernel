"""Replay exact circular endpoint contacts, nearby edits and negative controls."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from validate_chord_intersections import corpus, moments, near, require, rows, slots, stats


PRIOR = Path(__file__).resolve().parents[1]/"docs/results/chord-intersections"


def contact(root):
    baseline, fresh = (rows(root/k, "limits") for k in ("before", "after"))
    require(baseline == rows(PRIOR/"fine", "limits") and len(fresh) == len(baseline) == 28, "limits")
    require(sum(not r["valid"] and "gradient" in r for r in baseline) == 6, "open")
    require(sum("gradient" not in r for r in baseline) == 8, "old refusals")
    require(sum(r.get("step", {}).get("error", 1.) < 1e-6 for r in baseline) == 12, "volume")
    for a, b in zip(baseline, fresh, strict=True):
        require(a["spec"] == b["spec"] and b["valid"] and b["step"]["error"] < 1e-6, b)
        require("arc endpoint contact" in b["failure"] and "gradient" not in b, b)

    old, new = (rows(root/k, "contact") for k in ("before", "after"))
    require(len(old) == len(new) == 168, "placements")
    require([r["spec"] for r in new[:56] if not r["spec"]["swap"]] == [r["spec"] for r in fresh], "grid")
    metrics = defaultdict(list)
    for i, (a, b) in enumerate(zip(old, new, strict=True)):
        require(i == a["index"] == b["index"] and a["spec"] == b["spec"], i)
        require(b["same"] and b["direct"] == b["retained"], i)
        clipped = int(b["spec"]["alpha"] < 0.)
        for name in ("direct", "external"):
            obj = b[name]
            require(obj["valid"] and obj["solids"] == 1, (name, i))
            require(obj["kinds"] == dict(CYLINDER=2, PLANE=3+clipped), i)
            require(obj["edges"] == dict(CIRCLE=4, LINE=5+3*clipped), i)
            require(obj["incidence"] == [3]*(6+2*clipped), i)
            for key, limit in (("error", 1e-6), ("distance", 1e-5), ("endpoint", 1e-8),
                               ("LINE", 1e-8), ("CIRCLE", 1e-8)):
                require(obj[key] < limit, (name, i, key))
                metrics[name, key].append(obj[key])
        require(len(b["samples"]) == 2, i)
        for s in b["samples"]:
            require(slots.valid(s["mesh"]), (i, s))
            for key in ("position", "normal", "velocity0", "velocity1"):
                require(s[key].startswith("DiffError") and "arc endpoint contact" in s[key], (i, key))
            for key in ("station", "v", "n"):
                require(s[key] < 1e-8, i)
                metrics[key].append(s[key])
    for name in ("direct", "retained"):
        counts = Counter((x.get("valid", False), x.get("error", 1.) < 1e-6, x.get("endpoint", 1.) < 1e-8)
                         for x in (r[name] for r in old))
        require(counts == {(False, False, False): 36, (True, False, False): 30,
                           (True, True, False): 1, (True, True, True): 101}, counts)
        print("baseline", name, counts)
    for j in (0, 1):
        counts = Counter((s["mesh"]["closed"], s["position"] == "accepted") for s in (r["samples"][j] for r in old))
        require(counts == {(False, True): 36, (True, True): 84, (True, False): 48}, counts)
    for key, values in metrics.items():
        stats(key, values)
    return new


def sides(root, contacts):
    runs = rows(root/"after", "sides")
    require(len(runs) == 28 and len({r["index"] for r in runs}) == 28, "models")
    metrics = defaultdict(list)
    station = iter(rows(root/"after", "station133"))
    for r in runs:
        ref = contacts[r["index"]]
        require(ref["spec"] == r["spec"] and len(r["edits"]) == 12, r["index"])
        seen = set()
        for e in r["edits"]:
            j, sign, f = e["j"], e["sign"], e["factor"]
            require(sign*e["delta"] > 0. and f in (1., .65, .4) and j in (0, 1), e)
            seen.add((j, sign, f))
            tip = next(station)
            require((tip["index"], tip["j"], tip["delta"]) == (r["index"], j, e["delta"]), tip)
            require(tip["error"] < 1e-8 and abs(tip["point"][0]-12.) < 1e-8, tip)
            require(tip["speed"][0] > .93 if sign < 0 else abs(tip["speed"][0]) < 1e-8, tip)
            metrics["tip"].append(tip["error"])
            require(all(e[k].startswith("TopologyChangedError") for k in ("reuse", "reuse_normals", "reverse_reuse")), e)
            require(e["expected"] == ref["rate"][j] and slots.valid(e["mesh"]), e)
            obj = e["step"]
            require(obj["valid"] and obj["solids"] == 1 and obj["error"] < 1e-6, e)
            n, m = {"whole": (3, 2), "chord": (4, 2), "segment": (4, 3)}[e["section"]]
            require(obj["kinds"] == dict(PLANE=n, CYLINDER=m), e)
            metrics["STEP"].append(obj["error"])
            deviation = abs(e["step_rate"]-e["rate"])
            require(deviation < 1e-4, e)
            metrics["secant"].append(deviation)
            metrics["limit", f].append(abs(e["step_rate"]-e["expected"]))
            for k, (x, y) in enumerate(zip(e["gradient"], e["exact"], strict=True)):
                error = abs(x/y-1.) if y else abs(x)
                require(error < (.01 if y else 1e-8), e)
                metrics["slope", k, bool(y)].append(error)
        require(len(seen) == 12, r["index"])
    require(next(station, None) is None, "unexpected edits")
    for key, values in metrics.items():
        stats(key, values)


def boundary(root):
    for stage, expected in (("before", (32, 12, 180, 124)), ("after", (26, 6, 192, 0))):
        edits = [e for r in rows(root/stage, "micro") for e in r["edits"]]
        opens = [e for e in edits if not e["mesh"]["closed"]]
        results = (len(opens), sum("gradient" in e for e in opens),
                   sum(e["step"].get("error", 1.) < 1e-6 for e in edits),
                   sum(e["reuse"] == "accepted" for e in edits))
        require(len(edits) == 280 and results == expected, results)
        print("Fine edits", stage, results)
        if stage == "after":
            for section in ("chord", "segment", "whole"):
                group = [e for e in edits if e["section"] == section]
                passing = sum(e["mesh"]["closed"] and "gradient" in e and all(
                    abs(x/y-1.) < .01 if y else abs(x) < 1e-8
                    for x, y in zip(e["gradient"], e["exact"], strict=True)) for e in group)
                print(section, len(group), "closed", sum(e["mesh"]["closed"] for e in group),
                      "volume", sum(e["step"].get("error", 1.) < 1e-6 for e in group),
                      "closed and both slopes", passing)
        print(Counter((e["mesh"]["closed"], "gradient" in e, e["step"].get("error", 1.) < 1e-6) for e in edits))


def previous(root):
    names = ("imports", "offsets", "double", "audit", "near", "randomized", "frames",
             "motion", "raw", "rails", "randomized_rails", "study", "refined", "stations", "segments",
             "chord", "uncoupled", "sections", "motion132", "intervals132", "boundary132")
    for name in names:
        require(rows(root/"after", name) == rows(PRIOR/"fine", name), name)
    folder = root/"controls"
    ref = PRIOR/"fine-controls/after"
    stock = {q.name.split(".")[0] for q in ref.glob("*.json.gz")}
    require(len(stock) == 56, "prior controls")
    for name in sorted(stock):
        require(rows(folder/"after", name) == rows(ref, name), name)
    near(folder/"after")
    moments(folder, previous=ref, expected=188)
    corpus(folder, previous=ref, captures=654, chord_wall=True)
    print("21 previous profiles and 56 stock files agree by row")


def timing(root):
    a, b = (rows(root/k, "paired") for k in ("before", "after"))
    require(len(a) == len(b) == 1680, "timing")
    records = defaultdict(list)
    for x, y in zip(a, b, strict=True):
        require((x["case"], x["iteration"]) == (y["case"], y["iteration"]) and x["order"] != y["order"], y)
        require("arc endpoint contact" in y["reason"] and y["size"] > 0, y)
        if y["iteration"]:
            for key in ("capture", "forward", "direct", "retained", "backward", "size"):
                if "failure" in x:
                    records["recovered", key].append(y[key])
                else:
                    records["paired", key].append((x[key], y[key]))
    for name, values in records.items():
        require(len(values) == (324 if name[0] == "recovered" else 1188), name)
        print(name, "median", np.median(values, axis=0), "p95", np.quantile(values, .95, axis=0))
    print("peak RSS in KiB", max(x["rss"] for x in a), max(y["rss"] for y in b))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--focus", action="store_true")
    args = parser.parse_args()
    sides(args.root, contact(args.root))
    boundary(args.root)
    if not args.focus:
        previous(args.root)
        timing(args.root)
