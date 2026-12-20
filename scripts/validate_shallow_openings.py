"""Check transverse stock cuts near tangency against analytical and OCCT results."""
import argparse
from collections import Counter, defaultdict
import math
from pathlib import Path

import numpy as np

from validate_chord_wall import rows
from validate_lower_arcs import check_step, corpus, error, moments, require, slots
from validate_stock_trim import motion


PRIOR = Path(__file__).resolve().parents[1]/"docs/results/chord-wall/after"


def report(name, values):
    print(name, len(values), "median p95 max", *np.quantile(values, [.5, .95, 1.]),
          "above 1e-6", sum(v > 1e-6 for v in values))


def clearance(folder):
    original, current = (rows(root, "tangent") for root in (PRIOR, folder))
    require(len(current) == 54, "clearance coverage")
    errors = []
    for a, b in zip(original, current, strict=True):
        require(a["spec"] == b["spec"] and a["index"] == b["index"], a["index"])
        if b["spec"]["gap"] == 0.:
            require(a == b and "error" in b and "mesh" not in b, b["index"])
        else:
            require(b["valid"] and slots.valid(b["mesh"]) and max(b["distance"]) < 1e-8, b["index"])
            errors.append(error(b["gradient"], np.array(b["expected"])))
    report("clearance volume rate", errors)
    require(len(errors) == 48 and max(errors) < 1e-7, "clearance")
    return [b["spec"] for b in current if b["spec"]["gap"]]


def near(folder):
    data = rows(folder, "near")
    require(len(data) == 80 and [r["spec"] for r in data[:48]] == clearance(folder), "coverage")
    for a, b in zip(data[48::2], data[49::2], strict=True):
        require(a["group"] == b["group"] == "random" and not a["spec"]["reverse"] and
                b["spec"] == dict(a["spec"], reverse=True), a["index"])
    native, slopes, changes = defaultdict(list), defaultdict(list), Counter()
    for i, row in enumerate(data):
        spec = row["spec"]
        require(i == row["index"] and slots.valid(row["mesh"]), i)
        require(row["side"][0] >= 4 and row["side"][1] == 0, i)
        require(max(row["distance"]+row["replay"]) < 1e-8, i)
        check_step(row, row["target"][0])
        for key in ("seeds", "stats"):
            require(row[key]["local_probe_steps"] == row[key]["full_fallback_params"] == 0, i)
        for key in ("moments", "fine"):
            require(error(row[key], np.array(row["target"])) < 1e-6, i)
        jac = np.array(row["high"])
        native["moments"].append(error(row["jacobian"], jac))
        native["moment pullback"].append(error(row["reverse"], jac @ [.2, -.5, .6, .1]))
        k = spec["scale"]
        r = 1.7*k
        d = 12.*k-(12.*k-r-spec["gap"])
        s = math.sqrt((r-d)*(r+d))
        require(s == row["s"], i)
        signs = np.array([-1., -1., 1., 1.])
        rates = np.zeros((2, 4, 3))
        rates[:, :, 1] = np.array([r, d])[:, None]*signs/s
        dn = np.zeros_like(rates)
        dn[:, :, 0] = np.array([d/r**2, 1./r])[:, None]
        dn[:, :, 1] = -np.array([(d/r)**2, d/r])[:, None]*signs/s
        normal = np.zeros((4, 3))
        normal[:, 0], normal[:, 1] = -d/r, -signs*s/r
        native["normal"].append(error(row["normal"], normal))
        native["forward"].append(error(row["forward"], rates))
        w = np.linspace(-.7, .8, 12)
        for key, ref in (("pos_vjp", rates), ("normal_vjp", dn)):
            native[key].append(error(row[key], ref.reshape(2, -1) @ w))
        changes[row["cross"]] += 1
        require(row["cross"] in ("TopologyChangedError", "CadBuildError"), i)
        edits = row["edits"]
        require(len(edits) == 16, i)
        for z, (a, b) in enumerate(zip(edits[::2], edits[1::2], strict=True)):
            j, factor = z//4, (.02, .005, .00125, .0003125)[z%4]
            require(a["j"] == b["j"] == j and a["factor"] == b["factor"] == factor, i)
            require(a["h"] < 0. < b["h"] and all(x["valid"] and x["layout"] for x in (a, b)), i)
            for mode in ("fresh", "frozen", "fresh_n", "frozen_n"):
                delta = (np.array(b[mode])-a[mode])/(b["h"]-a["h"])
                slopes[mode, factor].append(error(delta, (dn if mode.endswith("_n") else rates)[j]))
    print("crossing refusals", changes)
    for name, values in native.items():
        report(name, values)
        require(max(values) < 1e-7, name)
    for name, values in slopes.items():
        report(name, values)
        # Keep every raw miss visible, including loss of precision in
        # the nearly constant x component at the smallest radius step.
        mode, fraction = name
        expected_misses = 160 if fraction >= .005 else int(mode.endswith("_n") and fraction == .0003125)*2
        require(len(values) == 160 and sum(v > 1e-6 for v in values) == expected_misses, name)


def controls(root):
    folder = root/"after"
    moments(root, previous=PRIOR, expected=188)
    for name, size in (("integrals", 104), ("extended", 90), ("endpoint", 6)):
        records = rows(folder, name)
        require(len(records) == size, name)
        for i, r in enumerate(records):
            require(("jacobian" in r) == (r["group"] != "reject"), (name, i))
            if "jacobian" in r:
                require(r["stats"]["full_fallback_params"] == r["stats"]["local_probe_steps"] == 0, i)
    corpus(root, previous=PRIOR, captures=654, chord_wall=True)
    motion(folder)
    motion(folder, recovered=True)
    for name in ("adjacent", "adjfull", "adjself", "axes", "axis_partition", "centers", "chord",
                 "cutcenters", "cutfull", "cutoff", "cutself", "disk", "endpoint", "extra", "full",
                 "lower", "lower_full", "lower_motion", "many", "more", "motion", "motion108",
                 "motion109", "motion110", "motion111", "new", "normals", "ops", "partition",
                 "planar110", "planar111", "planes", "pose", "posed", "rims112", "scale", "self",
                 "singular", "spans", "stations", "step108", "step112", "threshold"):
        require(rows(folder, name) == rows(PRIOR, name), name)
    for name in ("strips", "finer", "repairs", "contact", "nearby", "moments"):
        for i, (x, r) in enumerate(zip(rows(PRIOR, name), rows(folder, name), strict=True)):
            if x == r:
                continue
            if name == "moments":
                require(x["gap"] == r["gap"] and x["reverse"] == r["reverse"], i)
                for key in ("values", "slope"):
                    require(error(r[key], np.array(x[key])) < 1e-7, i)
                continue
            require(x["spec"] == r["spec"] and slots.valid(r["mesh"]), (name, i))
            if name in ("contact", "nearby"):
                require(r["endpoint_speed_error"] < 1e-7 and max(r["endpoints"]) < 1e-8, i)
                for key in ("direct", "retained"):
                    y = r[key]
                    require(y["valid"] and y["solids"] == 1, i)
                    require(abs(y["volume"]/r["reference"]["volume"]-1.) < 1e-6, i)
            else:
                require(max(r["junctions"]) < 1e-8, i)
                for key in ("forward", "reverse"):
                    require(error(r[key], np.array(x[key])) < 1e-7, i)
                for q in r["pairs"]:
                    for e in q["ends"]:
                        require(e["layout"] and e["signature"] and e["valid"], (name, i))
    for r in rows(folder, "tips"):
        require(max(r["distance"]) < 1e-8, r["index"])
        for e in r["edits"]:
            require(max(e["native"], e["reverse"]) < 1e-7, r["index"])
            require(max(e["fresh"], e["frozen"]) < 1e-6, r["index"])


def other_side(root):
    before, after = (rows(root/k, "near") for k in ("before", "after"))
    outcomes = Counter()
    for a, b in zip(before, after, strict=True):
        require(a["spec"] == b["spec"] and a["index"] == b["index"], b["index"])
        outcomes[a["group"], "jacobian" in a] += 1
    print("before", outcomes)
    require(outcomes == {("clearance", False):21, ("clearance", True):27,
                         ("random", False):8, ("random", True):24}, "baseline")
    cases = rows(root/"after", "inside")
    require(cases == rows(root/"before", "inside"), "positive gaps changed")
    results = Counter()
    for a, x, s in zip(after, cases, rows(root/"after", "clear_step"), strict=True):
        require(x["spec"] == s["spec"] == dict(a["spec"], gap=-a["spec"]["gap"]), x["index"])
        if "mesh" not in x:
            results["refused"] += 1
        elif not x["mesh"]["closed"]:
            results["open"] += 1
            require("volume" not in x, x["index"])
        else:
            require(slots.valid(x["mesh"]), x["index"])
            results["closed"] += 1
        results["jacobian"] += int("jacobian" in x)
        if "direct" in s:
            check_step(s, s["volume"])
            results["step"] += 1
        else:
            require("direct_error" in s and "retained_error" in s, x["index"])
    print("opposite side", results)
    require(results == {"closed":51, "open":28, "refused":1, "jacobian":49, "step":65}, results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    near(args.folder/"after")
    other_side(args.folder)
    controls(args.folder)
