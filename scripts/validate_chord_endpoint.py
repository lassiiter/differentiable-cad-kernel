"""Replay the checks for the chord endpoint study on raw or compressed measurements."""
import argparse
import math
from pathlib import Path

import numpy as np

from validate_stock_trim import error, read, require, slots


def check_step(row, volume):
    ref = row["occt"]
    for key in ("occt", "direct", "retained"):
        s = row[key]
        require(s["valid"] and s["solids"] == 1 and abs(s["volume"]/volume-1.) < 1e-6, s)
        require(math.dist(s["centroid"], ref["centroid"]) < 1e-5, s)


def geometry(folder, key, count, counts):
    a, b = (read(folder/k, key)["rows"] for k in ("before", "after"))
    require(len(a) == len(b) == count, key)
    changed, opened, accepted = [], [], {}
    for i, (old, row) in enumerate(zip(a, b, strict=True)):
        require(old["spec"] == row["spec"] and old["offset"] == row["offset"], i)
        if old != row:
            require(row["offset"] == 0. and "gradient" in row and not old.get("valid"), i)
            changed.append(i)
        if "mesh" in old and not old["valid"]:
            require(all(old[k]["volume"] < 0 for k in ("direct", "retained")), i)
            opened.append(i)
        if "mesh" not in row:
            require("error" in row and row["offset"] != 0. and "direct" not in row, i)
            continue
        require(row["valid"] and slots.valid(row["mesh"]), i)
        check_step(row, row["volume"])
        accepted[key, i] = row
        if "gradient" in row:
            require(error(row["gradient"], np.array(row["expected"])) < 1e-6, i)
            require(abs(row["moments"][0]/row["volume"]-1.) < 1e-6, i)
            centroid = np.array(row["moments"][1:])/row["moments"][0]
            require(math.dist(centroid, row["occt"]["centroid"]) < 1e-5, i)
        else:
            require(row["offset"] != 0. and "error" in row, i)
    result = (len(changed), len(opened), len(accepted), sum("gradient" in r for r in b))
    print(key, "recovered, previously open, accepted, moments", result)
    require(result == counts, key)
    return accepted


def endpoints(spec):
    k, gap = spec["scale"], spec["gap"]
    r = 1.7*k
    d = 12.*k - (12.*k-r-gap)
    s = math.sqrt(r*r-d*d)
    upper = np.array([r, d])/s
    lower = np.array([0., math.tan(math.radians(-spec["angle"]))])
    return upper, lower


def smooth(row, base):
    upper, chord = endpoints(row["spec"])
    lower = -upper if row["offset"] < 0. else chord
    velocity = np.stack([lower, lower, upper, upper], axis=1)
    expected = np.zeros((2, 4, 3))
    expected[:, :, 1] = velocity
    if "velocity_error" in row:
        return "velocity", []
    rates = [error(row["forward"], expected),
             error(row["reverse"], velocity @ np.array([.12, .25, -.4, .3]))]
    if max(rates) >= 1e-7:
        return "rate", rates
    if any("frozen_error" in e for e in row["edits"]):
        return "frozen", rates
    if "gradient" not in base:
        return "volume", rates
    for minus, plus in zip(row["edits"][::2], row["edits"][1::2], strict=True):
        j, h = plus["j"], plus["step"]
        require(j == minus["j"] and h == -minus["step"] and h > 0., j)
        if not all(e["valid"] and e["layout"] and e["signature"] and e["same_indices"] and
                   max(e["distance"]) < 1e-8 and "volume" in e for e in (minus, plus)):
            return "layout or geometry", rates
        for key in ("frozen", "fresh"):
            observed = (np.array(plus[key])-minus[key])/(2*h)
            rates.append(error(observed, velocity[j]))
        volume = (plus["volume"]-minus["volume"])/(2*h)
        rates.append(error(volume, np.array(base["expected"][j])))
    return ("ok" if max(rates) < 1e-6 else "difference"), rates


def study(folder, accepted):
    rows = read(folder, "edits")["rows"]
    require(len(rows) == len(accepted) and {(r["group"], r["index"]) for r in rows} == set(accepted), "coverage")
    misses, failures, passed, sided = [], {}, [], []
    for r in rows:
        key, i = r["group"], r["index"]
        base = accepted[key, i]
        require(r["spec"] == base["spec"] and r["offset"] == base["offset"] and len(r["caps"]) == 2, i)
        for c in r["caps"]:
            require(c["loop"] and c["oriented"] and abs(c["area_error"]) < 1e-3 and c["residual"] < 1e-8, i)
        if max(max(c["distance"]) for c in r["caps"]) >= 1e-8:
            require(key == "chord" and r["offset"] != 0., i)
            misses.append(i)
        if key != "chord":
            continue
        require(len(r["edits"]) == 12, i)
        require(r["seeds"]["local_probe_steps"] == r["seeds"]["full_fallback_params"] == 0, i)
        if r["offset"] != 0.:
            reason, rates = smooth(r, base)
            if reason == "ok":
                require(i not in misses, i)
                passed.append(max(rates))
            else:
                failures.setdefault(reason, []).append(i)
            continue
        upper, chord = endpoints(r["spec"])
        for e in r["edits"]:
            if "volume" not in e:
                require("error" in e, i)
                continue
            require(e["valid"] and not e["layout"] and max(e["distance"]) < 1e-8, e)
            require(abs(e["volume"]/e["volume_target"]-1.) < 1e-9, e)
            j, step = e["j"], e["step"]
            lower = -upper if step < 0 else chord
            rate = (np.array(e["fresh"])-r["y"])/step
            slope = (e["volume"]-base["volume"])/step
            sided.append((abs(step)/r["spec"]["scale"], error(rate, np.repeat([lower[j], upper[j]], 2)),
                          error(slope, np.array(base["expected"][j]))))
    print("endpoint misses", misses, "smooth checks", len(passed), max(passed), failures)
    print("one-sided edits", len(sided))
    for size, count, limit in ((.02, 22, .055), (.01, 24, .027), (.005, 22, .013)):
        sub = [s[1:] for s in sided if math.isclose(s[0], size)]
        require(len(sub) == count and np.max(sub) < limit, size)
        print(size, len(sub), "max scaled endpoint and volume secant errors", np.max(sub, axis=0))
    require(misses == [10, 11, 12, 13, 28, 29, 42, 46, 47] and len(sided) == 68, "edits")
    require(len(passed) == 28, failures)


def check(folder):
    before, after = folder/"before", folder/"after"
    for key in ("disk", "motion", "pose", "scale", "ops", "strips", "contact", "nearby", "moments",
                "repairs", "finer", "new", "edges", "integrals", "extended"):
        a, b = (read(d, key)["rows"] for d in (before, after))
        require(a and a == b, key)
        print(key, len(a), "unchanged")
    a, b = (read(d, "precise")["rows"] for d in (before, after))
    require(len(a) == 169 and len(b) == 175 and a == b[:169], "precision controls")
    datasets = {k: read(after, k)["rows"] for k in ("integrals", "extended", "endpoint")}
    tested = {(key, i) for key, rows in datasets.items() for i, row in enumerate(rows) if "jacobian" in row}
    require(len(tested) == 175 and tested == {(r["source"], r["index"]) for r in b}, "Jacobians")
    for rec in b:
        row = datasets[rec["source"]][rec["index"]]
        jac = np.array(rec["jacobian"])
        require(error(row["jacobian"], jac) < 1e-6, rec)
        require(error(row["reverse"], jac @ [.2, -.5, .6, .1]) < 1e-6, rec)
        require(error(row["moments"], np.array(row["target"])) < 1e-6, rec)
        check_step(row, row["target"][0])
    accepted = geometry(folder, "chord", 54, (6, 3, 45, 40))
    accepted.update(geometry(folder, "extra", 120, (31, 11, 115, 115)))
    study(after, accepted)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
