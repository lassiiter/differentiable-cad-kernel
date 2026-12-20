"""Replay shallow junction comparisons from raw or compressed evidence."""
import argparse
from collections import Counter, defaultdict
from itertools import product
import math
from pathlib import Path

import mpmath as mp
import numpy as np

from validate_shallow_openings import check_step, corpus, error, moments, near, report, require, rows, slots

RESULTS = Path(__file__).resolve().parents[1] / "docs/results"
THIN = RESULTS / "thin-stock/after"
LOCAL = RESULTS / "local-mesh/after"


def reference(spec):
    # Evaluate the geometry at the binary inputs actually used by cut().
    k = spec["scale"]
    with mp.workdps(60):
        r = mp.mpf(1.7*k)
        d = mp.mpf(12.*k) - mp.mpf(12.*k-1.7*k-spec["gap"])
        s = mp.sqrt(r*r-d*d)
        rate = np.array([float(r/s), float(d/s)])
        normal_rate = np.array([[float(d/r**2), float((d/r)**2/s)],
                                [float(1/r), float(d/r/s)]])
        n = np.array([float(-d/r), float(s/r)])
    signs = np.array([-1., -1., 1., 1.])
    dv = np.zeros((2, 4, 3))
    dv[:, :, 1] = rate[:, None]*signs
    dn = np.zeros_like(dv)
    dn[:, :, 0] = normal_rate[:, :1]
    dn[:, :, 1] = -normal_rate[:, 1:]*signs
    normal = np.zeros((4, 3))
    normal[:, 0], normal[:, 1] = n[0], -signs*n[1]
    return dv, dn, normal


def seeds(stats):
    require(stats["local_probe_steps"] == stats["full_fallback_params"] == 0, stats)


def openings(root, name):
    print(name)
    before, after = (rows(root/k, name) for k in ("before", "after"))
    split = [q for q in rows(root/"after", "split") if q["source"] == name]
    require(len(split) == len(after), name)
    source = rows(THIN, "thin")[112:] if name == "near" else before
    require(len(after) == (30 if name == "near" else 32), name)
    metrics, slopes, failures = defaultdict(list), defaultdict(list), Counter()
    for i, (old, r, src) in enumerate(zip(before, after, source, strict=True)):
        spec = r["spec"]
        require(old["spec"] == spec and "mesh" not in old and old["index"] == r["index"] == i, i)
        if name == "near":
            require(spec == dict(src["spec"], gap=-src["spec"]["gap"]), i)
            require(old["source"] == r["source"] == 112+i, i)
        else:
            require(old["source"] == r["source"] == i//2 and spec["reverse"] == bool(i%2), i)
            require(-1.e-6 < spec["gap"] < -1.e-7 and abs(spec["angle"]+73.) < .15, i)
            if i%2:
                require(spec == dict(after[i-1]["spec"], reverse=True), i)
        reason, = [k for k in ("nonmanifold", "open boundary", "WatertightnessSwap") if k in old["error"]]
        failures[reason] += 1
        require(slots.valid(r["mesh"]) and r["side"][0] >= 4 and r["side"][1] == 0, i)
        require(r["cross"] == "TopologyChangedError", i)
        metrics["endpoint"].extend(r["distance"])
        metrics["replay"].extend(r["replay"])
        for k in ("seeds", "stats"):
            seeds(r[k])
        one = r["occt"]
        require(one["valid"] == (name != "randomized" or i not in (24, 25)), (name, i))
        require(one["solids"] == 1 and one["error"] < 1e-6, i)
        if one["valid"]:
            check_step(r, r["target"][0])
        # Check all imports against the split sketch and analytic moments,
        # including the two invalid independent single-arc reconstructions.
        require(split[i]["spec"] == spec and split[i]["index"] == i, i)
        ref = split[i]["result"]
        require(ref["kinds"]["CYLINDER"] == 2, i)
        check_step(dict(r, occt=ref), r["target"][0])
        center = np.array(r["target"][1:])/r["target"][0]
        metrics["split analytic center"].append(math.dist(ref["centroid"], center))
        metrics["split volume"].append(ref["error"])
        for k in ("direct", "retained"):
            require(r[k]["kinds"]["CYLINDER"] == 2, i)
            metrics["volume"].append(abs(r[k]["volume"]/r["target"][0]-1.))
            metrics["center"].append(math.dist(r[k]["centroid"], ref["centroid"]))
            metrics["analytic center"].append(math.dist(r[k]["centroid"], center))
        for k in ("moments", "fine"):
            metrics["integral"].append(error(r[k], np.array(r["target"])))
        jac = np.array(r["high"])
        metrics["Jacobian"].append(error(r["jacobian"], jac))
        metrics["moment pullback"].append(error(r["reverse"], jac @ [.2, -.5, .6, .1]))
        dv, dn, normal = reference(spec)
        metrics["normal"].append(error(r["normal"], normal))
        metrics["speed"].append(error(r["forward"], dv))
        for k, ref in (("pos_vjp", dv), ("normal_vjp", dn)):
            metrics[k].append(error(r[k], ref.reshape(2, -1) @ np.linspace(-.7, .8, 12)))
        plan = product((0, 1), (.04, .02, .005, .00125, .0003125))
        for (j, factor), a, b in zip(plan, r["edits"][::2], r["edits"][1::2], strict=True):
            require(a["h"] < 0 < b["h"], i)
            for e in (a, b):
                require(e["valid"] and e["layout"] and (e["j"], e["factor"]) == (j, factor), i)
            for mode in ("fresh", "frozen", "fresh_n", "frozen_n"):
                rate = (np.asarray(b[mode])-a[mode])/(b["h"]-a["h"])
                slopes[mode, factor].append(error(rate, (dn if mode.endswith("_n") else dv)[j]))
    print("baseline", failures)
    expected = {"nonmanifold": 2, "open boundary": 26, "WatertightnessSwap": 2}
    require(failures == (expected if name == "near" else {"open boundary": 32}), failures)
    for k, values in metrics.items():
        report(k, values)
        require(max(values) < {"endpoint": 1e-8, "replay": 1e-8, "volume": 1e-6, "center": 1e-5}.get(k, 1e-7), k)
    for k, values in slopes.items():
        report(k, values)
        if k[1] <= .00125:
            require(max(values) < 1e-6, k)


def boundary(root):
    before, after = (rows(root/k, "boundary") for k in ("before", "after"))
    plan = product((.5, 1., 3.), (False, True), (-1., 1.), (-5., -1.01, -.99, 0., .99, 1.01, 5.))
    outcomes = Counter()
    for (k, rev, sign, dist), old, r in zip(plan, before, after, strict=True):
        spec = r["spec"]
        require(old["spec"] == spec and "error" in old and "mesh" not in old, spec)
        require((k, rev, sign, dist) == (spec["scale"], spec["reverse"], r["sign"], r["nanometers"]), spec)
        rad = 1.7*k
        beta = math.acos((12.*k-(12.*k-rad+5e-7))/rad)
        require(abs((beta-sign*math.radians(spec["angle"]+73.))*rad-dist*1e-6) < 1e-10, spec)
        if dist <= 1.:
            require(old == r, spec)
            outcomes["unchanged refusal"] += 1
        else:
            require(r["valid"] and slots.valid(r["mesh"]) and max(r["distance"]+[r["replay"]]) < 1e-8, spec)
            seeds(r["seeds"])
            require(error(r["speed"], reference(spec)[0]) < 1e-7, spec)
            outcomes["recovered"] += 1
    print("boundary", outcomes)
    require(outcomes == {"unchanged refusal": 60, "recovered": 24}, outcomes)


def columns(root):
    for name, tilt in (("columns", .001), ("half", .0005)):
        trials = rows(root/"after", name)
        require(len(trials) == 30, name)
        missed = Counter()
        errors = defaultdict(list)
        for r, base in zip(trials, rows(root/"after", "near"), strict=True):
            require(r["index"] == base["source"] and r["case"]["spec"] == base["spec"], name)
            seeds(r["seeds"])
            plan = (1e-8, 1e-8, 1e-4, .001, 1e-8, 1e-4, tilt, 1e-4)
            for j, (c, width) in enumerate(zip(r["columns"], plan, strict=True)):
                require((c["j"], c["width"]) == (j, width), j)
                require(error(c["forward"], c["reverse"]) < 1e-7, j)
                for key in ("fresh", "frozen"):
                    if key not in c:
                        require(key == "frozen" and j == 6 and base["spec"]["scale"] == 3.
                                and "matching tolerance" in c["error"], c)
                        missed[key] += 1
                        continue
                    s = c[key]
                    require(np.allclose(s["widths"], [width, 2.*width], atol=1e-14, rtol=0.), j)
                    errors[key].append(max(s["worst"], error(s["v_weighted"], c["reverse"]),
                                           error(s["n_weighted"], c["normal"])))
        print(name, "unavailable", missed)
        require(missed == ({"frozen": 10} if name == "columns" else {}), missed)
        for k, values in errors.items():
            report((name, k), values)
            require(max(values) < 1e-6, k)


def timing(root):
    data = [rows(root/key, "paired") for key in ("before", "after")]
    plan = set(product(range(10), range(110)))
    metrics = defaultdict(list)
    for a, b in zip(*data, strict=True):
        i, k = a["case"], a["iteration"]
        plan.remove((k, i))
        require((i, k) == (b["case"], b["iteration"]) and a["order"]+b["order"] == 1, i)
        require(("failure" in a) == (i < 30) and b["size"] > 0, i)
        if i >= 30:
            require(a["size"] == b["size"], i)
        if not k:
            continue
        if i < 30:
            metrics["refusal"].append(a["elapsed"])
        for key in ("capture", "retained", "velocity", "replay"):
            if i >= 30:
                metrics[key, "old"].append(a[key])
            metrics[key, "new" if i >= 30 else "recovered"].append(b[key])
    require(not plan, "incomplete timings")
    for key, values in metrics.items():
        print("ms", key, len(values), np.median(values), sorted(values)[int(.95*len(values))])



def controls(root):
    folder = root/"controls/after"
    near(folder)
    moments(root/"controls", previous=THIN, expected=188)
    corpus(root/"controls", previous=THIN, captures=654, chord_wall=True)
    files = {p.name.split(".")[0] for p in folder.glob("*.json*")}
    require(len(files) == 56, "prior studies")
    for name in sorted(files):
        require(rows(folder, name) == rows(THIN, name), name)
    require(rows(root/"after", "frames") == rows(LOCAL, "frames"), "local meshes")
    counts = Counter()
    for r, old in zip(rows(root/"after", "motion"), rows(LOCAL, "motion"), strict=True):
        require(dict(old, cross="TopologyChangedError") == r, r["index"])
        require((112 <= r["index"] < 142) == (old["cross"] == "CadBuildError"), r["index"])
        counts[old["cross"]] += 1
    print("local crossing errors before", counts)
    require(counts == {"TopologyChangedError": 336, "CadBuildError": 30}, counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    folder = parser.parse_args().root
    openings(folder, "near")
    openings(folder, "randomized")
    boundary(folder)
    columns(folder)
    controls(folder)
    timing(folder)
