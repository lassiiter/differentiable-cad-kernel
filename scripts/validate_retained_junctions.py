"""Check short surviving strips, analytic derivatives and STEP curve identity."""
import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import math

import mpmath as mp
import numpy as np

from validate_junction_crossings import controls, error, report, require, rows, seeds, slots, check_step

PRIOR = Path(__file__).resolve().parents[1]/"docs/results/junction-crossings/after"


def reference(row):
    s, sign = row["spec"], row["sign"]
    with mp.workdps(60):
        k = s["scale"]
        r = mp.mpf(1.7*k)
        wall = mp.mpf(12.*k)
        cx = mp.mpf(12.*k-1.7*k-s["gap"])
        cy = mp.mpf(5.*k+s["shift"])
        delta = mp.mpf("1e-30")
        a = mp.radians(mp.mpf(s["angle"])+73)

        def sample(r, x):
            beta = mp.acos((wall-x)/r)
            angles = [-beta, beta, a]
            points = [(u, z) for u in angles for z in (0, 10*k)]
            # The projected mean of four corners bisects the short arc.
            points.append(((sign*beta+a)/2, 5*k))
            return [[x+r*mp.cos(q), cy+r*mp.sin(q), z] for q, z in points] + [
                [-mp.cos(q), -mp.sin(q), 0] for q, _ in points]

        base = np.array(sample(r, cx), dtype=float)
        deriv = np.array([[[float(mp.im(u)/delta) for u in v] for v in sample(r+dr, cx+dx)]
                          for dr, dx in ((delta*mp.j, 0), (0, delta*mp.j))])
    return base, deriv


def motion(records, label):
    metrics, slopes = defaultdict(list), defaultdict(list)
    outcomes = Counter()
    for r in records:
        i = (label, r["index"])
        require("error" not in r and slots.valid(r["mesh"]), i)
        seeds(r["seeds"])
        base, deriv = reference(r)
        ids = r["vertices"]
        near = 0 if r["sign"] < 0 else 2
        selected = [near, near+1, 4, 5]
        corners = {ids[j] for j in selected}
        require(len(set(ids+[r["center"]])) == 7 and len(r["strip"]) == 4, i)
        counts = Counter(j for tri in r["strip"] for j in tri)
        require(counts.pop(r["center"]) == 4 and counts == {j: 2 for j in corners}, i)
        require(len(set(r["patch"])) == 4 and all(len(normals) == 3 for normals in r["normals"]), i)
        for j, normals in enumerate(r["normals"]):
            targets = [[0., 0., 1. if j%2 else -1.], base[7+j], [1., 0., 0.] if j < 4 else base[7+j]]
            require(error(sorted(normals), np.array(sorted(np.array(targets).tolist()))) < 1e-7, i)
        metrics["point"].append(np.max(np.linalg.norm(r["coords"]-base[:7], axis=1)))
        metrics["replay"].extend(r["replay"])
        metrics["normal"].append(error(r["cylinder"], base[7:]))
        metrics["strip"].append(error(r["strip_normals"], base[7:][selected]))
        metrics["velocity"].append(error(r["speed"], deriv[:, :7]))
        for field, ref in (("pos", deriv[:, :7]), ("normal", deriv[:, 7:]),
                           ("strip_rate", deriv[:, 7:][:, selected])):
            flat = ref.reshape(2, -1)
            metrics[field+" pullback"].append(error(r[field], flat @ np.linspace(-.7, .8, flat.shape[1])))
        for direction, e in zip((-1., 1.), r["edits"], strict=True):
            require(e["orient"] == direction and e["valid"], i)
            require(e["layout"] == (direction < 0), i)
            require(e["replay"] == ("accepted" if direction < 0 else "TopologyChangedError"), i)
        widths = (.06, .05, .04, .02) if label == "resolved" else (.01, .0075, .005)
        for (j, h), e in zip(product((0, 1), widths), r["slopes"], strict=True):
            require((e["j"], e["frac"]) == (j, h), i)
            if label == "resolved":
                require(all(q["valid"] and q["signature"] for q in e["probes"]), i)
                require(("error" in e) == (not e["probes"][-1]["layout"]), i)
            if "error" in e:
                outcomes[h] += 1
                continue
            x = np.arange(1, 5)*h
            if label == "resolved":
                x = x*(2.-x)
            require(np.allclose(e["h"], x*r["spec"]["gap"], rtol=0, atol=1e-14), i)
            for key in ("fresh", "frozen"):
                slopes[key, h].append(error(e[key], deriv[j]))
    print(label, len(records), "refusals", outcomes)
    for k, v in metrics.items():
        report(k, v)
        require(max(v) < (1e-8 if k in ("point", "replay") else 1e-7), k)
    for k, v in slopes.items():
        report(k, v)
    if label == "resolved":
        require(len(records) == 144, label)
        require(outcomes == {.06: 12, .04: 6, .02: 6}, outcomes)
        for h in (.06, .05, .04):
            for mode in ("fresh", "frozen"):
                v = slopes[mode, h]
                require(len(v) == 288-outcomes[h] and max(v) < 1e-6, h)
    else:
        require(not outcomes, label)


def check_curves(arcs, r, raw):
    spec = r["spec"]
    k = spec["scale"]
    radius = 1.7*k
    d = 12.*k-(10.3*k-spec["gap"])
    beta = math.atan2(math.sqrt((radius-d)*(radius+d)), d)
    start = math.radians(spec["angle"])
    q = start+math.radians(73.)
    expected = [(start, -beta), (beta, start+math.pi)]
    if q < 0:
        expected[:1] = [(start, q), (q, -beta)]
    else:
        expected[1:] = [(beta, q), (q, start+math.pi)]
    require(len(arcs) == 6, spec)
    lines = 0
    errors = []
    for z in (0., 10.*k):
        spans = []
        for edge in arcs:
            p, b = edge["ends"]
            if abs(p[2]-z) >= 1e-8:
                continue
            require(abs(b[2]-z) < 1e-8, edge)
            angles = [math.atan2(y, x) for x, y, _ in (p, b)]
            lo, hi = sorted(angles)
            spans.append((lo, hi))
            errors.extend(abs(math.hypot(x, y)-radius) for x, y, _ in (p, b))
            if raw:
                require(edge["forward"] and sorted(edge["uses"]) == [False, True], edge)
                axis = [0., 0., 1. if angles[1] > angles[0] else -1.]
                require(math.dist(edge["axis"], axis) < 1e-8, edge)
            else:
                errors.append(abs(edge["length"]-radius*(hi-lo)))
                if edge["kind"] == "LINE":
                    lines += 1
                    require(abs(edge["length"]-r["distance"]) < 1e-8, edge)
                    continue
                require(edge["kind"] == "CIRCLE", edge)
            errors.extend((abs(edge["radius"]-radius), math.dist(edge["center"], [0., 0., z])))
        for actual, target in zip(sorted(spans), expected, strict=True):
            errors.extend(radius*abs(a-b) for a, b in zip(actual, target, strict=True))
    require(max(errors) < 1e-8, (spec, max(errors)))
    return lines, max(errors)


def exchange(folder):
    data = rows(folder, "raw")
    metrics, kinds = defaultdict(list), Counter()
    require(len(data) == 48, "raw STEP cases")
    for rec in data:
        name = rec["group"]
        r, = [x for x in rows(folder, name) if x["index"] == rec["index"]]
        require(rec["spec"] == r["spec"], name)
        seeds(r["stats"])
        check_step(r, r["target"][0])
        for key in ("moments", "fine"):
            metrics["integrals"].append(error(r[key], np.array(r["target"])))
        high = np.array(r["high"])
        metrics["Jacobian"].append(error(r["jacobian"], high))
        metrics["VJP"].append(error(r["reverse"], high @ [.2, -.5, .6, .1]))
        for key in ("direct", "retained"):
            e = r[key]
            require(e["kinds"]["CYLINDER"] == 3 and e["circles"] == 6, e)
            lines, delta = check_curves(e["rims"], r, False)
            kinds[lines] += 1
            metrics["imported rim"].append(delta)
            metrics["STEP volume"].append(e["error"])
            metrics["STEP center"].append(math.dist(e["centroid"], r["occt"]["centroid"]))
        for n in ("24", "48", "128"):
            require(rec[n]["same"] and rec[n]["arcs"] == rec["direct"], n)
        metrics["raw rim"].append(check_curves(rec["direct"], r, True)[1])
    print("lines per import", kinds)
    require(sum(kinds.values()) == 96 and set(kinds) <= {0, 1}, kinds)
    for key, v in metrics.items():
        report(key, v)
        require(max(v) < {"STEP volume": 1e-6, "STEP center": 1e-5}.get(key, 1e-7), key)


def check(root):
    folder = root/"after"
    old = rows(root/"before", "boundary")
    require(old == rows(PRIOR, "boundary"), "baseline")
    repaired = {}
    for i, (a, b) in enumerate(zip(old, rows(folder, "boundary"), strict=True)):
        if a["nanometers"] >= -1.:
            require(a == b, i)
        else:
            require("error" in a and a["spec"] == b["spec"] and b["valid"] and "error" not in b, i)
            repaired[i] = b["spec"]
    base = rows(folder, "rails")
    random = rows(folder, "randomized_rails")
    require({r["index"]: r["spec"] for r in base} == repaired and len(repaired) == len(base) == 24, "primary")
    require(len(random) == 24, "random")
    for i, (a, b) in enumerate(zip(rows(root/"before", "randomized_rails"), random, strict=True)):
        require(a["index"] == b["index"] == i and a["spec"] == b["spec"] and "error" in a, i)
    motion(base, "rails")
    motion(random, "randomized_rails")
    for label, counts in (("multi", (24, 128)), ("resolved", (48, 24, 128))):
        trials = rows(folder, label)
        for r, (src, n) in zip(trials, product(base+random, counts), strict=True):
            require(r["segments"] == n and all(r[k] == src[k] for k in ("spec","sign","index","group")), label)
        motion(trials, label)
    exchange(folder)
    for name in ("near", "randomized"):
        require(rows(folder, name) == rows(PRIOR, name), name)
    controls(root)
    paired = [rows(root/key, "paired") for key in ("before", "after")]
    plan = set(product(range(10), range(54)))
    elapsed = defaultdict(list)
    for a, b in zip(*paired, strict=True):
        i, k = a["case"], a["iteration"]
        plan.remove((k, i))
        require((i, k) == (b["case"], b["iteration"]) and a["order"]+b["order"] == 1, i)
        require(("failure" in a) == (i < 24) and b["size"] > 0, i)
        if not k:
            continue
        if i < 24:
            elapsed["refusal"].append(a["elapsed"])
        for key in ("capture", "retained", "velocity", "replay"):
            if i >= 24:
                elapsed[key, "old"].append(a[key])
            elapsed[key, "new" if i >= 24 else "recovered"].append(b[key])
    require(not plan, "timings")
    for key, values in elapsed.items():
        print("ms", key, len(values), np.median(values), sorted(values)[int(.95*len(values))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    check(parser.parse_args().root)
