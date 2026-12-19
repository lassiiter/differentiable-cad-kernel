"""Audit thin through-drill coverage without counting correspondence losses as passes."""

import argparse
from collections import Counter
import gzip
from itertools import product
import json
import math
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_cross_drill import smooth_volume
from check_cross_layout import check as prior
from probe_cross_drill_motion import analytical, slope, valid
from probe_cross_wall import cases


def tip_truncation(gap, angle, h):
    """Difference between the exact derivative and the exact two-point secant."""
    b = 5.-gap

    def half_chord(y):
        return math.sqrt((5.-y)*(5.+y))

    # Rationalize the secant to avoid differencing nearby roots.
    error = b*(2./(half_chord(b+h)+half_chord(b-h))-1./half_chord(b))
    t = math.radians(angle)
    return error*max(abs(math.cos(t)), abs(math.sin(t)))


def summarize(rows):
    def summary(label, values):
        a = sorted(values)
        if a:
            print(label, len(a), "median / p95 / max", median(a), a[int(.95*len(a))], a[-1])

    states = [(r["gap"], m) for r in rows for m in r["motions"]]
    summary("relative wall error", [abs((m["section"][-1]-m["section"][-2])/g-1.) for g, m in states])
    summary("slope", [m["slope_error"] for _, m in states])
    summary("analytic", [m["trim"]["velocity"] for _, m in states])
    for i in range(4):
        outcomes = Counter()
        residuals, velocities, extrapolated = [], [], []
        for gap, m in states:
            q = m["probes"][i]
            observed = q.get("fresh")
            outcomes["pass" if q["ok"] else "numeric" if observed else "no_pair"] += 1
            predicted = tip_truncation(gap, m["azimuth"], q["h"])
            if observed:
                velocities.append(observed["velocity"])
                residuals.append(abs(observed["velocity"]-predicted))
            if set(q.get("richardson", {})) == {"fresh", "frozen"}:
                extrapolated.append(max(max(k.values()) for k in q["richardson"].values()))
        print(q["h"], dict(outcomes))
        summary("fresh", velocities)
        summary("truncation residual", residuals)
        summary("Richardson", extrapolated)


def check(folder):
    prior(folder, wall=True)

    def load(name):
        plain = folder/f"{name}.json"
        if plain.exists():
            return json.loads(plain.read_bytes())
        return json.loads(gzip.decompress((folder/f"{name}.json.gz").read_bytes()))

    data = load("wall")
    control = load("slope")
    for key in ("revision", "extension"):
        require(data[key] == control[key], key)
    stats = Counter()
    for conf, row in zip(cases(), data["rows"], strict=True):
        require(conf.items() <= row.items(), conf)
        gap = conf["gap"]
        y = conf["side"]*(3.5-gap)
        require((row["offset"], row["radius"], row["spin"]) == (y, 1.5, 0.), conf)
        if gap == 0.:
            for key in ("direct", "24", "48"):
                require("uncertified surface-surface intersection" in row[key]["refusal"], conf)
                stats["contact_refusal"] += 1
            continue
        volume = smooth_volume(y, 1.5)
        require(abs(row["volume"]-volume) < 1e-9, conf)
        ref = row["occt"]
        stats["occt_ok"] += ref.get("ok", False)
        stats["occt_valid"] += ref.get("valid", False)
        for key in ("direct", "24", "48"):
            rec = row[key]
            require(rec["ok"] and rec["valid"] and rec["shared"] and
                    rec["sha256"] == row["direct"]["sha256"], conf)
            require(set(rec["kinds"]) == {"PLANE", "CYLINDER"} and rec["max_mm"] < 1e-6 and
                    abs(rec["volume"]/volume-1.) < 1e-8, conf)
            require(len(rec["trims"]) == rec["edges"] and all(
                e["support"] and all(d < 1e-6 for _, d in e["support"]) for e in rec["trims"]), conf)
            rings = rec["rings"]
            require(rings["ok"] and rings["max_mm"] < 1e-6 and set(rings["turns"]) == {"1", "-1"}
                    and all(abs(v-1) < 1e-8 for v in rings["turns"].values()), conf)
            if key != "direct":
                require(rec["analytic"] and rec["mesh_rel"] < .01, conf)
            stats["step"] += 1
        require(len(row["section"]) == 4 and all(
            abs(x-y0) < 1e-6 for x, y0 in zip(row["section"], (-5., 2.-gap, 5.-gap, 5.))), conf)
        for n, m in zip((24, 48), row["motions"], strict=True):
            require(m["offset"] == y and m["segments"] == n and m["direction"] == conf["direction"]
                    and m["azimuth"] == conf["azimuth"] and m["radius"] == 1.5, conf)
            ray = m["section"]
            require(len(ray) == 4 and ray[-1] > ray[-2] and abs(ray[-2]-(5.-gap)) < 1e-6, conf)
            require(abs((ray[-1]-ray[-2])/gap-1.) < .02, conf)
            require(valid(m["mesh"]) and analytical(m["seeding"]) and m["adjoint"] < 1e-6, conf)
            ref = slope(y, 1.5)
            require(abs(m["slope"]/ref-1.) < .01 and max(abs(v-ref) for v in m["volume_fd"]) < 1e-6, conf)
            trim = m["trim"]
            require(max(trim["stock"], trim["drill"]) < 1e-9 and
                    max(trim["velocity"], trim["phase"]) < 1e-6, conf)
            stats["motions"] += 1
            for h, q in zip((5e-6, 1e-6, 5e-7, 2.5e-7), m["probes"], strict=True):
                require(q["h"] == h and [e["sign"] for e in q["ends"]] == [1, -1], conf)
                for e in q["ends"]:
                    require(valid(e["mesh"]), (conf, h))
                    if gap > .0001 or h <= 5e-7:
                        require(e["layout"] and e["signature"], (conf, h))
                    if "error" in e:
                        require(not e["signature"] and "TopologyChangedError" in e["error"], conf)
                        stats["topology"] += 1
                        continue
                    require(e["signature"] and valid(e["replay"]), (conf, h))
                    if e["layout"]:
                        require(max(e["position"], e["normal"]) < 1e-7, conf)
                    else:
                        stats["layout"] += 1
                if h >= 1e-6:
                    stats["central_pass" if q["ok"] else "central_miss"] += 1
                if q["ok"]:
                    require(max(q["fresh"].values()) < 1e-6 and max(q["frozen"].values()) < 1e-6
                            and q["fixed_angle_error"] < 1e-6, conf)
            last = m["probes"][-1].get("richardson", {})
            if all(k in last and max(last[k].values()) < 1e-6 for k in ("fresh", "frozen")):
                stats["extrapolated"] += 1
            else:
                stats["extrapolation_miss"] += 1
    require(stats["motions"] == stats["extrapolated"] == 120, stats)
    require(stats["central_pass"] >= 72 and stats["layout"] + stats["topology"] <= 40, stats)
    print("thin walls", dict(stats))
    summarize(data["rows"])

    scaled = load("scaled")
    for key in ("revision", "extension"):
        require(scaled[key] == data[key], key)
    passed = 0
    for conf, r in zip(product((.25, .5, 2., 4.), (1, -1), (1, -1)), scaled["rows"], strict=True):
        require(conf == (r["scale"], r["direction"], r["side"]) and r["offset_magnitude"] == 3.4999, conf)
        step = r["step"]
        require(step["ok"] and step["valid"] and step["shared"] and step["volume_rel"] < 1e-8 and
                step["max_mm"] < 1e-6 and step["curves"].get("BSPLINE") == 14, conf)
        require(valid(r["mesh"]) and analytical(r["seeding"]) and
                max(r["mesh_error"], r["slope_error"]) < .01, conf)
        ray = r["section"]  # coordinates divided by the scale factor
        require(len(ray) == 4 and abs((ray[-1]-ray[-2])/1e-4-1.) < .02, conf)
        require([q["h"] for q in r["probes"]] == [v*conf[0] for v in (1e-6, 5e-6)], conf)
        passed += sum(q["ok"] for q in r["probes"])
    print("scaled thin-wall imports", len(scaled["rows"]), "raw stencils passed", passed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
