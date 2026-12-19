"""Require fresh mesh identity and material replay across small radius changes."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

from check_bore_study import require
from check_cross_wall import check as prior, tip_truncation
from probe_cross_drill_motion import analytical, slope, valid
from validate_cross_correspondence import cases, transitions


def check(folder, placements=False, diagonals=False):
    prior(folder)

    def load(name):
        p = folder/f"{name}.json"
        if p.exists():
            return json.loads(p.read_bytes())
        return json.loads(gzip.decompress((folder/f"{name}.json.gz").read_bytes()))

    data = load("wall")
    scaled, extra, nearby = map(load, ("scaled", "weighted", "neighbors"))
    for group in (scaled, extra, nearby):
        for k in ("revision", "extension"):
            require(group[k] == data[k], k)

    def correspondence(e, label):
        require("error" not in e and e["layout"] and e["signature"], (label, e))
        require(valid(e["mesh"]) and valid(e["replay"]), label)
        require(max(e["position"], e["normal"]) < 1e-7, label)

    def motion(row, gap, k):
        residual = 0.
        for h, q in zip((5e-6, 1e-6, 5e-7, 2.5e-7), row["probes"], strict=True):
            require(q["h"] == h*k and [e["sign"] for e in q["ends"]] == [1, -1], row["offset"])
            for e in q["ends"]:
                correspondence(e, (row["offset"], k, h))
            predicted = tip_truncation(gap, row["azimuth"], h)
            for key in ("fresh", "frozen"):
                residual = max(residual, abs(q[key]["velocity"]-predicted))
        final = row["probes"][-1]["richardson"]
        for key in ("fresh", "frozen"):
            require(set(final[key]) == {"position", "normal", "velocity"}, key)
            require(max(final[key].values()) < 1e-6, final)
        return residual

    wall = [motion(m, r["gap"], 1.) for r in data["rows"] for m in r["motions"]]
    require(len(wall) == 120, "wall states")
    print("signed wall edits", 8*len(wall), "worst secant residual", max(wall))

    residuals = []
    for conf, r, m in zip(cases(False), scaled["rows"], extra["rows"], strict=True):
        require(conf.items() <= m.items() and "error" not in m, conf)
        k, y = conf["scale"], conf["side"]*3.4999
        require(m["offset"] == y and m["radius"] == 1.5 and m["segments"] == 48, conf)
        require(m["mesh"] == r["mesh"] and valid(m["mesh"]) and analytical(m["seeding"]), conf)
        require(m["section"] == r["section"] and m["adjoint"] < 1e-6, conf)
        ref = slope(y, 1.5)*k*k
        require(abs(m["slope"]/ref-1.) < .01 and
                all(abs(v-ref)/k**2 < 1e-6 for v in m["volume_fd"]), conf)
        trim = m["trim"]
        require(max(trim["drill"], trim["stock"]) < 1e-9 and
                max(trim["velocity"], trim["phase"]) < 1e-6, conf)
        for q, paired in zip(r["probes"], reversed(m["probes"][:2]), strict=True):
            require(len(q["ends"]) == 2 and q["h"] == paired["h"], conf)
            for e in q["ends"]:
                correspondence(e, conf)
            require(q["errors"] == [paired[key]["velocity"] for key in ("fresh", "frozen")], conf)
        residuals.append(motion(m, conf["gap"], k))
    print("scaled signed edits", 4*len(residuals), "weighted signed edits", 8*len(residuals),
          "worst secant residual", max(residuals))

    counts = Counter()
    for conf, m in zip(cases(True), nearby["rows"], strict=True):
        require(conf.items() <= m.items(), conf)
        if "error" in m:
            counts["refusals"] += 1
            continue
        counts["built"] += 1
        for q in m["probes"]:
            for e in q["ends"]:
                if "error" in e:
                    sampling = ("TopologyChangedError" in e["error"] and not e["signature"]
                                and valid(e["mesh"]) and e["mesh"]["vertices"] != m["mesh"]["vertices"])
                    counts["sampling" if sampling else "other_error"] += 1
                elif not e["layout"]:
                    counts["layout"] += 1
                else:
                    correspondence(e, conf)
                    counts["compatible"] += 1
    require(counts["built"] == 24 and counts["compatible"] >= 186, counts)
    require(counts["compatible"] + counts["sampling"] == 192, counts)
    print("neighbor diagnostics", dict(counts))

    if placements or diagonals:
        from screen_cross_clearance import cases as angles, evaluate, SEED, RESERVED

        boundary = load("transitions")
        require(all(boundary[k] == data[k] for k in ("revision", "extension")), "transition build")
        switches = Counter()
        for conf, m in zip(transitions(), boundary["rows"], strict=True):
            require(conf.items() <= m.items() and valid(m["mesh"]) and analytical(m["seeding"]), conf)
            require(m["slope_error"] < .01 and m["trim"]["velocity"] < 1e-6, conf)
            require(max(m["probes"][-1]["richardson"]["frozen"].values()) < 1e-6, conf)
            if diagonals:
                motion(m, conf["gap"], 1.)
                require(m["adjoint"] < 1e-6 and m["target"] == slope(3.5-conf["gap"], 1.5), conf)
                require(abs(m["slope"]/m["target"]-1.) < .01, conf)
            for h, q in zip((5e-6, 1e-6, 5e-7, 2.5e-7), m["probes"], strict=True):
                require(q["h"] == h and [e["sign"] for e in q["ends"]] == [1, -1], conf)
                for e in q["ends"]:
                    require(e["signature"] and valid(e["mesh"]) and valid(e["replay"]), conf)
                    if e["layout"]:
                        correspondence(e, conf)
                        switches["same"] += 1
                    else:
                        require(not q["ok"] and "fresh" not in q, conf)
                        switches["changed"] += 1
        if diagonals:
            require(switches == {"same": 96}, switches)
        print("diagonal boundaries", dict(switches))

        before, initial, after, outliers = map(load, ("baseline", "initial-placement", "placement", "outliers"))
        confirmation = load("confirmation")
        require(confirmation["seed"] == RESERVED, RESERVED)
        require(all(confirmation[k] == data[k] for k in ("revision", "extension")), RESERVED)
        outcomes = Counter()
        for conf, row in zip(angles(RESERVED), confirmation["rows"], strict=True):
            require(conf.items() <= row.items() and row["outcome"] == evaluate(row), conf)
            require(row["target"] == slope(conf["side"]*(3.5-conf["gap"]), 1.5), conf)
            outcomes[row["outcome"]] += 1
        require(outcomes["pass"] == 128, outcomes)
        print("independent placements", dict(outcomes))
        require(outliers["source"] == initial["revision"], "outlier origin")
        for group in (after, outliers):
            for k in ("revision", "extension"):
                require(group[k] == data[k], k)
        require(before["seed"] == initial["seed"] == after["seed"] == SEED, SEED)
        changes, misses = Counter(), {}
        for i, (conf, old, trial, new) in enumerate(zip(
                angles(), before["rows"], initial["rows"], after["rows"], strict=True)):
            target = slope(conf["side"]*(3.5-conf["gap"]), 1.5)
            for item in (old, trial, new):
                require(conf.items() <= item.items() and item["target"] == target, i)
                require(item["outcome"] == evaluate(item), i)
            require(valid(new["mesh"]) and new["outcome"] == "pass", i)
            changes[old["outcome"], trial["outcome"], new["outcome"]] += 1
            if trial["outcome"] == "slope":
                misses[i] = conf
        print("placement changes", dict(changes))
        require(list(misses) == [61, 96], misses)
        for (i, conf), row in zip(misses.items(), outliers["rows"], strict=True):
            require(row["case"] == i and conf.items() <= row.items(), i)
            for label in ("direct", "24", "48"):
                step = row[label]
                require(step["ok"] and step["shared"] and step["rings"]["ok"]
                        and step["volume_rel"] < 1e-8 and step["max_mm"] < 1e-6, i)
            for n, m in zip((24, 48), row["motions"], strict=True):
                require(m["segments"] == n and m["slope_error"] < .01, i)
                require(valid(m["mesh"]) and analytical(m["seeding"]), i)
                require(m["trim"]["velocity"] < 1e-6 and m["adjoint"] < 1e-6, i)
                motion(m, conf["gap"], 1.)
                flux = m["flux"]
                require(set(flux) == {"stock", "caps", "drill"} and
                        sum(f["count"] for f in flux.values()) == m["mesh"]["triangles"], i)
                require(abs(sum(f["rate"] for f in flux.values())-m["slope"]) < 1e-9, i)
                for q in m["probes"]:
                    for key in ("mesh", "replay"):
                        a, b = (e[key]["signed_mm3"] for e in q["ends"])
                        rate = (a-b)/(2*q["h"])
                        require(rate == q[key+"_slope"] and abs(rate-m["slope"]) < 1e-6, i)
                require(max(abs(x-m["target"]) for x in m["volume_fd"]) < 1e-6, i)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--placements", action="store_true")
    parser.add_argument("--diagonals", action="store_true",
                        help="also require all 96 transition layouts and 12 fresh extrapolations")
    args = parser.parse_args()
    check(args.folder, args.placements, args.diagonals)
