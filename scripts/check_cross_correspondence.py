"""Require fresh mesh identity and material replay across small radius changes."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

from check_bore_study import require
from check_cross_wall import check as prior, tip_truncation
from probe_cross_drill_motion import analytical, slope, valid
from validate_cross_correspondence import cases


def check(folder):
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
                    counts["sampling" if e.get("mesh", {}).get("vertices") != m["mesh"]["vertices"]
                           else "other_error"] += 1
                elif not e["layout"]:
                    counts["layout"] += 1
                else:
                    correspondence(e, conf)
                    counts["compatible"] += 1
    print("neighbor diagnostics", dict(counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
