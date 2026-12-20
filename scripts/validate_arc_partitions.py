"""Check openings that remove a sketch junction and whole circular arcs."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from validate_lower_arcs import arc_errors, check_step, corpus, derivatives, error, read, require, slots


PRIOR = Path(__file__).resolve().parents[1]/"docs/results/lower-arcs/after"


def contact(row):
    return row["group"] == "junction" and row["source"] == 0.


def verify_base(r):
    i = r["index"]
    require(r["valid"] and slots.valid(r["mesh"]), i)
    require(r["seeds"]["boolean_provenance_steps"] == 2, i)
    require(r["seeds"]["local_probe_steps"] == r["seeds"]["full_fallback_params"] == 0, i)
    check_step(r, r["volume"])
    require(abs(r["moments"][0]/r["volume"]-1.) < 1e-9, i)
    require(error(r["gradient"], np.array(r["expected"])) < 1e-7, i)
    require(max(r["distance"]) < 1e-8, i)
    require(error(r["forward"], np.array(r["rates"])) < 1e-7, i)
    require(len(r["edits"]) == 12, i)
    worst = max(e for path in ("direct", "retained") for e in arc_errors(r, path))
    require(worst < 1e-8, i)
    return worst


def junction(row, outcomes):
    # A junction can move through the wall while both physical endpoints
    # stay smooth. Match those points geometrically on each fresh edit.
    i = row["index"]
    for lo, hi in zip(row["edits"][::2], row["edits"][1::2], strict=True):
        j, step = hi["j"], hi["step"]
        require(lo["j"] == j and lo["step"] == -step, i)
        for e in (lo, hi):
            require(e["valid"] and max(e["distance"]) < 1e-8, i)
            if not e["signature"]:
                require(not e["layout"] and "TopologyChangedError" in e["frozen_error"], i)
                outcomes["changed topology"] += 1
            else:
                require(error(e["frozen"], np.array(e["fresh"])) < 1e-8, i)
                outcomes["same layout" if e["layout"] else "reindexed"] += 1
        fd = (np.array(hi["fresh"])-lo["fresh"])/(2*step)
        dv = (hi["volume"]-lo["volume"])/(2*step)
        require(error(fd, np.array(row["rates"][j])) < 1e-6, i)
        require(error(dv, np.array(row["expected"][j])) < 1e-6, i)


def studies(root):
    trial, stable = root/"after", root/"stable"
    rows = read(stable, "partition")["rows"]
    many = read(stable, "many")["rows"]
    original = read(PRIOR, "extra")["rows"]
    require(Counter(r["group"] for r in rows) == {"extra": 24, "random": 32, "junction": 30}, "coverage")
    require(len(many) == 24, "multi-arc coverage")
    require([r["spec"] for r in rows[:24]] == [r["spec"] for r in original
            if r["offset"] < 0. and r["spec"]["angle"] <= -37.], "original inputs")
    for a, b in zip(rows[::2], rows[1::2], strict=True):
        require(not a["spec"]["reverse"] and b["spec"] == dict(a["spec"], reverse=True), a["index"])
    errors, changes = defaultdict(list), Counter()
    for name, data in (("partition", rows), ("many", many)):
        old, interim = (read(d, name)["rows"] for d in (root/"before", trial))
        counts = Counter()
        for i, (x, y, z) in enumerate(zip(old, interim, data, strict=True)):
            require(i == x["index"] == y["index"] == z["index"], i)
            require(x["spec"] == y["spec"] == z["spec"], i)
            if "forward" not in x:
                counts["refused" if not x.get("valid") else "lost motion"] += 1
            else:
                counts["available"] += 1
            errors["arc"].append(verify_base(z))
            if name == "partition":
                require(y == z, i)
                if contact(z):
                    junction(z, changes)
                    continue
            derivatives(z, errors)
        print(name, "prior", counts)
        if name == "partition":
            require(counts == {"available": 57, "refused": 21, "lost motion": 8}, counts)
            require([r["source"] for r in old[:24] if not r.get("valid")] == [21, 27, 87], name)
        else:
            require(counts == {"available": 18, "refused": 6}, counts)
            failures = [e for r in interim for e in r["edits"] if not e["layout"]]
            require(len(failures) == 22 and all("frozen_error" in e for e in failures), name)
            require(sum(not e["signature"] for e in failures) == 16, "trial transitions")
            require(sum(a != b for a, b in zip(interim, data, strict=True)) == 8, "integer counts")
            print("trial changed layouts", len(failures), "signature changes",
                  sum(not e["signature"] for e in failures))
    print("junction edits", changes)
    require(changes == {"changed topology": 26, "same layout": 42, "reindexed": 4}, changes)
    for name, values in errors.items():
        limit = 1e-6 if name.startswith("fd_") else 1e-8 if name in ("normal", "arc") else 1e-7
        print(name, len(values), "median, p95, max", *np.quantile(values, [.5, .95, 1.]))
        require(max(values) < limit, name)
    return rows


def axes(root, rows):
    for phase in ("before", "stable"):
        trials = read(root/phase, "axis_partition")["rows"]
        for exact in (False, True):
            counts, errors = Counter(), defaultdict(list)
            for base, r in zip(rows, trials, strict=True):
                require(r["index"] == base["index"] and r["spec"] == base["spec"], r["index"])
                if contact(base) != exact:
                    continue
                if "error" in r:
                    require(phase == "before", r["index"])
                    counts["refused"] += 1
                    continue
                require([e["j"] for e in r["edits"]] == list(range(8)), r["index"])
                require(r["seeds"]["local_probe_steps"] == r["seeds"]["full_fallback_params"] == 0, r["index"])
                for e in r["edits"]:
                    if e["layout"]:
                        counts["stable"] += 1
                    elif "frozen" in e:
                        counts["reindexed"] += 1
                    else:
                        require("TopologyChangedError" in e["error"], r["index"])
                        counts["transition"] += 1
                    for path in ("frozen", "fresh"):
                        if (path == "fresh" and not e["layout"]) or (path == "frozen" and "error" in e):
                            continue
                        for k in ("worst", "normal"):
                            value = e[path][k]
                            require(value < 1e-6, (r["index"], e["j"], path, k))
                            errors[path+"_"+k].append(value)
            print(phase, "contact" if exact else "smooth", counts, {k: max(v) for k, v in errors.items()})
            if exact:
                require(counts == {"stable": 33, "reindexed": 9, "transition": 6}, counts)
            elif phase == "stable":
                require(counts == {"stable": 640}, counts)
            else:
                require(counts == {"stable": 334, "reindexed": 74, "refused": 29}, counts)


def regression(root):
    # Previous measurements are committed in the round 114 archive.
    # Require exact row equality outside the affected inputs before
    # crediting the existing moment, trim, contact and whole-mesh gates.
    final = root/"stable"
    for name in ("adjacent", "adjfull", "adjself", "axes", "centers", "chord", "contact",
                 "cutcenters", "cutfull", "cutoff", "cutself", "disk", "edges", "endpoint",
                 "extended", "finer", "full", "integrals", "lower", "lower_full", "lower_motion",
                 "moments", "more", "motion", "motion110", "motion111", "nearby", "new",
                 "normals", "ops", "planar110", "planar111", "planes", "pose", "posed",
                 "precise", "repairs", "rims112", "scale", "singular", "spans", "stations",
                 "step108", "step112", "strips", "threshold", "tips"):
        require(read(final, name)["rows"] == read(PRIOR, name)["rows"], name)
    old, new = (read(d, "extra")["rows"] for d in (PRIOR, final))
    changed = {i for i, (a, b) in enumerate(zip(old, new, strict=True)) if a != b}
    require(changed == {r["source"] for r in read(final, "partition")["rows"][:24]}, changed)
    corpus(root, previous=PRIOR, build="stable", captures=654, passes=466)
    edits = [e for k in ("motion108", "motion109", "motion110", "motion111")
             for r in read(final, k)["rows"] if r["offset"] == 0. for e in r["edits"]]
    require(len(edits) == 840 and all("volume" in e for e in edits), "one-sided builds")


def layout(folder):
    rows = []
    for key in ("motion108", "motion109", "motion110", "motion111"):
        for r in read(folder, key)["rows"]:
            if r["offset"] == 0.:
                continue
            changes = [e for e in r["edits"] if not e["layout"]]
            if changes:
                require(r["offset"] > 0., r["index"])
                rows.append((r["group"], r["index"], r["offset"]*r["spec"]["scale"], changes))
    events = Counter("signature" if not e["signature"] else "rejected" if "frozen_error" in e
                     else "layout" for *_, edits in rows for e in edits)
    require(len(rows) == 22 and events == {"signature": 42, "layout": 30, "rejected": 16}, events)
    print("layout changes", events, "offset range", min(r[2] for r in rows), max(r[2] for r in rows))
    print("failures", [(k, i) for k, i, _, _ in rows])


def check(root):
    axes(root, studies(root))
    regression(root)
    layout(root/"stable")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
