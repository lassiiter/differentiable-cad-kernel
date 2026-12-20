"""Replay transverse chord crossings, opposite arc endpoints and full-mesh edits."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from test_short_step_rims import check_rim
from validate_arc_partitions import layout
from validate_cylinder_fans import centers, posed
from validate_lower_arcs import (
    check_step, corpus, derivatives, error, moments, read, require, slots, trims,
)


PRIOR = Path(__file__).resolve().parents[1]/"docs/results/arc-partitions/stable"


def rows(folder, name):
    return read(folder, name)["rows"]


def wall(root):
    layout(PRIOR)
    cases = [(x["group"], x["index"], x["spec"]) for n in range(108, 112)
             for x in rows(PRIOR, f"motion{n}") if x["offset"] and any(not e["layout"] for e in x["edits"])]
    before, after = (rows(root/k, "wall") for k in ("before", "after"))
    require(len(after) == 70 and cases == [(x["group"], x["source"], x["spec"]) for x in after[:22]], "inputs")
    for a, b in zip(after[22::2], after[23::2], strict=True):
        require(a["group"] == b["group"] == "random" and not a["spec"]["reverse"], a["index"])
        require(b["spec"] == dict(a["spec"], reverse=True), a["index"])
    edits = [e for x in before[:22] for e in x["edits"] if not e["layout"]]
    require(len(edits) == 88 and sum(not e["signature"] for e in edits) == 42, "original probe")
    require(sum("frozen_error" in e for e in edits) == 58, "original replay")
    require([x["index"] for x in before if "moment_error" in x] == [36], "baseline moments")
    errors = defaultdict(list)
    for i, (x, r) in enumerate(zip(before, after, strict=True)):
        require(i == x["index"] == r["index"] and x["spec"] == r["spec"], i)
        for q in (x, r):
            require(q["valid"] and slots.valid(q["mesh"]), i)
            if i < 22:
                require(all(e["size"] == q["size"] and min(e["continuation"]) > 1e-8 for e in q["edits"]), i)
        require(min(r["continuation"]) > 1e-8 and r["length"] > 0., i)
        check_step(r, r["volume"])
        for path in ("direct", "retained"):
            check_rim(r[path+"_arcs"], r["spec"])
        require(r["seeds"]["local_probe_steps"] == r["seeds"]["full_fallback_params"] == 0, i)
        require(abs(r["moments"][0]/r["volume"]-1.) < 1e-9, i)
        errors["gradient"].append(error(r["gradient"], np.array(r["expected"])))
        derivatives(r, errors, upper=True)
    for name, values in errors.items():
        limit = 1e-6 if name.startswith("fd_") else 1e-8 if name == "normal" else 1e-7
        print(name, len(values), "median, p95, max", *np.quantile(values, [.5, .95, 1.]))
        require(max(values) < limit, name)
    for key, data in (("before", before), ("after", after)):
        print(key, "vertices, triangles, normals median", np.median([r["size"] for r in data], axis=0),
              "max mesh volume error", max(abs(r["mesh"]["signed_mm3"]/r["volume"]-1.) for r in data))
        counts, rates = Counter(), defaultdict(list)
        for q, r in zip(data, rows(root/key, "axis_wall"), strict=True):
            require(q["index"] == r["index"] and q["spec"] == r["spec"], q["index"])
            require([e["j"] for e in r["edits"]] == list(range(8)), r["index"])
            require(r["seeds"]["local_probe_steps"] == r["seeds"]["full_fallback_params"] == 0, r["index"])
            for e in r["edits"]:
                counts["stable" if e["layout"] else "refused" if "error" in e else "reindexed"] += 1
                if key == "after":
                    for mode in ("fresh", "frozen"):
                        for name in ("worst", "normal"):
                            rates[mode+"_"+name].append(e[mode][name])
        print(key, "mesh columns", counts, {k: max(v) for k, v in rates.items()})
        require(counts == ({"stable": 424, "reindexed": 102, "refused": 34} if key == "before"
                           else {"stable": 560}), counts)
        for values in rates.values():
            require(max(values) < 1e-6, key)


def regression(root):
    folder = root/"after"
    corpus(root, previous=PRIOR, captures=654, chord_wall=True)
    moments(root, previous=PRIOR)
    trims(folder)
    posed(folder, complete=True)
    fans = {(r["group"], r["index"]) for name in ("centers", "cutcenters")
            for r in rows(PRIOR, name) if r["fans"]}
    fans.update(("more", i) for i in range(78, 84))
    fans.update(("cutoff", i) for i in [*range(40, 52), *range(74, 88)])
    centers(folder, fans, complete=True)
    for name, count in (("planes", 170), ("normals", 74), ("planar110", 96), ("planar111", 96)):
        records = rows(folder, name)
        require(len(records) == count, name)
        for old, r in zip(rows(PRIOR, name), records, strict=True):
            require(r["spec"] == old["spec"] and r["target"] == old["target"], name)
            target = np.array(r["target"])
            require(len(set(r["loc"])) == 6 and error(r["actual"], target) < 1e-8, name)
            require(max(map(abs, r["reverse"])) < 1e-7, name)
            require([e["j"] for e in r["edits"]] == [0, 0, 1, 1], name)
            for e in r["edits"]:
                require(e["layout"] and max(error(e[k], target) for k in ("fresh", "frozen")) < 1e-8, name)
    for name in ("axes", "contact", "disk", "edges", "endpoint", "extended", "finer", "integrals",
                 "lower", "lower_full", "lower_motion", "moments", "motion", "nearby", "new", "ops",
                 "pose", "precise", "repairs", "scale", "singular", "strips", "tips",
                 "partition", "axis_partition", "many"):
        require(rows(folder, name) == rows(PRIOR, name), name)
    print("prior moment, support, contact and arc controls reproduced")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    wall(args.folder)
    regression(args.folder)
