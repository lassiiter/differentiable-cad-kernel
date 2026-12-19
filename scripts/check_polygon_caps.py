"""Verify extrusion closure and layout independently of the analytical propagation gate."""

import argparse
from collections import Counter
import itertools
import json
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_polygon_extrusion import check as extrusion
from inspect_polygon_caps import controls
from profile_polygon_caps import summarize
from validate_opening_replay import valid
from validate_polygon_extrusion import cases, SEED
from verify_kernel_rechecks import verify


def load(path):
    return json.loads(path.read_text())


def native(path, mode, seed=SEED):
    data = load(path)
    extra = mode == "extra"
    reserved = mode in ("reserved", "confirmation")
    require(data["mode"] == mode and data["seed"] == (seed if reserved else None), path)
    expected = controls() if extra else cases(reserved, seed)
    checks = []
    for r, case in zip(data["rows"], expected, strict=True):
        require(all(r[k] == v for k, v in case.items()), path)
        count = 1+4*len(r["x"])
        require(len(r["checks"]) == count, path)
        for q in r["checks"]:
            ok = (not q["open"] and not q["legacy_open"] and q["same_buffers"] and q["min_area_mm2"] > 0
                  and q["volume_mm3"] > 0 and q["missing"] == 0 and q["constraints"] > 0)
            if extra:
                ok = ok and valid(q["capture"]) and q["volume_rel"] < 1e-5 and q["capture_rel"] < 1e-9
            require(q["ok"] == ok, (path, case["id"], q))
            checks.append(q)
        require(r["ok"] == all(q["ok"] for q in r["checks"]), path)
    require(len(checks) == (648 if extra else 1056), path)
    print(path, "pass", sum(q["ok"] for q in checks), "/", len(checks),
          "display open", sum(bool(q["open"]) for q in checks),
          "legacy open", sum(bool(q["legacy_open"]) for q in checks),
          "orientation errors", sum(q["min_area_mm2"] <= 0 for q in checks),
          "different buffers", sum(not q["same_buffers"] for q in checks))
    return all(q["ok"] for q in checks)


def compare(path, previous):
    extrusion(path)
    current = load(path)["rows"]
    old = load(previous)["rows"]
    edits = Counter()
    for before, after in zip(old, current, strict=True):
        require(before["x"] == after["x"], path)
        for a, b in zip(before["edits"], after["edits"], strict=True):
            require((a["parameter"], a["step"]) == (b["parameter"], b["step"]), path)
            edits[a["ok"], b["ok"]] += 1
    print(path, "old and new pass pairs", edits)
    require(not edits[True, False], path)


def geometry(d):
    for mode in ("dev", "extra", "reserved"):
        native(d/f"{mode}-before.json", mode)
        if mode != "reserved":
            for trial in ("chain", "front"):
                native(d/trial/f"{mode}.json", mode)
        require(native(d/f"{mode}.json", mode), mode)
    for prefix in ("", "independent-"):
        extrusion(d/(prefix+"before.json"))
    for trial in ("chain", "front"):
        compare(d/trial/"edits.json", d/"before.json")
    for file, previous in (("edits", "before"), ("independent", "independent-before")):
        path = d/(file+".json")
        compare(path, d/(previous+".json"))
        rows = load(path)["rows"]
        require(all(r["stable"] and r["geometry"] for r in rows), path)
        differences = [q for r in rows for q in r["differences"]]
        metrics = {k: [q[k] for q in differences] for k in differences[0] if k != "delta"}
        require(all(max(values) < 1e-6 for values in metrics.values()), path)
        print(file, "analytical gate", all(r["analytical"] and r["motion"] for r in rows), "motion median and maximum",
              {k: (median(values), max(values)) for k, values in metrics.items()})
        for k in ("position_mm", "normal"):
            values = [e["replay"][k] for r in rows for e in r["edits"]]
            print(file, k, median(values), max(values))
        for k in ("volume_rel", "center_mm"):
            print(file, k, max(r[key][k] for r in rows for key in ("step", "edited")))


def directions(d, filename="directions.json", seeds=(None, SEED)):
    report = load(d/filename)
    expected = ((r, seed) for seed in seeds for r in cases(seed is not None, seed or SEED))
    for row, (case, seed) in zip(report["rows"], expected, strict=True):
        require(row["ok"] and row["seed"] == seed and all(row[k] == v for k, v in case.items()), case)
        require(max(row["position_mm"], row["normal"]) < 1e-9, case)
        require(len(row["direction"]) == len(row["x"]) and
                abs(sum(v*v for v in row["direction"])-1) < 1e-12, case)
        for h, q in zip((1e-4, 1e-8, 1e-6), row["probes"], strict=True):
            require(q["probe"] == h and len(q["errors"]) == 4 and max(q["errors"].values()) < 1e-6, case)
        for h, q in zip((1e-5, 5e-6), row["mixed"], strict=True):
            require(q["h"] == h and len(q["errors"]) == 6 and max(q["errors"].values()) < 1e-6, case)
    for group in ("probes", "mixed"):
        for block in zip(*(r[group] for r in report["rows"]), strict=True):
            print(group, block[0].get("probe", block[0].get("h")),
                  {k: max(q["errors"][k] for q in block) for k in block[0]["errors"]})


def features(d):
    for name, n in (("features", 13), ("feature-seeds", 39)):
        rows = load(d/(name+".json"))["rows"]
        require(len(rows) == n and all(r.get("ok", True) and "error" not in r for r in rows), name)
        require(rows == load(d/(name+"-before.json"))["rows"], name)


def changed_controls(d):
    # Compare every evaluated field. Require the exact observed changes
    # in the two controls that failed historical equality checks.
    previous = Path(__file__).resolve().parents[1]/"docs/results"
    old = load(previous/"bore-rows/paired.json")["rows"]
    new = load(d/"paired-control.json")["rows"]
    require((old[3]["stock"], old[3]["tools"]) == ("cube", "SS"), "square tools")
    for level in ("24", "48"):
        a = old[3][level]
        require(a["gradient"][0] == 104.74999999999999 and a["gradient_rel"][0] == 7.771561172376096e-16, level)
        a["gradient"][0] = 12*10 - 3**2 - 2.5**2
        a["gradient_rel"][0] = 6.661338147750939e-16
    require(old == new, "unexpected paired opening change")

    old = load(previous/"paired-squares/native.json")["rows"]
    new = load(d/"native-control.json")["rows"]
    case = old[44]
    require((case["group"], case["index"], case["ok"]) == ("spacing", 10, True), "diagonal spacing")
    for row in case["result"]["rows"]:
        row["vertices"] += 1
        row["triangles"] += 2
    require(old == new, "unexpected ordinary square mesh change")


def cost(d):
    groups = [[load(d/f"{name}-{i}.json") for i in (1, 2, 3)] for name in ("before", "after")]
    paired = load(d/"paired.json")
    for group, key in zip(groups, ("old", "new")):
        print(key, "RSS MiB", [r["peak_rss_kib"]/1024 for r in group])
        for data in group:
            require(data["sha256"] == paired[key], key)
            for row, ident in zip(data["rows"], (14, 18, 20), strict=True):
                require(row["ok"] and row["x"] == list(cases(False))[ident]["x"] and row["id"] == ident, key)
    for i, stage in itertools.product(range(3), ("build_step", "capture", "replay", "normals", "velocity", "reverse")):
        samples = [[trial["rows"][i]["ms"][stage]["warm"] for trial in group] for group in groups]
        require(all(len(x) == 5 for x in itertools.chain(*samples)), stage)
        print(i, stage, *[sorted(map(median, group)) for group in samples])
    summarize(paired)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--geometry-only", action="store_true")
    args = parser.parse_args()
    geometry(args.directory)
    directions(args.directory)
    features(args.directory)
    if not args.geometry_only:
        changed_controls(args.directory)
        for name, count in (("web", 6), ("single", 4), ("squares", 4), ("mixed", 4), ("bores", 5)):
            path = args.directory/(name+".json")
            require(len(load(path)["rechecks"]) == count, name)
            verify(path)
        cost(args.directory)
    print("Closure and correspondence passed. See separate analytical gate by build.")
