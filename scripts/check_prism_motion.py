"""Verify the line-extrusion motion study and inventory the separate sliding failure."""

import argparse
from pathlib import Path
from statistics import median

from check_bore_study import require
from check_polygon_caps import cost, directions, native, load
from check_polygon_extrusion import check
from probe_prism_slide import OFFSETS
from validate_opening_replay import valid
from validate_polygon_extrusion import CONFIRMATION, SEED
from validate_prism_stations import cases, passed
from verify_kernel_rechecks import verify

PREVIOUS = Path(__file__).resolve().parents[1]/"docs/results/polygon-caps"


def no_probes(stats):
    return stats["local_probe_steps"] == stats["full_fallback_params"] == 0


def polygons(d):
    groups = (("edits", None), ("independent", SEED), ("confirmation", CONFIRMATION))
    rows = []
    for name, seed in groups:
        path = d/(name+".json")
        previous = d/"confirmation-before.json" if seed == CONFIRMATION else PREVIOUS/path.name
        before, after = load(previous), load(path)
        require(before["seed"] == after["seed"] == seed, name)
        check(previous, seed)
        require(check(path, seed), name)
        for a, b in zip(before["rows"], after["rows"], strict=True):
            # All signed edits and both STEP imports must be unchanged.
            fields = set(a) | set(b)
            for key in fields - {"probes", "differences", "motion", "analytical", "ok"}:
                require(a[key] == b[key], (name, b["id"], key))
            require(all(q["gradient"] == b["probes"][0]["gradient"] for q in b["probes"]), name)
        rows.extend(after["rows"])
    for k in ("grad_abs", "volume_abs"):
        values = [q[k] for r in rows for q in r["probes"]]
        print(k, "median and max", median(values), max(values))
    for k in rows[0]["differences"][0]:
        if k != "delta":
            values = [q[k] for r in rows for q in r["differences"]]
            print(k, "median and max", median(values), max(values))
    for file, seeds in (("directions.json", (None, SEED)), ("confirmation-directions.json", (CONFIRMATION,))):
        directions(d, file, seeds)
        for row in load(d/file)["rows"]:
            for q in row["probes"]:
                require(no_probes(q["seeding"]) and q["errors"]["adjoint"] < 1e-9, (file, row["id"]))
    for mode in ("dev", "reserved", "extra", "confirmation"):
        path = d/(mode+"-native.json")
        require(native(path, mode, CONFIRMATION if mode == "confirmation" else SEED), mode)
        if mode != "confirmation":
            require(load(path)["rows"] == load(PREVIOUS/(mode+".json"))["rows"], mode)


def controls(d):
    for name in ("features", "audit-failures", "paired-control", "native-control"):
        path = name+".json"
        require(load(d/path)["rows"] == load(PREVIOUS/path)["rows"], name)
    rows = load(d/"feature-seeds.json")["rows"]
    reference = load(PREVIOUS/"feature-seeds.json")["rows"]
    require(len(rows) == 39 and rows[3:] == reference[3:], "feature regressions")
    for h, q in zip((1e-4, 1e-6, 1e-8), rows[:3], strict=True):
        require(q["feature"] == "extrude" and q["h"] == h and no_probes(q["seeding"])
                and abs(q["gradient_mm2"]-612) < 1e-6, h)
    for name in ("bores", "squares", "single", "mixed", "web"):
        path = name+".json"
        old, new = [load(folder/path)["rechecks"] for folder in (PREVIOUS, d)]
        require(set(old) == set(new), name)
        for key in old:
            require(old[key]["source_sha256"] == new[key]["source_sha256"], (name, key))
        verify(d/path)


def slide(d):
    for name in ("slide-before", "slide"):
        rows = load(d/(name+".json"))["rows"]
        for y, r in zip(OFFSETS, rows, strict=True):
            require(r["offset_mm"] == y and valid(r["base"]), y)
            for h, q in zip((1e-5, 5e-6), r["edits"], strict=True):
                require(q["h"] == h and max(q["fresh"], q["frozen"]) < 1e-6, y)
            require(r["adjoint_error"] < 1e-9, y)
            require(r["ok"] == (max(abs(r["gradient"]-1), r["velocity_error"]) < 1e-6), y)
        print(name, "sliding failures (mm)", [q["offset_mm"] for q in rows if not q["ok"]])

    stations = load(d/"stations.json")["rows"]
    for case, r in zip(cases(), stations, strict=True):
        require(all(r[k] == v for k, v in case.items()) and passed(r) == r["ok"], case)
        require(all(max(q["fresh"], q["frozen"]) < 1e-6 for q in r["edits"]), case)
    print("sliding variants", sum(r["ok"] for r in stations), "/", len(stations))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--motion-only", action="store_true")
    args = parser.parse_args()
    polygons(args.directory)
    slide(args.directory)
    if not args.motion_only:
        controls(args.directory)
        cost(args.directory)
    print("Prism motion gates passed. Sliding station results are reported separately.")
