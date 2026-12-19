"""Check the ordinary and captured array meshes, with or without motion records."""

import argparse
import itertools
from pathlib import Path
from statistics import median

from check_bore_arrays import cost, history, motion as array_motion, native, static, step
from check_bore_study import require
from check_divider import load
from check_three_bore_base import matches
from probe_bore_arrays import cases as arrays_screen
from probe_array_rows import cases as three_pairs, ordinary
from validate_array_spacing import cases, check_mesh, REFUSAL, SEED
from validate_bore_arrays import analytical, parameters, RESOLUTIONS, STEPS
from validate_opening_replay import valid


def sample(folder, name):
    report = load(folder/(name+".json"))
    reserved = "reserved" in name
    initial = "before" in name
    require(report["seed"] == (SEED if reserved else None), name)
    require(report["motion"] == (name != "reserved-before"), name)
    paired = oriented = captured = rounded = probes = edits = switches = 0
    cosines, errors, replay = [], [], []
    for i, (r, case) in enumerate(zip(report["rows"], cases(reserved), strict=True)):
        require(matches(r, case) and step(r["step"], 4), (name, i))
        require(check_mesh(r) == r["mesh_ok"], (name, i))
        for n, mesh in zip(RESOLUTIONS, r["result"]["rows"], strict=True):
            label = (name, i, n)
            tiny = initial and case["gap"] == .00002
            inverted = initial and not reserved and i == 10
            require(mesh["segments"] == n and mesh["faces"] == 10 and mesh["complete"]
                    and mesh["same_buffers"] and mesh["min_area_mm2"] > 0 and not mesh["disagree"], label)
            require(mesh["paired"] != tiny and (mesh["min_cos"] > 0) != inverted, label)
            require((mesh["shared"] == 4*(384+n)) != tiny, label)
            paired += mesh["paired"]
            oriented += mesh["min_cos"] > 0
            cosines.append(mesh["min_cos"])
            q = r[str(n)]
            expected = case["gap"] >= .5 or (case["gap"] == .2 and case["shift"] == 0 and n == 48)
            if not expected:
                require(q["refused"] and REFUSAL in q["error"] and REFUSAL in mesh["capture_error"], label)
                continue
            require(q["ok"] and valid(q) and analytical(q["seeding"]) and q["volume_rel"] < .01, label)
            require(valid(q["rounded"]) != inverted, label)
            captured += 1
            rounded += valid(q["rounded"])
            if not report["motion"]:
                continue
            motion = q["motion"]
            require(valid(motion["base"]) and analytical(motion["seeding"]), label)
            expected_probes = itertools.product(parameters(r["order"]), STEPS)
            for test, (param, h) in zip(motion["probes"], expected_probes, strict=True):
                require((test["parameter"], test["h"]) == (param, h), label)
                for end, sign in zip(test["ends"], (1, -1), strict=True):
                    require(end["sign"] == sign and end["signature"] and valid(end["mesh"])
                            and valid(end["replay"]), label)
                    edits += 1
                    switches += not end["same_layout"]
                    replay.append(max(end["position_mm"], end["normal"]))
                    require(end["same_layout"] and end["ok"] and replay[-1] < 1e-7, label)
                require(test["ok"] and len(test["errors"]) == 7, label)
                errors.append(max(test["errors"].values()))
                require(errors[-1] < 1e-6, label)
                probes += 1
        require(r["ok"] == r["mesh_ok"], (name, i))
    print(name, "paired", paired, "oriented", oriented, "minimum cosine", min(cosines),
          "captures", captured, "rounded", rounded, "edits", edits, "switches", switches,
          "probes", probes, "max derivative error", max(errors, default=None),
          "worst replay", max(replay, default=None))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    suite = load(args.folder/"suites.json")
    for name in ("before", "reserved-before", "after", "reserved"):
        data = sample(args.folder, name)
        build = suite["baseline"] if "before" in name else suite
        require(data["sha256"] == build["sha256"] and data["native_sha256"] == build["inspect_square_pair"], name)
    pairs = load(args.folder/"three-pairs.json")
    require(pairs["revision"] == suite["merged"] and pairs["sha256"] == suite["sha256"]
            and pairs["native_sha256"] == suite["inspect_square_pair"], "three pairs")
    for r, case in zip(pairs["rows"], three_pairs(), strict=True):
        require(matches(r, case) and step(r["step"], 6) and ordinary(r) and r["ordinary_ok"], case)
        for n, mesh in zip(RESOLUTIONS, r["result"]["rows"], strict=True):
            q = r[str(n)]
            if case["gap"] >= .5 or (case["gap"] == .2 and not case["shifted"] and n == 48):
                require(q["ok"] and valid(q) and analytical(q["seeding"]) and q["volume_rel"] < .01, case)
            else:
                require(not q["ok"] and REFUSAL in q["error"] and REFUSAL in mesh["capture_error"], case)
    for name in ("pattern-during-build", "pattern-idle"):
        report = load(args.folder/(name+".json"))
        require(report["revision"] == suite["merged"] and report["sha256"] == suite["sha256"], name)
        require(len(report["rows"]) == 31 and all(
            r["ok"] and 0 <= r["scaled_error"] < 1e-5 and 0 < r["synthesis_ms"] < 10.
            for r in report["rows"]), name)
    runs = load(args.folder/"alternating.json")
    order = (True, False, False, True, False, True, True, False)
    for run, old in zip(runs, order, strict=True):
        build = suite["baseline"] if old else suite
        require(run["old"] == old and run["sha256"] == build["sha256"], old)
        for row, (count, n) in zip(run["rows"], ((9, 24), (12, 48)), strict=True):
            case = next(c for c in arrays_screen() if len(c["order"]) == count)
            require(matches(row, case) and row["segments"] == n and len(row["ms"]) == 8
                    and all(min(t["capture"], t["replay"]) > 0 for t in row["ms"]), count)
    for i in range(2):
        require(len({r["rows"][i]["positions_sha256"] for r in runs}) == 1, i)
        for key in ("capture", "replay"):
            for old in (True, False):
                values = [median(t[key] for t in r["rows"][i]["ms"][1:]) for r in runs if r["old"] == old]
                print("alternating", i, key, "old" if old else "new", values, median(values))
    voids = load(args.folder/"voids.json")
    require(voids["revision"] == suite["merged"] and "1 passed" in voids["test_result"], "void imports")
    kinds = ("block", "sphere", "torus", "cylinder", "bore", "multiple")
    for q, kind in zip(voids["cases"], kinds, strict=True):
        v = q["dcad"]
        require(q["kind"] == kind and v["cavities"] == q["shells"]-1 == (2 if kind == "multiple" else 1)
                and abs(q["imported"]/v["exact"]-1) < 1e-10
                and max(abs(v[k]/v["exact"]-1) for k in ("mesh", "frozen")) < .001, kind)
    arrays = args.folder/"arrays"
    cost(arrays)
    for suffix in ("", "-reserved"):
        native(arrays, suffix)
        static(arrays, suffix)
        array_motion(arrays, suffix)
    for r in history(arrays, "controls"):
        failure = f'node {3*len(r["order"])} boolean Difference'
        require(r["ok"] and all(failure in r[k] and "uncertified" in r[k] for k in ("step", "capture")), r)
    for path in arrays.glob("*.json"):
        h = load(path)
        rev = suite["merged" if path.stem.startswith("cost-") else "revision"]
        require(h["revision"] == rev and h["sha256"] == suite["sha256"], path)
        if path.stem.startswith("native"):
            require(h["native_sha256"] == suite["inspect_square_pair"], path)
