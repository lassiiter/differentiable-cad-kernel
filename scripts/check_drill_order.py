"""Audit all ordered cuts and every directional result, including failures."""

import argparse
from collections import Counter
from itertools import product
import math
from pathlib import Path

from check_bore_study import require
from check_drill_histories import analyse
from check_oblique_motion import distribution
from check_separated_motion import read
from probe_four_drill_motion import NAMES
from probe_separated_drills import analytical, features, histories, reference, valid
from validate_drill_order import cohort, SEED


def check_cases(data, mode, n, baseline, *, parallel=False, sample=None):
    if sample is None:
        require(data["mode"] == mode and data["segments"] == n, mode)
        require(data["seed"] == (SEED if mode == "draw" else None), mode)
        sample = cohort(mode)
    counts, slopes, volumes, support, meshes = Counter(), [], [], [], []
    for j, (spec, row) in enumerate(zip(sample, data["rows"], strict=True)):
        key = mode, n, j
        require(row["segments"] == n and spec.items() <= row.items(), key)
        ref = reference(spec)
        require(row["target"] == ref and row["occt"]["ok"], key)
        if not parallel and mode == "orders" and spec["angle"] == 0.:
            for route in ("direct", "capture"):
                require("degraded" in row[route]["refusal"] and "step" not in row[route], key)
            counts["refused"] += 1
            continue
        b = row["capture"]
        require(valid(b["mesh"]) and analytical(b["seeding"]), key)
        meshes.append(abs(b["mesh"]["signed_mm3"]/ref["volume"]-1.))
        require(meshes[-1] < .01 and b["rates"].keys() == ref["rates"].keys(), key)
        for k, rate in b["rates"].items():
            slopes.append(abs(rate/ref["rates"][k]-1.))
            require(slopes[-1] < .01, (key, k))
        for route in ("direct", "capture"):
            record = row[route]
            step = record["step"]
            require(step["valid"] and step["kinds"]["PLANE"] == 2+sum(spec["blind"]), key)
            require(len(step["trims"]) == step["edges"] and all(t["support"] for t in step["trims"]), key)
            error = max(e for t in step["trims"] for _, e in t["support"])
            dv = abs(step["volume"]/ref["volume"]-1.)
            require(error == step["max_mm"] and dv == step["volume_rel"], key)
            require(step["ok"] == (dv < 1e-8 and error < 1e-6), key)
            ok = record["shared"] and step["ok"] and step["curves"]["LINE"] == len(spec["order"])
            if not baseline:
                require(ok, (key, route, record["shared"], error, dv))
            counts[route, ok] += 1
            volumes.append(dv)
            support.append(error)
    print(mode, n, data["extension"][:10], dict(counts))
    for k, values in (("slopes", slopes), ("mesh", meshes), ("support", support), ("volume", volumes)):
        distribution(k, values)


def motion(data, ids, *, specs=None, resolutions=(24, 48)):
    if specs is None:
        specs = list(histories())
    counts = Counter()
    signed = Counter()
    errors = []
    results = {}
    for row, (j, n) in zip(data["rows"], product(ids, resolutions), strict=True):
        spec = specs[j]
        key = j, n
        require(key == (row["id"], row["segments"]) and row["order"] == spec["order"], key)
        require(row["target"] == reference(spec) and valid(row["mesh"]) and analytical(row["seeding"]), key)
        params = {i: (r, y, z, spec["spins"][i] if "spins" in spec else 19., end) for i, r, y, z, end, _ in features(spec)}
        require(row["x"] == [v for i in range(4) for v in params[i]] and row["sign"] == spec["angle"], key)
        require(set(row["rates"]) == set(NAMES) and abs(row["mesh"]["signed_mm3"]/row["target"]["volume"]-1.) < .01, key)
        for i, rate in row["target"]["rates"].items():
            require(abs(row["rates"]["r"+i]/rate-1.) < .01, key)
        seq = product((*NAMES, "mixed"), (5e-6, 1e-6))
        for q, (name, h) in zip(row["probes"], seq, strict=True):
            require((name, h) == (q["name"], q["h"]), key)
            ref = q["reference"]
            require(len(ref["features"]) == 4 and ref["error"] == max(r["error"] for r in ref["features"]), key)
            require(sum(r["seams"] for r in ref["features"]) == ref["seams"], key)
            for feature, blind in zip(ref["features"], spec["blind"], strict=True):
                require(feature["trim"] > 0 and (feature.get("disk", 0) > 0) == blind, key)
            for side, e in zip((1, -1), q["ends"], strict=True):
                require(side == e["side"], key)
                valid_end = ("error" not in e and e["mesh"] and e["layout"] and e["signature"]
                             and e["replay"] and max(e["position"], e["normal"]) < 1e-7)
                require(valid_end == e["ok"], (key, name))
                signed["pass" if valid_end else "refusal" if "error" in e else
                       "layout" if not e["layout"] else "other"] += 1
            require(("errors" in q) == all(e["ok"] for e in q["ends"]), key)
            expected = (all(e["ok"] for e in q["ends"]) and len(q["errors"]) == 7
                        and max(q["errors"].values()) < 1e-6 and ref["error"] < 1e-6
                        and ref["seams"] == 8-sum(spec["blind"]))
            require(expected == q["ok"], key)
            results[j, n, name, h] = q["ok"]
            counts["pass" if q["ok"] else "incompatible" if "errors" not in q else "miss"] += 1
            if "errors" in q:
                errors.append(q["errors"]["fresh_velocity"])
        require(row["ok"] == all(q["ok"] for q in row["probes"]), key)
    print("motion", ids, dict(counts), dict(signed))
    distribution("comparable fresh velocity", errors)
    return results


def spin_normals(before, after):
    seq = product((80, 81, 104, 105), (24, 48), (0, 1), (5e-6, 1e-6))
    for key, a, b in zip(seq, before["rows"], after["rows"], strict=True):
        require(a["point"] == b["point"] and a["normal"] == b["normal"], key)
        for r in (a, b):
            require((r["id"], r["segments"], r["tool"], r["h"]) == key, key)
            require(r["attrs"] and r["target"] == math.pi/180., key)
            plus, minus = r["ends"]
            if plus["layout"] and minus["layout"]:
                require(r["fresh"] == (plus["loss"]-minus["loss"])/(2*r["h"]), key)
                require(abs(r["fresh"]-r["target"]) < 1e-6, key)
            else:
                require(r["fresh"] is None, key)
    for result in (before, after):
        rows = result["rows"]
        print("Seam normal", result["extension"][:10], len(rows),
              "comparable", sum(r["fresh"] is not None for r in rows),
              "native matches", sum(abs(r["analytical"]-r["target"]) < 1e-6 for r in rows))


def costs(data, *, parallel=False):
    specs = list(histories())
    keys = list(product([32, 80, 81, 82, 83, 104, 105, 106, 107], range(1, 5)))
    for records, repeats in [(data["first"], [None]), (data["rows"], range(5))]:
        for row, (rep, (j, length)) in zip(records, product(repeats, keys), strict=True):
            require((row.get("repeat"), row["index"], row["length"]) == (rep, j, length), row)
            require(row["order"] == specs[j]["order"][:length], row)
            if not parallel and j == 32 and length > 1:
                require("degraded" in row["reason"] and row["refusal_ms"] > 0., row)
            else:
                require(min(row["size"], row["replay_bytes"], row["vertices"]) > 0, row)
                require(all(row[k+"_ms"] > 0 for k in ("forward", "build", "capture", "reverse", "step", "replay")), row)
    print("Peak KiB", data["peak_rss_kib"])
    for n in range(1, 5):
        rows = [row for row in data["rows"] if row["length"] == n]
        for k in ("forward", "build", "capture", "reverse", "step", "replay", "refusal"):
            values = [r[k+"_ms"] for r in rows if k+"_ms" in r]
            if values:
                distribution(f"{n} {k}", values)


def controls(folder, extension):
    results = Path(__file__).resolve().parents[1]/"docs"/"results"
    previous = results/"parallel-drills"
    for name, prior in [("pairs", "check-pairs"), ("limits", "check-sweep")]:
        record = read(folder, name)
        require(record["extension"] == extension and record["rows"] == read(previous, prior)["rows"], name)
    for name in ("screen", "scaled", "span", "blind", "grid", "blend", "guard"):
        current = read(folder/"regressions", name)
        require(current.get("extension", current.get("sha256")) == extension, name)
        # Unchanged controls in round 73 are stored by reference to round 72.
        base = previous/"controls" if name in ("blend", "guard") else results/"shallow-motion"
        old = read(base, name)
        for data in (current, old):
            for k in ("revision", "extension", "sha256"):
                data.pop(k, None)
            if name in ("blend", "guard"):
                for row in data["rows"]:
                    for call in row["calls"].values():
                        call.pop("ms", None)
        require(current == old, name)
    print("All nine control groups match")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    folder = args.folder
    old = read(folder, "old-orders")
    candidate = read(folder, "orders48")
    require(old["extension"] != candidate["extension"], "builds")

    def get(k, previous=False):
        result = read(folder, k)
        require(result["extension"] == (old if previous else candidate)["extension"], k)
        return result

    before = analyse(old)
    for n in (24, 48):
        rows = get("orders"+str(n))
        after = analyse(rows)
        require(sum(a == "volume and support" and b == "pass" for a, b in zip(before, after)) == 12, n)
        for mode in ("orders", "sweep", "draw"):
            check_cases(get(mode+str(n)), mode, n, False)
    for mode in ("sweep", "draw"):
        check_cases(get("old-"+mode, True), mode, 48, True)
    for prev, curr in zip(get("old-owners", True)["rows"], get("owners")["rows"], strict=True):
        require(prev["id"] == curr["id"] and curr["shared"] and curr["ok"], curr["id"])
        require(curr["line_supports"] == {str([r]): 1 for r in (1.25, 1., .875, 1.125)}, curr["id"])
    prior = motion(get("four-old", True), [80, 104])
    prior.update(motion(get("four-alternate", True), [81, 105]))
    now = motion(get("four"), [80, 81, 104, 105])
    require(now.keys() == prior.keys() and all(not prior[k] or now[k] for k in prior), "lost motion")
    spin_normals(get("old-normals", True), get("normals"))
    controls(folder, candidate["extension"])
    costs(get("old-time", True))
    costs(get("time"))
    costs(get("isolated"))
    costs(get("old-isolated", True))
