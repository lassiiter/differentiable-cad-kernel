"""Audit the multi-band construction, including pre-existing refusals."""

import argparse
from collections import Counter
from itertools import product
import math
from pathlib import Path

from check_bore_study import require
from check_drill_order import check_cases, costs, motion, spin_normals
from check_oblique_motion import distribution
from check_separated_motion import read, sweep
from inspect_drill_frames import fixtures
from probe_drill_crossings import fixtures as distances, reference as crossing_reference
from probe_four_drill_motion import MIX
from probe_separated_drills import features, histories, reference
from validate_drill_frames import SEED, cases
from validate_separated_motion import SEED as PAIRED, CONFIRM, inputs


def prefix(data, previous):
    orders = list(histories())
    checks = Counter()
    keys = product((80, 81, 82, 104, 105, 106, 32, 56), range(1, 5))
    for row, (j, length) in zip(data["rows"], keys, strict=True):
        require((row["id"], row["length"]) == (j, length), j)
        if previous and j in (32, 56) and length > 1:
            require("degraded" in row["error"], j)
            checks["refused prefixes"] += 1
            continue
        seq = product(orders[j]["order"][:length], (5e-6, 1e-6))
        for q, (i, h) in zip(row["probes"], seq, strict=True):
            require((q["id"], q["segments"], q["tool"], q["h"]) == (j, 48, i, h), j)
            require(q["target"] == math.pi/180. and q["attrs"], j)
            valid = abs(q["analytical"]-q["target"]) < 1e-6
            checks["native pass" if valid else "miss"] += 1
            require(previous or valid, (j, length, i, h))
            plus, minus = q["ends"]
            if plus["layout"] and minus["layout"]:
                require(q["fresh"] == (plus["loss"]-minus["loss"])/(2*h), j)
                require(abs(q["fresh"]-q["target"]) < 1e-6, j)
                checks["fresh pass"] += 1
            else:
                require(previous and q["fresh"] is None, j)
                checks["layout"] += 1
    print("prefix", data["extension"][:10], checks)


def pairs(old, new):
    seq = ((seed, j, order, n, x) for seed in (None, PAIRED, CONFIRM)
           for j, (x, order) in enumerate(inputs(seed == PAIRED, seed == CONFIRM))
           for n in (24, 48))
    for key, a, b in zip(seq, old["rows"], new["rows"], strict=True):
        require(tuple(a[k] for k in ("seed", "id", "order", "segments", "x")) == key, key)
        require(len(a["mesh"]) == 5 and len(a["velocities"]) == 20 and len(a["reverse"]) == 3
                and len(a["replay"]) == 2 and len(a["step"]) == 64, key)
        require(a == b, key)
    print("paired matches", len(new["rows"]))


def supports(data):
    sequence = product(fixtures(), (0., 1e-4))
    tubes, disks, trims, volumes = [], [], [], []
    for row, ((mode, j, spec), edit) in zip(data["rows"], sequence, strict=True):
        key = mode, j, edit
        require((row["mode"], row["id"], row["edit"]) == key and row["ok"] and row["shared"], key)
        params = {i: (r, y, z, spec["spins"][i] if "spins" in spec else 19., end)
                  for i, r, y, z, end, _ in features(spec)}
        x = [v for i in range(4) for v in params[i]]
        x = [v+edit*d for v, d in zip(x, MIX, strict=True)]
        tools = [x[5*i:5*i+3]+[x[5*i+4], i*spec["angle"]] for i in range(4)]
        goal = reference(dict(spec, tools=tools))
        require(row["x"] == x and row["target"] == goal, key)
        require(row["valid"] and abs(row["volume"]/goal["volume"]-1.) == row["volume_rel"] < 1e-8, key)
        require(row["max_mm"] == max(v for t in row["trims"] for _, v in t["support"]) < 1e-6, key)
        require({q["i"] for q in row["supports"]} == set(range(5)), key)
        require(len(row["planes"]) == 2+sum(spec["blind"]) == row["kinds"]["PLANE"], key)
        for q in row["supports"]:
            tubes.append(max(q[k] for k in ("radius", "origin", "axis", "normal")))
            require(tubes[-1] < 1e-7, key)
        for q in row["planes"]:
            disks.append(max(q[k] for k in ("center", "area", "normal")))
            require(q["circles"] and disks[-1] < 1e-7, key)
        for q, blind in zip(row["openings"], spec["blind"], strict=True):
            require(set(q["turns"]) == ({"-1"} if blind else {"-1", "1"}), key)
            require(all(abs(t-1.) < 1e-8 for t in q["turns"].values()) and q["max_mm"] < 1e-6, key)
            trims.append(q["max_mm"])
        volumes.append(row["volume_rel"])
    for name, values in (("supports", tubes), ("planes", disks), ("openings", trims), ("volume", volumes)):
        distribution(name, values)


def crossings(old, new):
    tally = Counter()
    for (d, order), a, b in zip(distances(), old["rows"], new["rows"], strict=True):
        key = d, order
        require(all((v["distance"], v["order"]) == key for v in (a, b)), key)
        # Only disjoint pairs can take a new route. A different
        # partition there must still pass the same physical tests.
        require(d > 2.25 or a == b, key)
        require(a["target"] == b["target"] and a["occt"] == b["occt"], key)
        require(b["target"] == crossing_reference(d) and b["occt"]["ok"], key)
        for record in (a, b):
            for route in ("direct", "24", "48"):
                q = record[route]
                if .25 <= d <= 2.25:
                    require("uncertified surface-surface intersection" in q["refusal"], key)
                    require("step" not in q and "mesh" not in q, key)
                else:
                    step = q["step"]
                    require(step["ok"] and step["valid"] and step["max_mm"] < 1e-6, key)
                    require(abs(step["volume"]/b["target"]["volume"]-1) < 1e-8, key)
                    if d > 2.25:
                        require(q["shared"], key)
                    if route != "direct":
                        require(q["valid_mesh"] and q["native"] and q["mesh_error"] < .01, key)
        tally["refused" if "refusal" in b["48"] else "static pass"] += 1
    print("crossings", tally)


def rates(data):
    probes = [q for row in data["rows"] for q in row["probes"]]
    for k in ("fresh_velocity", "fresh_position", "fresh_normal", "adjoint"):
        vals = [q["errors"][k] for q in probes if "errors" in q]
        if vals:
            distribution(k, vals)
    distribution("independent trim", [q["reference"]["error"] for q in probes])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    prior = Path(__file__).resolve().parents[1]/"docs"/"results"/"drill-order"
    before = read(prior, "orders48")["extension"]
    after = read(args.folder, "orders48")["extension"]
    require(after != before, "extension")

    def get(name):
        data = read(args.folder, name)
        require(data["extension"] == (before if name.startswith("old-") else after), name)
        return data

    prefix(get("old-prefix"), True)
    prefix(get("prefix"), False)
    pairs(get("old-paired"), get("paired"))
    for n in (24, 48):
        for mode in ("orders", "sweep", "draw"):
            check_cases(get(mode+str(n)), mode, n, False, parallel=True)
    for n in ("pairs", "owners"):
        a, b = read(prior, n)["rows"], get(n)["rows"]
        if n == "pairs":
            require(a == b, n)
        else:
            for old, new in zip(a, b, strict=True):
                require(new["id"] == old["id"] and new["shared"] and new["ok"]
                        and new["line_supports"] == old["line_supports"], n)
    limits = get("limits")
    sweep(limits, True)
    for old, new in zip(read(prior, "limits")["rows"], limits["rows"], strict=True):
        require(old["outcome"] != "pass" or new["outcome"] == "pass", old["kind"])
    normal = get("normals")
    spin_normals(read(prior, "normals"), normal)
    require(all(r["fresh"] is not None and abs(r["analytical"]-r["target"]) < 1e-6
                for r in normal["rows"]), "seam")
    known = get("four")
    result = motion(known, [80, 81, 104, 105])
    rates(known)
    require(all(result.values()), "original motion")
    samples = list(cases())
    for n in (24, 48):
        data = get("sample"+str(n))
        require(data["seed"] == SEED, SEED)
        check_cases(data, "fresh", n, False, sample=samples)
        result = motion(data, range(4), specs=samples, resolutions=(n,))
        rates(data)
        print("fresh misses", [k for k in result if not result[k]])
        require(all(result.values()), ("independent motion", n))
    supports(get("supports"))
    crossings(get("old-crossings"), get("crossings"))
    costs(get("time"), parallel=True)
    costs(get("repeat"), parallel=True)
