"""Recompute the blind-drill gates from the recorded inputs and measurements."""

import argparse
import gzip
from itertools import product
import json
import math
from pathlib import Path

from check_blind_drill import solid
from check_bore_study import require
from check_oblique_motion import distribution
from probe_blind_drill import analytical, cases, target as static_target, valid
from validate_blind_motion import MIX, NAMES, SEED, configurations, target


def geometry(rows, near):
    for spec, row in zip(cases(near), rows, strict=True):
        require(spec.items() <= row.items(), spec)
        ref = static_target(spec["tilt"], spec["y"], spec["floor"])
        require(row["target"] == ref, spec)
        solid(row["occt"], ref["volume"], spec)
        for key in ("direct", "24", "48"):
            route = row[key]
            solid(route["step"], ref["volume"], spec)
            if key != "direct":
                require(route["valid_mesh"] and valid(route["mesh"]) and route["analytic"]
                        and analytical(route["seeding"]), spec)
                slopes(route, ref, spec)
    print("static", "small tilts" if near else "ordinary", len(rows), "STEP", 3*len(rows))


def slopes(row, ref, label):
    require(abs(row["mesh"]["signed_mm3"]/ref["volume"]-1.) < .01, label)
    for key in ("radius", "floor", "tilt"):
        value = row["rates"][key]
        if key == "tilt" and ref[key] == 0.:
            require(abs(value-ref[key]) < 1e-4, (label, key, value))
        else:
            require(abs(value/ref[key]-1.) < .01, (label, key, value, ref[key]))


def perpendicular(rows, static):
    errors = []
    for row, base in zip(rows, (r for r in static if r["tilt"] == 0.), strict=True):
        label = tuple(row[k] for k in ("tilt", "y", "sign", "floor"))
        require(label == tuple(base[k] for k in ("tilt", "y", "sign", "floor")), label)
        require(row["mesh"] == base["48"]["mesh"] and row["counts"] == [88, 88], label)
        require(row["seeding"] == base["48"]["seeding"], label)
        for name, q in zip(("radius", "floor", "tilt"), row["probes"], strict=True):
            require(q["name"] == name and max(q["floor"], q["rim"]) < 1e-6, label)
            for h, d in zip((5e-6, 1e-6), q["differences"], strict=True):
                require(d["step"] == h and d["worst"]["above_1em5"] == 0, label)
                for side, e in zip((1, -1), d["ends"], strict=True):
                    require(e["side"] == side and e["layout"] and e["signature"] and e["mesh"]
                            and e["replay"] < 1e-7, label)
                errors.append(max(d["fresh"], d["frozen"]))
                require(errors[-1] < 1e-6, label)
    distribution("perpendicular speed", errors)


def export(record, x, sign, label):
    solid(record, target(x)["volume"], label)
    require(record["shared"], label)
    opening = record["opening"]
    require(opening["ok"] and opening["max_mm"] < 1e-6, label)
    require(set(opening["turns"]) == {str(-sign)}
            and abs(opening["turns"][str(-sign)]-1.) < 1e-8, label)
    disk, = record["disks"]
    require(disk["circular"] and disk["normal"] < 1e-6 and disk["area_rel"] < 1e-8
            and disk["center_mm"] < 1e-6, label)


def motion(data, reverse, reserved, cohort=configurations, seed=SEED):
    require(data["seed"] == (seed if reserved else None), "seed")
    inputs = product(enumerate(cohort(reserved)), (24, 48))
    steps, errors, tilt = [], [], []
    for ((i, (x, sign)), n), row in zip(inputs, data["rows"], strict=True):
        label = (reserved, reverse, i, n)
        require((i, x, sign, n, reverse) == tuple(row[k] for k in
                ("id", "x", "sign", "segments", "reverse")), label)
        require("error" not in row and row["ok"] and valid(row["mesh"]) and analytical(row["seeding"]), label)
        ref = target(x)
        require(row["target"] == ref and set(row["rates"]) == set(NAMES), label)
        slopes(row, ref, label)
        if x[7]:
            tilt.append(abs(row["rates"]["tilt"]/ref["tilt"]-1.))
        require(row["entrance_speed"] < 1e-9 and abs(row["rates"]["entrance"]) < 1e-8, label)
        rim, disk = (row["rings"][k] for k in ("rim", "disk"))
        if "strip" in row["rings"]:
            require(row["rings"]["strip"]["stock"] < 1e-8, label)
        for ring in (rim, disk):
            require(ring["shared"] and 0. < ring["min_step"] <= ring["max_step"] < math.pi, label)
            require(ring["drill"] < 1e-8 and ring["sag"] <= .001, label)
        require(rim["entrance"] and rim["stock"] < 1e-8 and rim["stock_sag"] <= .001, label)
        require(disk["plane"] < 1e-8 and disk["max_step"]-disk["min_step"] < 1e-8, label)
        if n == 24:
            solid(row["occt"], ref["volume"], label)
            direct = row["direct"]
            export(direct, x, sign, label)
            steps.append(direct)
        require(direct["sha256"] == row["steps"][0]["sha256"], label)
        edit = [a+1e-4*b for a, b in zip(x, MIX, strict=True)]
        for rec, args in zip(row["steps"], (x, edit), strict=True):
            export(rec, args, sign, label)
            steps.append(rec)
        sequence = product((*NAMES, "mixed"), (5e-6, 1e-6))
        for (name, h), q in zip(sequence, row["probes"], strict=True):
            require((name, h) == (q["name"], q["h"]), label)
            r = q["reference"]
            require(r["seams"] == 1 and r["trim"] == rim["count"] and r["disk"] == disk["count"], label)
            require(r["positive"] == (r["trim"] if sign < 0 else 0), label)
            require(max(r["rim_error"], r["disk_error"]) == r["error"] < 1e-6, label)
            require(q["ok"] and len(q["errors"]) == 7 and max(q["errors"].values()) < 1e-6, label)
            errors.append(dict(rim=r["rim_error"], disk=r["disk_error"], **q["errors"]))
            for side, e in zip((1, -1), q["ends"], strict=True):
                require(e["side"] == side and e["ok"] and e["mesh"] and e["replay"] and
                        e["signature"] and e["layout"] and max(e["position"], e["normal"]) < 1e-7, label)
    print("seed", data["seed"], "reverse", reverse, "meshes", len(data["rows"]),
          "STEP", len(steps), "stencils", len(errors), "edits", 2*len(errors))
    for k in errors[0]:
        distribution(k, [e[k] for e in errors])
    if tilt:
        distribution("tilt", tilt)
    for k in ("volume_rel", "max_mm"):
        distribution("STEP "+k, [e[k] for e in steps])


def check(folder):
    def load(key):
        file = folder/(key+".json")
        return json.loads(file.read_bytes() if file.exists() else gzip.decompress(file.with_suffix(".json.gz").read_bytes()))

    base = load("blind")

    def matched(key):
        data = load(key)
        require(all(data[k] == base[k] for k in ("revision", "extension")), key)
        return data

    geometry(base["rows"], False)
    geometry(matched("blind-near")["rows"], True)
    perpendicular(matched("blind-rates")["rows"], base["rows"])
    for name, reverse, reserved in [("fixed", False, False), ("reverse", True, False),
                                    ("draw", False, True), ("reverse-draw", True, True)]:
        motion(matched(name), reverse, reserved)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
