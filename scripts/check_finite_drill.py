"""Recheck recorded finite-end inputs, edits, integral rates and STEP support."""

import argparse
from collections import Counter
import gzip
from itertools import product
import json
import math
from pathlib import Path

from check_bore_study import require
from check_drill_span import check as span
from check_oblique_motion import check as inclined, distribution, solid
from probe_cross_drill_motion import analytical, valid
from probe_drill_ends import cases
from validate_finite_drill import configurations, margins, CONFIRM, MIX, NAMES, SEED, target


def imported(rec, label):
    solid(rec, label)
    ring = rec["rings"]
    require(ring["ok"] and ring["max_mm"] < 1e-6, label)
    require(set(ring["turns"]) == {"-1", "1"} and
            all(abs(v-1.) < 1e-8 for v in ring["turns"].values()), label)


def motion(data, seed):
    reserved = seed is not None
    require(data["seed"] == seed, "motion seed")
    inputs = product(enumerate(configurations(reserved, confirm=seed == CONFIRM)), (24, 48))
    errors, rims, steps, rates, clips, edits, refs = [], [], [], [], [], [], []
    for ((i, (x, sign, name)), n), row in zip(inputs, data["rows"], strict=True):
        label = (reserved, i, name, n)
        require((i, x, sign, name, n) == tuple(row[k] for k in ("id", "x", "sign", "name", "segments")), label)
        require("error" not in row and row["ok"] and valid(row["mesh"]) and analytical(row["seeding"]), label)
        require(margins(x) == row["margins"] and min(margins(x)) > 0., label)
        if reserved:
            require(.02 <= margins(x)[i % 4] <= .12, label)
        ref = target(x)
        require(ref == row["target"] and set(row["rates"]) == set(NAMES), label)
        require(abs(row["mesh"]["signed_mm3"]/ref["volume"]-1.) < .01, label)
        for key in ("radius", "tilt"):
            error = abs(row["rates"][key]/ref[key]-1.)
            require(error < .01, (label, key, error))
            rates.append((key, error))
        require(len(row["end_speed"]) == 2 and max(row["end_speed"]) < 1e-9, label)
        for k in ("start", "finish"):
            require(abs(row["rates"][k]) < 1e-8, (label, k))
        for j, ring in zip((-1, 1), row["rings"], strict=True):
            require(ring["sign"] == j and ring["shared"] and abs(ring["turns"]-1.) < 1e-8, label)
            require(0. < ring["min_step"] <= ring["max_step"] < math.pi, label)
            require(max(ring["stock"], ring["drill"]) < 1e-8, label)
            require(max(ring["stock_sag"], ring["drill_sag"]) <= .001, label)
            rims.append(ring)
        if n == 24:
            occt = row["occt"]
            require(occt["valid"] and occt["ok"] and occt["max_mm"] < 1e-6 and
                    abs(occt["volume"]/ref["volume"]-1.) < 1e-8, label)
            refs.append(occt)
            direct = row["direct"]
            imported(direct, label)
            require(abs(direct["volume"]/ref["volume"]-1.) < 1e-8, label)
            steps.append(direct)
        require(row["steps"][0]["sha256"] == direct["sha256"], label)
        edit = [a+1e-4*b for a, b in zip(x, MIX, strict=True)]
        for step, u in zip(row["steps"], (x, edit), strict=True):
            imported(step, label)
            require(abs(step["volume"]/target(u)["volume"]-1.) < 1e-8, label)
            steps.append(step)
        sequence = product((*NAMES, "mixed"), (5e-6, 1e-6))
        for (key, h), q in zip(sequence, row["probes"], strict=True):
            require((key, h) == (q["name"], q["h"]), label)
            oracle = q["reference"]
            require(oracle["seams"] == 2 and oracle["trim"] == 2*oracle["positive"] and
                    oracle["positive"] == rims[-1]["count"] == rims[-2]["count"] and
                    oracle["error"] < 1e-6, label)
            require(q["ok"] and len(q["errors"]) == 7 and max(q["errors"].values()) < 1e-6, label)
            errors.append(dict(trim=oracle["error"], **q["errors"]))
            for side, e in zip((1, -1), q["ends"], strict=True):
                require(e["side"] == side and e["ok"] and e["mesh"] and e["replay"] and
                        e["signature"] and e["layout"] and max(e["position"], e["normal"]) < 1e-7, label)
                edits.append(e)
        for index, e in zip((8, 9), row["clips"], strict=True):
            require(e["end"] == NAMES[index] and abs(e["margin"]+.01) < 1e-10, label)
            for key in ("build", "frozen", "normal"):
                require(e[key] == "CadBuildError" and "uncertified surface-surface intersection"
                        in e[key+"_detail"], (label, key))
            clips.append(e)
    require(len(refs) == (16 if reserved else 24), "motion count")
    print("seed", data["seed"], "OCCT", len(refs), "STEP", len(steps), "probes", len(errors),
          "edits", len(edits), "clip refusals per route", len(clips))
    for k in errors[0]:
        distribution(k, [e[k] for e in errors])
    for k in ("radius", "tilt"):
        distribution(k+" slope", [err for key, err in rates if key == k])
    for k in ("volume_rel", "max_mm"):
        distribution("STEP "+k, [e[k] for e in steps])
    for k in ("stock", "drill", "stock_sag", "drill_sag", "midpoint"):
        distribution(k, [r[k] for r in rims])



def boundaries(data, stage):
    counts = Counter()
    for conf, r in zip(cases(), data["rows"], strict=True):
        label = (stage, conf["end"], conf["sign"], conf["gap"])
        require(conf.items() <= r.items() and r["margins"] == margins(r["x"]), label)
        require(abs(r["margins"][r["end"]]-r["gap"]) < 1e-12, label)
        if stage == "before" or r["gap"] <= 1e-9:
            require("uncertified surface-surface intersection" in r.get("refusal", ""), label)
            counts["refused"] += 1
            continue
        require(analytical(r["seeding"]), label)
        imported(r["step"], label)
        vol = target(r["x"])["volume"]
        require(abs(r["step"]["volume"]/vol-1.) < 1e-8, label)
        if stage == "intermediate" and r["end"] < 2 and r["gap"] <= .001:
            require(not r["mesh_ok"] and not r["mesh"]["closed"], label)
            counts["open"] += 1
        else:
            require(r["mesh_ok"] and valid(r["mesh"]) and abs(r["mesh"]["signed_mm3"]/vol-1.) < .01, label)
            counts["pass"] += 1
    print("boundary", stage, dict(counts))


def intermediate(data, final):
    require(data["seed"] == SEED and len(data["rows"]) == 32, "initial independent set")
    misses = {4, 5, 8, 9, 12}
    outcomes = Counter()
    for prior, current in zip(data["rows"], final["rows"], strict=True):
        label = prior["id"], prior["segments"]
        require(all(prior[k] == current[k] for k in ("id", "segments", "x", "sign", "name")), label)
        closed = prior["id"] not in misses
        require(prior["mesh"]["closed"] == prior["ok"] == closed, label)
        if prior["segments"] == 24:
            imported(prior["direct"], label)
            require(prior["occt"]["ok"], label)
        for s in prior["steps"]:
            imported(s, label)
        require(len(prior["probes"]) == 22, label)
        for q in prior["probes"]:
            require(q["ok"] == closed, label)
            outcomes["pass" if closed else "invalid mesh"] += 1
    print("first independent probes", dict(outcomes))


def check(folder):
    def path(key):
        p = folder/f"{key}.json"
        return p if p.exists() else p.with_suffix(".json.gz")

    def load(key):
        p = path(key)
        return json.loads(gzip.decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes())

    inclined(folder)
    candidate = load("inclined")
    span(path("span"), True)
    for name in ("span", "edges", "finite", "end-reserved", "end-confirm"):
        require(all(load(name)[k] == candidate[k] for k in ("revision", "extension")), name)
    span(path("initial-span"), True)
    first = load("initial-finite")
    for key in ("initial-edges", "initial-span", "initial-end-reserved"):
        require(all(first[k] == load(key)[k] for k in ("revision", "extension")), key)
    motion(first, None)
    intermediate(load("initial-end-reserved"), load("end-reserved"))
    boundaries(load("before"), "before")
    boundaries(load("initial-edges"), "intermediate")
    boundaries(load("edges"), "final")
    for name, seed in (("finite", None), ("end-reserved", SEED), ("end-confirm", CONFIRM)):
        motion(load(name), seed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
