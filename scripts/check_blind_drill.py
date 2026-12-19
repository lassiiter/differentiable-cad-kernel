"""Audit the round 69 blind drill baseline, including its unresolved failures."""

import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path

from check_bore_study import require
from probe_blind_drill import analytical, cases, target, valid


def solid(record, volume, label):
    require(record["ok"] and record["valid"] and record["max_mm"] < 1e-6, label)
    require(set(record["kinds"]) == {"CYLINDER", "PLANE"} and record["kinds"]["PLANE"] == 3, label)
    require(abs(record["volume"]/volume-1.) == record["volume_rel"] < 1e-8, label)
    require(len(record["trims"]) == record["edges"], label)
    for edge in record["trims"]:
        require(edge["support"] and all(err < 1e-6 for _, err in edge["support"]), label)


def geometry(rows, near=False):
    counts = Counter()
    for args, row in zip(cases(near), rows, strict=True):
        require(args.items() <= row.items(), args)
        ref = target(args["tilt"], args["y"], args["floor"])
        require(all(math.isclose(row["target"][k], v, rel_tol=1e-12) for k, v in ref.items()), args)
        solid(row["occt"], ref["volume"], args)
        counts["OCCT"] += 1
        for route in ("direct", "24", "48"):
            result = row[route]
            if (near and args["floor"] == 0.) or (not near and args["tilt"]):
                cause = "BooleanFallback(VolumeDisagreement)" if near else "uncertified surface-surface intersection"
                require(set(result) == {"refusal"} and cause in result["refusal"], args)
                counts["refused"] += 1
                continue
            solid(result["step"], ref["volume"], args)
            counts["STEP"] += 1
            if route == "direct":
                continue
            require(result["valid_mesh"] and valid(result["mesh"]), args)
            require(result["analytic"] and analytical(result["seeding"]), args)
            require(abs(result["mesh"]["signed_mm3"]/ref["volume"]-1.) < .01, args)
            for k in ("floor", "radius"):
                require(abs(result["rates"][k]/ref[k]-1.) < .01, args)
            require(abs(result["rates"]["tilt"]) < 2e-5, args)
            counts["mesh"] += 1
    print("Near zero" if near else "Static", dict(counts))


def motion(rows, fixed):
    counts = Counter()
    for row, base in zip(rows, (r for r in fixed if not r["tilt"]), strict=True):
        label = tuple(row[k] for k in ("tilt", "y", "sign", "floor"))
        require(label == tuple(base[k] for k in ("tilt", "y", "sign", "floor")), label)
        require(row["mesh"] == base["48"]["mesh"] and row["counts"] == [88, 88], label)
        require(row["seeding"] == base["48"]["seeding"], label)
        for name, q in zip(("radius", "floor", "tilt"), row["probes"], strict=True):
            require(q["name"] == name and q["floor"] < 1e-12, label)
            require((q["rim"] < 1e-12) if name == "floor" else (q["rim"] > .02), label)
            for step, d in zip((5e-6, 1e-6), q["differences"], strict=True):
                require(d["step"] == step, label)
                for side, end in zip((1, -1), d["ends"], strict=True):
                    require(end["side"] == side, label)
                    if name == "tilt":
                        if end["error"].startswith("CadBuildError"):
                            require("mesh" not in end, label)
                            counts["tilt build failure"] += 1
                        else:
                            require(end["error"].startswith("TopologyChangedError") and end["mesh"]
                                    and not end["signature"] and not end["layout"], label)
                            require(math.isclose(end["volume_rel"], abs(end["signed_mm3"]/target(
                                step*side, row["y"], row["floor"])["volume"]-1.)), label)
                            counts["tilt topology change"] += 1
                    else:
                        require(end["mesh"] and end["signature"] and "error" not in end, label)
                        if end["layout"]:
                            require(end["replay"] < 1e-9, label)
                        else:
                            require(name == "radius", label)
                            counts["radius layout change"] += 1
                comparable = all(e.get("layout") for e in d["ends"])
                require(("fresh" in d) == ("frozen" in d) == comparable, label)
                if comparable:
                    worst = d["worst"]
                    error = max(abs(a-b) for a, b in zip(worst["native"], worst["fresh"], strict=True))
                    require(error == d["fresh"] and worst["above_1em5"] > 0, label)
                    for mode in ("fresh", "frozen"):
                        require(abs(d[mode]-1.) < 1e-7 if name == "floor" else d[mode] > .02, label)
                    counts[name+" stencil failure"] += 1
    require(counts == {"radius layout change": 39, "radius stencil failure": 3,
                       "floor stencil failure": 24, "tilt topology change": 32, "tilt build failure": 16}, counts)
    print("Motion", dict(counts))


def check(folder):
    def load(key):
        p = folder/(key+".json")
        return json.loads(p.read_bytes() if p.exists() else gzip.decompress(p.with_suffix(".json.gz").read_bytes()))

    data, rates = load("blind"), load("blind-rates")
    old, old_rates = load("old-blind"), load("old-blind-rates")
    require(old["extension"] != data["extension"], "distinct extensions")
    for a, b in ((data, rates), (old, old_rates)):
        require(a["extension"] == b["extension"] and a["revision"] == b["revision"], "matched runs")
    require(data["rows"] == old["rows"] and rates["rows"] == old_rates["rows"], "baseline comparison")
    geometry(data["rows"])
    motion(rates["rows"], data["rows"])
    tiny = load("blind-near")
    require(tiny["extension"] == data["extension"] and tiny["revision"] == data["revision"], "near zero")
    geometry(tiny["rows"], near=True)
    signed = {(r["y"], r["sign"], r["floor"], d["step"]*e["side"]): e
              for r in rates["rows"] for d in r["probes"][2]["differences"] for e in d["ends"]}
    for r in tiny["rows"]:
        end = signed[(r["y"], r["sign"], r["floor"], r["tilt"])]
        if r["floor"]:
            require(r["48"]["mesh"]["signed_mm3"] == end["signed_mm3"], "tilt volume")
        else:
            require("VolumeDisagreement" in end["error"], "tilt failure")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
