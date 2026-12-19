"""Audit the original radius cases and mixed and reserved motions together."""

import argparse
from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path

from check_bore_study import require
from check_cross_drill import check as radius
from probe_cross_layout import cases as edits
from validate_cross_motion import analytical, cases, expected, NAMES, SEED, valid


def check(folder, *, aligned=False, wall=False):
    radius(folder, material=True, aligned=aligned, wall=wall)

    def load(name):
        path = folder/f"{name}.json"
        if path.exists():
            return json.loads(path.read_bytes())
        return json.loads(gzip.decompress((folder/f"{name}.json.gz").read_bytes()))

    source = load("slope")

    def cohort(name):
        data = load(name)
        for key in ("revision", "extension"):
            require(data[key] == source[key], (name, key))
        return data

    for name, reserved in (("development", False), ("reserved", True)):
        data = cohort(name)
        require(data["seed"] == (SEED if reserved else None), name)
        counts = Counter()
        for ((index, (x, sign)), n), row in zip(
                product(enumerate(cases(reserved)), (24, 48)), data["rows"], strict=True):
            label = name, index, n
            require((row["id"], row["x"], row["sign"], row["segments"]) == (index, x, sign, n), label)
            require(valid(row["mesh"]) and analytical(row["seeding"]), label)
            require(abs(row["mesh"]["signed_mm3"]/expected(x)-1) < .01, label)
            require(len(row["steps"]) == 2, label)
            for step in row["steps"]:
                require(step["ok"] and step["valid"] and step["shared"] and
                        step["volume_rel"] < 1e-8 and step["max_mm"] < 1e-6, label)
                counts["step"] += 1
            for (key, h), q in zip(product((*NAMES, "mixed"), (5e-6, 1e-6)), row["probes"], strict=True):
                require((q["name"], q["h"]) == (key, h), label)
                ref = q["reference"]
                require(ref["seams"] == 2 and ref["trim"] >= 128 and ref["error"] < 1e-6, label)
                require([e["side"] for e in q["ends"]] == [1, -1], label)
                for e in q["ends"]:
                    require(e["mesh"] and e["replay"] and e["signature"] and e["layout"] and
                            max(e["position"], e["normal"]) < 1e-7, (label, key, e))
                    counts["edits"] += 1
                require(q["ok"] and len(q["errors"]) == 7 and max(q["errors"].values()) < 1e-6, label)
                counts["probes"] += 1
            require(row["ok"], label)
        print(name, dict(counts))

    outcomes = Counter()
    for conf, row in zip(edits(), cohort("layout")["rows"], strict=True):
        require(conf == tuple(row[k] for k in ("offset", "direction", "spin", "radius")), conf)
        refused = not aligned and conf[0] == 1.5 and conf[1] == 1 and conf[3] < 1.5
        require(row["occt"]["ok"], conf)
        for label in ("direct", "24", "48"):
            rec = row[label]
            if refused:
                require("WatertightnessSwap" in rec["refusal"], conf)
                outcomes["refusal"] += 1
            else:
                require(rec["ok"] and rec["shared"] and rec["rings"]["ok"] and
                        rec["sha256"] == row["direct"]["sha256"] and
                        rec.get("mesh_rel", 0.) < .01, conf)
                outcomes["pass"] += 1
    print("aligned edits", dict(outcomes))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
