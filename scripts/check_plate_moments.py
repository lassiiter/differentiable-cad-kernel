"""Recompute the continuous recovery gates from raw or archived measurements."""

import argparse
from itertools import product
import math
from pathlib import Path

import torch

from check_bore_study import require
from check_separated_motion import read
from probe_plate_moments import DT, errors, KEYS, passed, raw, specs


def cohort(folder, reserved):
    name, grad = ("reserved", "rgrad") if reserved else ("dev", "grad")
    fits = read(folder, name)["rows"]
    checks = read(folder, grad)["rows"]
    exports = []
    for (s, n), r in zip(product(specs(reserved), (48, 128)), fits, strict=True):
        require(r["spec"] == s and r["segments"] == n and passed(r), s)
        require(r["steps"][0]["x"] == s["start"], s)
        truth = [s[k] for k in KEYS[:3]]
        rel = [abs(x/y-1.) for x, y in zip(r["steps"][-1]["x"], truth, strict=True)]
        require(rel == r["relative"], s)
        for label in ("fit", "edit"):
            exports.append(r[label])
    for a, b in zip(fits[::2], fits[1::2], strict=True):
        require(a["steps"] == b["steps"], a["spec"])
    probes = []
    for s, r in zip(specs(reserved), checks, strict=True):
        require(s == r["spec"] and r["segments"] == 48 and passed(r), s)
        for item in [r]+[e for p in r["probes"] for e in p["ends"]]:
            v, *m = item["native"]
            ref = item["reference"]
            require(ref["valid"] and ref["solids"] == 1 and abs(v/ref["volume"]-1) < 1e-8
                    and math.dist([x/v for x in m], ref["centroid"]) < 1e-7, s)
        probes.extend(r["probes"])
    steps = [x for r in fits for x in r["steps"]]
    print(name, dict(fits=len(fits), steps=sorted(set(len(r["steps"]) for r in fits)),
                     condition=(min(q["condition"] for q in steps), max(q["condition"] for q in steps)),
                     relative=[max(r["relative"][i] for r in fits) for i in range(3)],
                     exports=len(exports), profile=max(q["profile"] for q in exports),
                     probes=len(probes), scaled=[max(list(errors(p))[i] for p in probes) for i in range(2)]))
    for a, b in (("step", "intended"), ("native", "step"), ("native", "rebuilt")):
        print(a, b, max(abs(q[a]["volume"]/q[b]["volume"]-1.) for q in exports),
              max(math.dist(q[a]["centroid"], q[b]["centroid"]) for q in exports))
    # Also report the same contraction with no 1/1000 scaling of the outputs.
    w = torch.tensor([1., .04, -.03, .05], dtype=DT)
    for key in ("native", "reference"):
        diffs = []
        for p in probes:
            a, b = [raw(x[key]) if key == "reference" else torch.tensor(x[key], dtype=DT)
                    for x in p["ends"]]
            fd = float((a-b)@w)/(2*p["step"])
            rate = p["slope"]*1000.
            diffs.append(abs(rate-fd)/max(1., abs(rate), abs(fd)))
        require(max(diffs) < 1e-6, key)
        print(key, "unscaled contraction", max(diffs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    cohort(args.folder, False)
    cohort(args.folder, True)
