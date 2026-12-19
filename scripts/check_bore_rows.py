"""Verify the single-bore study and optionally rerun the native mesh and seed probe."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import subprocess

from check_bore_study import require
from validate_bore_rows import SEED, cases, model


def native(path, binary, inputs):
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  binary=binary.name, sha256=hashlib.sha256(binary.read_bytes()).hexdigest(), rows=[])
    for group, i, h, x in inputs:
        line = json.dumps(dict(x=x, spec=model(x, True).spec_json))
        data = subprocess.check_output([binary], input=line+"\n", text=True)
        report["rows"].append(dict(group=group, id=i, lift_mm=h, x=x, mesh=json.loads(data)))
        path.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


def check(directory, binary):
    def load(name):
        return json.loads((directory/(name+".json")).read_text())

    controls = load("flat")["rows"]
    expected = itertools.product(("C", "CS", "SC"), (1, 2, 4), (-1e-5, 1e-5))
    baseline = Path(__file__).resolve().parents[1]/"docs/results/mixed-openings/flat.json"
    for label, old, r in zip(expected, json.loads(baseline.read_text())["rows"], controls, strict=True):
        require((r["tools"], r["height_segments"], r["lift_mm"]) == label, label)
        require(r["ok"], label)
        if r["tools"] != "C" or r["height_segments"] == 1:
            require(r == old, (label, "control changed"))
    print(len(controls), "zero-lift controls passed")
    inputs = []
    for group in ("dev", "reserved"):
        reserved = group == "reserved"
        data = load(group)
        require(data["seed"] == (SEED if reserved else None), group)
        for i, (x, r) in enumerate(zip(cases(reserved), data["rows"], strict=True)):
            param = 1+i % 4
            label = group, i
            require((r["id"], r["param"], r["x"]) == (i, param, x), label)
            require(r["ok"] and r["motion"] and r["circle"], label)
            require([d["delta"] for d in r["differences"]] == [1e-5, 5e-6], label)
            for h in (0., -1e-5, 1e-5):
                edit = x.copy()
                edit[param] += h
                inputs.append((group, i, h, edit))
            grid = itertools.product((24, 48), (1, 2, 4), (-1e-5, 1e-5))
            for (n, count, h), t in zip(grid, r["tests"], strict=True):
                require((t["segments"], t["rows"], t["lift_mm"]) == (n, count, h), label)
                require(t["ok"] and t["distinct"] == (count+1)*384, label)
                size = {24: 2116, 48: 5764}[n]+(count-1)*384
                for m in (t["flat"], t["curved"], t["forward"]["mesh"], t["backward"]["mesh"]):
                    require((m["vertices"], m["triangles"]) == (size, 2*size), (label, n, count))
        print(group, len(data["rows"]), "complete stocks")
    path = directory/"native.json"
    if binary:
        native(path, binary, inputs)
    for (group, i, h, x), r in zip(inputs, load("native")["rows"], strict=True):
        label = group, i, h
        require((r["group"], r["id"], r["lift_mm"], r["x"]) == (*label, x), label)
        for n, m in zip((24, 48), r["mesh"]["rows"], strict=True):
            require(m["segments"] == n and m["same_buffers"] and m["paired"], label)
            require(m["shared"] == 384+4*n and m["min_area_mm2"] > 0 and not m["disagree"], label)
            s = m["seeding"]
            require(s["analytical"] > 0 and s["boolean"] > 0 and s["fallback"] == s["probes"] == 0, label)
    print(len(inputs)*2, "native checks passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--probe", type=Path, help="run the inspect_square_pair binary and write native.json")
    args = parser.parse_args()
    check(args.directory, args.probe)
