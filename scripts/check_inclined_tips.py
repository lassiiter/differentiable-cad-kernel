"""Recompute the inclined tip and motion gates on raw or compressed results."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from statistics import median

from check_blind_motion import export
from check_blind_sampling import pairs, retained, timing
from check_bore_study import require
from check_separated_motion import read
from probe_tip_limits import safe
from validate_inclined_tips import angular_rate, passed, selected, valid


def motions(data, mode):
    require((data["moving"], data.get("grid", False)) ==
            (mode != "anchor", mode == "grid"), mode)
    refused = 0
    rows = data["rows"]
    for (i, s), row in zip(selected(), rows, strict=True):
        label = mode, i
        rate = 0. if mode == "anchor" else angular_rate(i, s)
        require((row["i"], row["spec"], row["stock_rate"]) == (i, s, rate), label)
        require(valid(row["mesh"]) and row["cap_vertices"] > 0, label)
        require(row["ok"] == passed(row) == (mode == "anchor"), label)
        if "error" in row:
            require(mode == "moving" and "CadBuildError" in row["error"], label)
            refused += 1
        else:
            require([e["side"] for e in row["ends"]] == [-1, 1], label)
        if mode != "anchor":
            require(row["cap_speed"] > 0., label)
            require(all(not e["layout"] and not e["signature"] and valid(e["mesh"])
                        for e in row["ends"]), label)
            continue
        require(row["cap_speed"] < 1e-9, label)
        for e in row["ends"]:
            x = s["x"].copy()
            x[2] += e["side"]*s["h"]
            export(e["step"], x, s["sign"], label)
    require(refused == (35 if mode == "moving" else 0), (mode, refused))
    print(mode, "pairs", len(rows), "refusals", refused, "compile median", median(r["compile_ms"] for r in rows))
    if mode == "anchor":
        errors = [e for r in rows for e in r["errors"].values()]
        print("peak errors", {k: max(e[k] for e in errors) for k in errors[0]})
        print("max cap speed", max(r["cap_speed"] for r in rows), "adjoint", max(r["adjoint"] for r in rows))
        print("STEP", 2*len(rows), "peak volume error", max(e["step"]["volume_rel"] for r in rows for e in r["ends"]))


def check(folder, development):
    old, current = (read(folder, k)["extension"] for k in ("repro", "screen2"))
    require(old != current, "distinct native libraries")
    manifest_exists = (folder/"manifest.json").exists()
    if manifest_exists:
        info = json.loads((folder/"manifest.json").read_text())
        require((old, current) == (info["baseline_extension"], info["extension"]), "builds")
        for k, digest in info["files"].items():
            require(sha256((folder/k).read_bytes()).hexdigest() == digest, k)

    def load(name, expected=current):
        data = read(folder, name)
        require(data["extension"] == expected, name)
        return data

    pairs(load("repro", old), "lateral", expected=(10,))
    pairs(load("screen2"), "lateral")
    for prefix, binary in (("old", old), ("tips", current)):
        a, b = [load(prefix+str(i), binary) for i in range(2)]
        require(len(a["rows"]) == len(b["rows"]) == 192 and b["group"] == "tips" and b["fixed"], prefix)
        rows = a["rows"]+b["rows"]
        if prefix == "old":
            for row in rows[1::2]:
                require(not any(row[k] for k in ("signature", "layout", "connectivity")), "old layout")
                require(len(row["replay"]) == 2 and all(q[k] == "TopologyChangedError"
                        for q in row["replay"] for k in ("position", "normal")), "old rejection")
        pairs(dict(a, rows=rows), "tips", expected=range(1, 384, 2) if prefix == "old" else ())
        print("layout", Counter((r["spec"]["h"], r["layout"]) for r in rows))
    for mode in ("moving", "grid", "anchor"):
        motions(load(mode, current if mode == "anchor" else old), mode)
    counts = Counter()
    for (i, spec), row in zip(selected(), load("limits")["rows"], strict=True):
        require(row["i"] == i and row["spec"] == spec and "error" not in row, i)
        for factor, e in zip((-1.05, -.95, .95, 1.05), row["ends"], strict=True):
            require(e["factor"] == factor and safe(e), (i, e))
            counts[abs(factor), e["layout"]] += 1
    print("partition margin", counts)
    if manifest_exists:
        # Before recording the partition joint slots, a pair of changes
        # preserved loop lengths while moving both ends of the strip.
        earlier = load("candidate/limits", info["candidate_extension"])
        missed = []
        for r, prior in zip(load("limits")["rows"], earlier["rows"], strict=True):
            require((r["i"], r["spec"]) == (prior["i"], prior["spec"]), r["i"])
            for e, old_e in zip(r["ends"], prior["ends"], strict=True):
                require(e["factor"] == old_e["factor"] and e["mesh"] == old_e["mesh"], r["i"])
                if not safe(old_e):
                    require(old_e["signature"] and not old_e["layout"]
                            and old_e["position"] > 1e-7 and old_e["normal"] > 1e-7, r["i"])
                    missed.append((r["i"], e["factor"]))
        require(missed == [(245, 1.05), (253, -1.05)], missed)
        for mode, name in (("moving", "seam-current"), ("grid", "grid-current")):
            motions(load(name), mode)
    retained(load("sizes"), load("aligned"), True)
    for group in ("original", "steps", "neighbors", "reserved", "smaller"):
        pairs(load(group), group)
    if not development:
        pairs(load("confirmation"), "confirmation")
        timing(load("prior-time", old), True)
        timing(load("time"), True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    check(args.folder, args.development)
