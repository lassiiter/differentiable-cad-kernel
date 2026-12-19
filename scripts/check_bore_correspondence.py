"""Require full motion and replay coverage, including the earlier diagnostics."""

import argparse
import itertools
import json
from pathlib import Path

from check_bore_study import read, require
from check_diagonal_bores import check as diagonal, stress


def check_transitions(rows):
    expected = itertools.product(("control", "rounding", "grid"), (45, -45),
                                 (False, True), ("radius", "pose"))
    require([(r["case"], r["angle"], r["reverse"], r["edit"]) for r in rows] == list(expected),
            "transition inputs")
    for edit in ("pose", "radius"):
        tests = [r for r in rows if r["edit"] == edit]
        require(all(r["valid"] and r["forward"]["same_signature"] and r["backward"]["same_signature"]
                    for r in tests), edit+" transition validity")
        aligned = sum(r["aligned"] for r in tests)
        print(edit, aligned, "of 12 aligned")
        if edit == "pose":
            require(aligned == 12, "rigid motion changed layout")


def check(folder, confirmation=False, audit=False, verification=False):
    audit = audit or verification
    layouts = read(folder/"layouts.json")
    require([r["id"] for r in layouts] == list(range(16))
            and all(r["passed"] == 26 and not r["failures"] for r in layouts), "development layouts")

    prior = folder/"diagonal"
    diagonal(prior)
    stress(prior)
    require(all(r["ok"] for r in read(prior/"unequal-motion.json")), "motion regressions")
    edits = [e for r in read(prior/"unequal-replay.json") for e in r["edits"]]
    require(len(edits) == 312 and all(
        all(e[k] for k in ("fresh", "signature", "faces", "corners", "frozen"))
        and max(e["position_mm"], e["normal"]) < 1e-7 for e in edits), "local replay regressions")

    native = read(folder/"native.json")
    groups = [("dev", 3, None), ("reserved", 16, 516293)]
    if confirmation or audit:
        check_transitions(read(folder/"transitions.json"))
        groups.append(("confirmation", 16, 934817))
    if audit:
        groups.append(("audit", 16, 627841))
        require(all(r["aligned"] for r in read(folder/"transitions.json")), "radius layout changed")
    if verification:
        groups.append(("verification", 16, 375219))
    require(len(native) == sum(2*n for _, n, _ in groups), "native cases")
    for group, count, seed in groups:
        report = json.loads((folder/(group+".json")).read_text())
        rows = report["rows"]
        require(report["seed"] == seed, group+" seed")
        require([(r["id"], r["reverse"]) for r in rows]
                == list(itertools.product(range(count), (False, True))), group+" orders")
        require(all(a["x"] == b["x"] for a, b in zip(rows[::2], rows[1::2], strict=True)),
                group+" inputs")
        failures = [(r["id"], r["reverse"], r.get("error")) for r in rows if not r["ok"]]
        require(not failures, (group, failures))
        for r in rows:
            label = group, r["id"], r["reverse"]
            require(r["ok"] and r["disk"] == "both", label)
            m = r["replay"]
            require(m["edits"] == 52 and max(m["station_mm"], m["position_mm"], m["normal"]) < 1e-7,
                    label)
            require([s["delta"] for s in r["differences"]] == [1e-5, 5e-6], label)
            require(all(r[k]["valid"] and r[k]["ok"] and r[k]["inner_loops"] == [2, 2]
                        for k in ("step", "edit")), label)
        mesh = [r for r in native if r["group"] == group]
        require([r["index"] for r in mesh] == list(range(len(rows))) and all(r["ok"] for r in mesh),
                group+" native")
        print(group, len(rows), "ordered cases,", sum(r["replay"]["edits"] for r in rows),
              "signed edits, worst station error (mm)", max(r["replay"]["station_mm"] for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--confirmation", action="store_true")
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--verification", action="store_true")
    args = parser.parse_args()
    check(args.folder, args.confirmation, args.audit, args.verification)
