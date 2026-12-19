"""Require full motion and replay coverage, including the earlier diagnostics."""

import argparse
import itertools
import json
from pathlib import Path

from check_bore_study import read, require
from check_diagonal_bores import check as diagonal, stress


def check(folder):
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
    require(len(native) == 38, "native cases")
    for group, count, seed in (("dev", 3, None), ("reserved", 16, 516293)):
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
    check(parser.parse_args().folder)
